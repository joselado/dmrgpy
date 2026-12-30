# Numerical changes ledger

This file lists what raises an error and which results changed in each audit.
It was section 21 of `docs/user_guide.md`. Read it before comparing a number
with a result computed before 2026-09-26. Section numbers mentioned below
refer to the user guide as it was then. The full records are in
`docs/audit_*.md`.

## The 2026-08 audit

A cross-backend audit in August 2026 (`docs/audit_2026_08_hole_hunt.md`,
which records every reproduction) went looking for calls that silently did
something other than what was asked. Most of what it found is now either
fixed or loud. Two of the fixes **change numbers** and are worth knowing
about if you have results from before them:

- **`submode="TD"` and `submode="TDZ"` were a factor of $\pi$ too large.**
  The Fourier transform behind them omitted the $1/\pi$ of the convention
  $S_{AB}(\omega)=\frac1\pi\mathrm{Re}\int_0^T\!dt\,e^{i\omega t}C(t)w_\delta(t)$
  that this guide documents and that every other submode already followed,
  and gave the $t=0$ sample full rather than half weight. On a 4-site chain
  the exact sum rule $\int S(\omega)d\omega=\langle AB\rangle=0.25$ came
  out as 1.28. Peak positions and widths were never affected -- the error
  is uniform in $\omega$ -- so only absolute spectral weight changes.
  `sxt_to_skomega` and the infinite-chain $S(k,\omega)$ reduction share the
  same transform and inherit the fix.
- **`itensor_version=3` real-time evolution from a non-unit-norm state.**
  `evolution_ABA` (whose start state is $A|\mathrm{gs}\rangle$) and
  `evolve_and_measure(wf=...)` were rescaled by $1/\|\psi\|^2$ for every
  $t>0$ under `tevol_method="TDVP"`/`"TDVP_GSE"`, while $C(0)$ stayed
  correct. Against ED on a 5-site chain the error went from 0.176 to
  1.7e-9. `"TEBD"`, `"MPO"`, `itensor_version=2` and `"python"` were never
  affected.

Beyond those, the following now raise where they used to be silent:

| Call | Was | Now |
|---|---|---|
| `sc.maxm = m` with `m<1` | SIGABRT (v2/v3), wrong energy (`"python"`) | `ValueError` |
| changing `maxm`/`nsweeps` between `gs_energy()` calls | returned the first, less converged energy | re-solves |
| `sc.tevol_method = "tdvp"` (any unrecognized name) | ran the legacy MPO-Taylor integrator | `ValueError` |
| `submode=` on a non-Hermitian Hamiltonian | every submode returned the CVM resolvent | dispatches; `NotImplementedError` for the Hermitian-only ones |
| unknown keyword to `submode="KPM"` | silently discarded | `TypeError` |
| `name="ZZ"` with `submode="KPM"`/`"EX"`, or any `mode="ED"` | `RuntimeError: No active exception to reraise` | works |
| `submode="CVMimag"`/`"maxent"` | `exit()` -- terminated your process | `NotImplementedError` |
| `kpm_energy_truncate=True` on `itensor_version=2` | silently ignored | `NotImplementedError` |
| `kpm_energy_truncate=True` with far too small a `kpm_scale` | plausible spectrum at the wrong energy | `RuntimeError` in the worst regime (see `docs/known_issue_kpm_energy_truncation_window.md`) |
| an operator on an out-of-range site (`"python"`) | treated as the identity | `IndexError` |
| `get_excited_states(n=...)` beyond the Hilbert space | ground on for minutes | `ValueError` |
| `Thermal_Spin_Chain(..., T<0)` | treated as `T=0` | `ValueError` |
| `Thermal_Spin_Chain(..., itensor_version=...)` | dropped | honored |
| `get_distribution*(mode="ED")` | `AttributeError` deep inside | dispatches, or `NotImplementedError` |
| `vev(C[i]*C[i])` | `AttributeError` on every DMRG backend | `0` (as ED always answered) |
| `Many_Body_Chain.evolution()` | `AttributeError` (it called a function that does not exist) | removed |
| `set_hoppings()`, `set_hubbard()`, their `_spinful`/`_spinless` variants, `set_hoppings_MB()`, `set_hubbard_MB()`, `set_pairings_MB()`, `update_hamiltonian()` | built the Hamiltonian as $\sum_{ij}f(i,j)A_iB_j$ over both orderings, keeping every zero term | removed; write the sum and call `set_hamiltonian()` |
| `Fermionic_Chain.hamiltonian_free()`, `gs_energy_free()`, `get_correlator_free()`, `get_gr_free()` | `AttributeError` (they read `self.hoppings`, which nothing sets) | removed |
| `gs_energy_generalized()` on a chain below 2 sites (`"python"`) | the Rayleigh quotient of an untouched random state (-0.3049 for an exact -0.5) | `RuntimeError` |

And these combinations now work where they used to fail:

- **conserved-sector mode + `get_rdm()`** on `itensor_version=3`, which
  returned uninitialized heap memory (non-Hermitian, different every run);
- **conserved-sector mode + a repeated-site operator product** such as the
  four-point correlator's `Cdag_0 C_1 Cdag_0 C_1`, which aborted the whole
  process inside ITensor and now evaluates to 0 as it should;
- **conserved-sector mode + site/pair entropy, mutual information, and the
  default `get_correlation_matrix()`**, all of which raised;
- **`get_rdm(i=ns-1)`** (the last site) on `itensor_version="python"`, and
  on `"julia_live"` since the 2026-09-25b pass, where it raised
  `BoundsError`.

One thing the audit's own `name=` fix broke, since fixed: centralizing
`name=` resolution made every submode go through the same normalizer,
whose explicit-pair branch admitted only `MultiOperator`s -- so
`name=(A,B)` with the already-built operators `toMPO()` returns started
raising `ValueError` on the paths that had always accepted them
(`mode="ED"`, and `submode="EX"`). They are accepted again, per element
and including products of them; see *What `name=` accepts* in §6 for
which submodes can and cannot take one.

**The ED Lehmann sum is now exact (2026-09-02).** `mode="ED",
submode="ED"` -- the reference every other submode is validated against --
truncated its final-state sum to `emu < max(es)`, comparing *absolute*
eigenvalues against a frequency measured from the ground state. Three
consequences, all reproduced: adding a constant to `H` changed the answer
(1.1e-3 at `H+3*Id` on a 6-site Heisenberg chain) although a constant can
move no pole; a spectrum sitting entirely above `max(es)` truncated itself
away and raised numba's `"zero-size array to reduction"` from deep inside
the sum; and the result depended on how wide an `es` window the caller
happened to ask for. `dynamical_correlator_finite_T` (the `T>0` route,
and the reference for the METTS correlator) carried the same line.

Both now sum over the full spectrum. **For almost every existing caller
this changes nothing measurable**: whenever the ground-state energy is
comfortably negative -- the ordinary case, and why this survived since
2025-11 -- the old threshold retained everything that mattered, and the
difference is float noise (1.4e-17 on the 5-orbital IETS atom of
`tests/test_atom_iets.py`, 8.3e-13 on a 6-site Heisenberg chain). It
differs only where the old code was wrong. Nor is it slower: the `T=0`
sum reads only `nex` rows of one matrix-element array and `nex` columns
of the other, so only those are now built, which is cheaper than the full
`n x n` products the truncated version was computing. The `T>0` route
*does* cost more, and unavoidably so: it sums over every initial state
with its own Boltzmann weight, so every row and column is genuinely read
and no such shortcut exists. That is O(dim^2) in the sum, the same order
as the dense diagonalization it already performs -- 0.47 s on a
1024-dimensional Hilbert space, against 0.004 s for a 6-site chain.

### The 2026-09 audit

A second cross-backend audit (`docs/audit_2026_09_hole_hunt.md`) recorded
36 confirmed findings, all of them now fixed. The last to land was the
iDMRG matrix-free item, which stood as PARTIAL for a while because its
compute half arrived without its memory half; the second pass closed on
2026-09-22, and what it buys an infinite-chain run is in §18. It also
left two *open items*, found while
re-measuring the record rather than during the hunt itself, and both of
those were closed on 2026-09-22: the real-time submodes sat off the
correlator convention (O1) and `delta` meant a different width under
`submode="KPM"` on each solver (O2). The list below is the
physics-facing half — what changes for a user who never reads the
architecture docs.

**Results that are not comparable across this change.** Read this the way
you read the two 2026-08 items above.

- **`submode="CVM_explicit"` returned exactly twice the correct
  spectrum**, at every frequency. The submode is DMRG-only (`mode="ED"`
  raises `NotImplementedError`), and the factor of 2 was the same on
  every DMRG backend, the fix being one backend-agnostic line.
  Verified directly on the 6-site staggered Heisenberg chain:
  the first four points came back as
  `[0.2169497, 0.0920095, 0.1731231, 0.1051759]` against `submode="CVM"`'s
  `[0.1084749, 0.0460046, 0.086561, 0.0525879]`, i.e. a ratio of 2 to six
  digits; they now agree to 5.7e-07. Any peak height, integrated weight
  or figure produced with `"CVM_explicit"` before this is a factor of 2
  too large. This is the one correlator change that hits Hermitian pairs
  as well.
- **Three dynamical-correlator routes moved onto the house convention**
  of §6 (the complex Lehmann density) from $-\frac1\pi\mathrm{Im}\,G^R$:
  `mode="DMRG" submode="CVM"`, `submode="ROOTN"` under both `mode=`
  values, and `mode="ED" submode="ED"` (at $T=0$ and $T>0$), which is
  the exact reference every other submode is validated against. **Where
  every $M_n$ is real nothing moves at all** — the two conventions are
  then identical (measured to 1.1e-16), and that covers every
  `name=(A,B)` example in this guide, Hermitian pairs and the
  $S(q,\omega)$ sweep's $(S^z_i,S^z_j)$ alike; §6 states the criterion
  and why $A=B^\dagger$ is not it. For a pair with complex $M_n$ the curves move by more than
  their own peak: on a 4-site complex-hopping chain with
  $A=c^\dagger_0$, $B=c_2$ at $\delta=0.15$ the two conventions differ by
  up to 5.720e-01 against a peak of 0.61. `submode="ED"` also returns a complex array
  now where it returned `float64` before (same real part, to the digit;
  the imaginary part it used to drop peaks at 0.5682 on that pair), so a
  caller that assumed a float array should take `.real`. `submode="KPM"`
  (the default), `"INV"`, `"CVM"` under `mode="ED"`, `"EX"`, `"TD"`,
  `"TDZ"` and `"SECTOR"` were untouched *by that change*; `"TD"`,
  `"TDZ"` and `"KPM"` moved later, on 2026-09-22, for the two reasons in
  the following two entries.
  `mode="ED" submode="ROOTN"` and `mode="DMRG" submode="ROOTN"` are also
  roughly **2x slower** now, for the reason given in §6.
- **`submode="TD"` and `submode="TDZ"` now return the density too**,
  where they used to return the complex one-sided transform it is
  assembled from (the audit's open item O1, closed 2026-09-22). §6's
  `"TD"` entry carries the identity and the cost rule; what matters for
  a result you already have is that the array moved, and that the
  imaginary part moved most. On the audit's 4-site complex-hopping chain
  ($A=c^\dagger_0$, $B=c_2$, $\delta=0.4$, `dt=0.1`, exact peak 0.2313)
  the distance to the exact Lehmann density went from 1.16e-01 to
  2.57e-04 under `mode="DMRG"`, from 2.76e-01 to 2.57e-04 under
  `mode="ED"`, and from 1.13e-01 to 3.31e-02 for `"TDZ"`, a residual
  this entry used to put down to the contour and which was in fact the
  frequency stage's FFT grid; since the 2026-09-24 audit (finding 7, in
  the subsection below) `"TDZ"` lands 5.4e-04 from exact and `"TD"`
  3.2e-05. On a Hermitian pair the
  imaginary part used to run at 60% of the peak (1.11e-01 against
  0.1869 on a 4-site Heisenberg chain at $\delta=0.3$) and is now
  exactly zero, with the curve itself landing 2.82e-04 from exact. Taking
  `.real` of the result, which this guide used to instruct, is now a
  no-op on a real-weight pair and *wrong* on a complex-weight one.
  `mode="ED"` moved further than `mode="DMRG"` because that route
  additionally read the operator pair in the opposite order, returning
  $S_{BA}$ where every other route returns $S_{AB}$; it was invisible
  whenever $A$ and $B$ are the same operator, which is every example
  here. A pair that is not provably its own adjoint now costs two
  evolutions rather than one.
- **`delta` under `submode="KPM"` is now the same broadening it is in
  the resolvent submodes**, FWHM $=2\delta$ at the band centre, on both
  solvers (the audit's open item O2, closed 2026-09-22), and
  `kpm_n_scale`'s default changes from 3 to 1 because the base moment
  count it multiplies is now the calibrated one. Neither solver realized
  the intended width before, and they missed it differently: `mode="ED"`
  rescaled onto a window three times the bandwidth and counted moments
  by its own rule, giving about $0.93\delta$, while `mode="DMRG"` gave
  about $1.6\delta$. Every KPM curve therefore changes width, and the
  two solvers stop disagreeing: measured with $A=B=S^z_0$ on three
  chains, $\max|\mathrm{ED}-\mathrm{DMRG}|$ against the resolvent peak
  went from 95 to 124 per cent down to 4 to 7 per cent, and to 0.07 to
  0.2 per cent on `itensor_version="python"` once the 2026-09-24 audit
  cut the DMRG routes to the calibrated moment count (finding 4, in the
  subsection below). Peak heights
  change with the width and the sum rule does not, which is exactly why
  nothing caught this: both routes integrated to 0.250000 against an
  exact 0.250000 before and after. A script that was tuning `delta` by
  eye against a KPM curve, or carrying `kpm_n_scale=3` explicitly, gets
  a different spectrum now. `get_distribution()`'s own KPM path is
  deliberately left off the calibration (§14).
- **`vev(op, npow=n)` on an ED route** returned $\langle O\rangle$ for
  every $n$; it now returns $\langle O^n\rangle$. Measured on a 4-site
  Heisenberg chain, `vev(Sz[0], npow=2, mode="ED")` went from 5.6e-17
  (i.e. $\langle S^z_0\rangle$) to 0.25.
- **`gs_energy_fluctuation` on an ED route** inherited that and also
  ignored `mode=`. On the same chain `sc.mode="ED"` reported 2.0561 and
  now reports 0.0; a 2-site chain on the *default* backend (which
  `mode.py` routes to ED by itself) reported 1.1456 and now reports
  1.05e-08. Anything using it as a convergence criterion behaves
  differently on those routes. DMRG-route values are bit-unchanged.
- **`exponential(h, wf)` on the DMRG backends** — see §2. Measured as
  $\langle\mathrm{GS}|e^{zH}|\mathrm{GS}\rangle$ on a 4-site Heisenberg
  chain under `itensor_version="python"`, against the ED value: 0.6776
  vs 0.6676 at $z=0.25$, 0.5184 vs 0.4457 at $z=0.5$, 0.6897 vs 0.1987
  at $z=1$ (1.5%, 16%, 247%). It now agrees with ED to ~1e-8 at all
  three.
- **Boson occupation projectors under `mode="ED"`** were wrong on any
  Hamiltonian that does not conserve the total boson number. On a
  3-site, 4-level chain with an $a_i+a^\dagger_i$ drive, site 0's
  $P(n)$ read `[0.0042, 0.0054, -0.048, 0.0706]`, summing to 0.032 —
  a negative probability included. It now reads
  `[0.0322, 0.2393, 0.4732, 0.2553]`, summing to 1.0000 and matching
  DMRG. A number-*conserving* Hamiltonian is unaffected to machine
  precision, which is why nothing caught this; $\langle n_i\rangle$,
  the energies and every DMRG backend were always right.
- **`SpinBoson_Chain(..., maxnb=[...])`** silently built the 4-level
  site regardless: `SpinBoson_Chain(["B","S=1/2"], maxnb=[6,None])` gave
  sites `[104, 2]` and now gives `[106, 2]`. Earlier results at a
  non-default `maxnb` are results at `maxnb=4`. With no `maxnb=` nothing
  changes.
- **`itensor_version="python"`**, several ways. Its `applyMPO` used to
  truncate in a gauge where discarding the smallest singular values is
  not the optimal truncation, so every repeated-application consumer
  moved at the 1e-5..1e-9 level: `applyoperator`, `vev(..., npow>1)`,
  `gs_energy_fluctuation` (5.06e-05 → 6.27e-06 on a 10-site Heisenberg
  chain at `maxm=30` — the old number was mostly the MPO-application
  error rather than the state's), the KPM Chebyshev recursion and
  therefore every KPM correlator and `get_distribution`, CVM,
  `applyinverse`, and the MPO-Taylor evolution paths. The new values are
  the ones that match `itensor_version=3` and ED. The product is now
  formed exactly and truncated once afterwards, which is more work per
  application; the cost is workload-dependent, so budget for it rather
  than expecting a fixed factor. Separately, its TDVP real-time
  evolution did not canonicalize the state before the first half-sweep,
  so a trajectory whose start state was not already in that gauge took
  its first step under an unprojected generator; the audit record
  (`docs/audit_2026_09_hole_hunt.md`, finding #1) carries the
  reproduction and the mechanism. Which start states escaped it is not
  recorded there and is not claimed here. And a chain object reused across
  several `set_hamiltonian()` calls could keep a start state belonging to
  the previous Hamiltonian. Both are fixed; no
  `itensor_version` other than `"python"` was affected by any of this.
- **`promote_to_dense()` now keeps the sector's energy on
  `itensor_version="python"`** — the guarantee §3 states ("a bare
  `gs_energy()` afterwards still returns the sector's energy rather than
  re-solving") was true on `itensor_version=3` and `mode="ED"` but not
  there: promotion invalidated the session's cached energy, and
  pyitensor's unconstrained re-solve then left the sector. On a 3-site
  Hubbard chain confined to `Nf=3` the audit recorded a post-promotion
  energy of $-2.3399130755$ with $\langle N\rangle=2$ against the
  sector's own $-1.9408140222$ with $\langle N\rangle=3$; it now returns
  the sector value, re-measured here. Any `"python"` result that called
  `gs_energy()`/`get_gs()` after `promote_to_dense()` — the documented
  workflow — is a different number than it was. The other backends are
  unchanged, and a chain where the sector and global ground states
  coincide never saw it.

**And these now raise, or now work, where they used to be silent:**

| Call | Was | Now |
|---|---|---|
| `Bosonic_Chain(n, maxnb=[...])` with `maxnb != 4` on `itensor_version=2` | SIGABRT inside ITensor | `ValueError` naming the working backends |
| `Bosonic_Chain`/`SpinBoson_Chain`/`Parafermionic_Chain`/`Spin_Fermion_Hamiltonian(..., itensor_version=...)` | `TypeError: unexpected keyword argument` | honored |
| `SpinBoson_Chain(["boson", ...])`, or any unknown site label | `RuntimeError: No active exception to reraise` | `ValueError` listing the accepted labels |
| `SpinBoson_Chain(..., maxnb=[...])` of the wrong length, or `n=` contradicting `len(sitesin)` | silently dropped | `ValueError` |
| `SpinBoson_Chain` under `mode="ED"` | failure inside an unimplemented stub | `NotImplementedError` naming the DMRG alternatives |
| `vev(..., npow=n)` with `n<0`, or with `n!=1` at `T>0`, **on an ED route** | accepted silently, answering with $\langle O\rangle$ | `ValueError` / `NotImplementedError` (the DMRG routes still answer) |
| `gs_energy_fluctuation(npow=...)` | accepted and misused | `TypeError` |
| `exponential(h, wf)` with `h` neither Hermitian nor anti-Hermitian, on DMRG | a warning and a number | `NotImplementedError` |
| `applyoperator`/`summps`/`applyinverse`/`scale_mps`/`exponential` with a `mode=` naming the other backend | ran the wavefunction's own backend anyway (or a bare `raise`) | `TypeError` saying which backend the state belongs to |
| `get_rdm()` on any ED route | `AttributeError` several frames deep | `NotImplementedError` (on `"julia_live"` since the 2026-09-25b pass) |
| the bond entanglement entropy on any ED route | `AttributeError` several frames deep | `NotImplementedError` pointing at `get_site_entropy`/`get_pair_entropy` (on `"julia_live"` since the 2026-09-25b pass) |
| `get_bond_entropy(wf, i, j)` with a site out of range | the audit recorded a SIGABRT on the C++ backends | `IndexError` |
| `get_hamiltonian()` before `set_hamiltonian()` | `'int' object is not iterable`, or `takes 0 positional arguments` | `ValueError` naming the fix |
| a misspelled `ctmode`/`dmmode`/`fpmode` | `RuntimeError: No active exception to reraise` | `ValueError` listing the accepted values |
| a misspelled `basis=` in `get_correlation_matrix` | the electron-basis matrix, silently | `ValueError` |
| `submode="CVM_explicit"` with $A^\dagger\neq B$ | a `print` then `RuntimeError: No active exception to reraise` | `NotImplementedError` naming the submode; since the 2026-09-25b pass it returns $C[A,B]$ |
| `get_distribution()` with no `X=` | `RuntimeError: No active exception to reraise` | `TypeError` naming `X=` |
| `MultiOperator / "a"`, `*` by an ndarray, or `multioperator.obj2MO` on an object it does not recognize | `RuntimeError: No active exception to reraise` | `TypeError` naming what was passed |
| `sc.mode = "dmrg"` (any unrecognized spelling) | accepted, and silently decided by the automatic fallbacks | `ValueError` |
| a conserved sector under `mode="ED"` + the `get_correlation_*` family | `AttributeError` | works, via the backend-agnostic `dmmode="explicit"` |
| `get_dynamical_correlator()` on `Parafermionic_Chain` without an explicit `mode=` | the audit recorded a process abort | works, and obeys `self.mode` and the automatic ED fallbacks like every other chain class |

`Parafermionic_Chain` lost its own `get_dynamical_correlator` override in
the process — it was the base-class method minus the mode resolution and
minus the `name="..."` string resolution — so both the documented string
form of `name=` and `mode=`/`self.mode` work there now.
`Parafermionic_Chain.test(ntries=...)` is honored too, as
`Spin_Chain.test(ntries=...)` already was.

### The 2026-09-24 audit

A third hunt (`docs/audit_2026_09_24_hole_hunt.md`, five lenses over the
commits `1c2606d..765b537` that closed the 2026-09 audit's open items)
recorded 16 confirmed findings. Every code defect among them is fixed,
with one residual kept by design, `submode="TDZ"` under `set_pad_bonds`
at `tdvp_gse_sweeps=0` still being started from the padded state (§19),
and finding 6, which was documentation only, is closed by §6's
`"KPM"` entry.
Several of the findings corrected what the entries above say, the
`"TDZ"` residual and the KPM agreement between the two solvers among
them, and those entries now point here. Each item below names its
finding, and the record carries the reproduction that was actually run.

**Results that are not comparable across this change.**

- **`submode="TDZ"`, and `submode="TD"` at `predict=False`, were
  evaluated on an FFT grid** of spacing $2\pi/(n_t\,dt)$, about
  $1.05\delta$ at the default `damping_periods=6`, and interpolated
  linearly onto `es`, meaning that a Lorentzian of half-width $\delta$
  got about one sample per $\delta$. The damped sum is now evaluated at
  each requested frequency. On the 2026-09 audit's complex-hopping chain
  at $\delta=0.4$ (exact peak 0.2313) the distance to the exact density
  goes from 3.314e-02 to 5.408e-04 for `"TDZ"` and for `"TD"` at
  `predict=False`, and from 2.571e-04 to 3.169e-05 for `"TD"` at its
  default, and the returned curves move by up to 14 per cent of the peak
  for the first two (19 per cent at $\delta=0.25$) and by 2.89e-04 for
  the third. `sxt_to_skomega`, the infinite-chain $S(k,\omega)$
  reduction, stayed on the FFT stage and returned the same bits as
  before (§6, finding 7), until the second pass below.
- **Every DMRG KPM spectrum moves by roughly $2/N$ onto the ED one**,
  $N$ being the calibrated moment count, since the DMRG routes
  reconstructed from $N+2$ moments. On two decoupled Heisenberg dimers
  the band-centre peak goes from 0.666761 to 0.620591 at $\delta=0.2$ and
  from 1.266336 to 1.220236 at $\delta=0.1$, on `itensor_version=3` and
  `"python"` alike, both now equal to the ED peak, and the three
  residuals of the 2026-09 record's O2 table go from about 1.3e-02 to
  2.55e-04, 2.09e-04 and 3.50e-04 on `"python"`. `mode="ED"` does not
  move (§6, finding 4).
- **`get_distribution(mode="ED")` moves by exactly the factor `scale`**:
  on a 4-site open Heisenberg chain with $X=S^z_0$ at the default
  `scale=10` and $\delta=0.05$ the total weight goes from 0.1000 to
  1.0000 and the peak from 0.517316 to 5.173159, and with `xs=` the
  imaginary part, which was a copy of the real one, goes from
  $\max|\mathrm{Im}\,y|=4.96$ to exactly 0. Nothing moves on any DMRG
  backend (§14, finding 3).
- **`ISy` in the first operator of a correlator** returned exactly minus
  the correlator under `"KPM"`, `"EX"`, `"TD"` and `"TDZ"`, since
  `get_dagger()` treated this anti-Hermitian name as Hermitian. On a
  4-site Heisenberg chain in a field, the KPM curve of
  `(get_operator("ISy",0), Sz[1])` goes from exactly minus the curve of
  `(1j*Sy[0], Sz[1])` to identical to it, and its first moment from
  +0.079470 to -0.079470 (exact -0.079685); `sc.is_hermitian(ISy)` is
  now `False` and `sc.is_hermitian(1j*ISy)` `True`, where both were the
  other way round. Only operators that contain `ISy` move (§6,
  finding 2).
- **An operator that mixes pre-Jordan-Wigner `C`-type names with bare
  `A`-type ones** was canonicalized with the wrong sign, so `simplify()`
  changed its value and the Hermiticity, zero and adjoint-pair proofs
  could be false. Such terms are now left as written (§2). A `"TD"`
  pair of that kind on a 4-site complex-hopping chain goes from
  3.616e-02 off exact, with one evolution, to 3.063e-05 with two, on
  `"python"` and v3 alike, and no dmrgpy chain class builds such a term,
  so no ordinary Hamiltonian moves (finding 1).
- **`mode="ED"` `submode="TD"` on a degenerate ground state** built the
  two halves of the density on two different randomly chosen ground
  states: three identical calls on a degenerate 3-site Heisenberg chain
  spread by 2.03e-01 against a 1.768e-01 peak. Both halves now use the
  cached ground state, so the calls are identical and agree with
  `"KPM"`, `"INV"`, `"CVM"` and `"ROOTN"`, though still not with
  `submode="ED"`'s average over the manifold, a split between the two ED
  conventions that predates this fix. `evolution_ABA(mode="ED")` and
  `evolve_and_measure(mode="ED")` without `wf=` change the same way, and
  a non-degenerate ground state moves by at most 3e-11 (finding 8).
- **The Kondo potential-interference term on a non-uniform `es`**
  weighted every point with the grid's first spacing. On a single
  $S=1/2$ at 10 T the peak on a sinh-mapped grid goes from 68.2332 to
  0.6704 against an exact 0.6709, and a uniform grid moves by 2.4e-08
  (§17, finding 13).
- **`excitation_energies(k, n)` with `n>=2` on `itensor_version="python"`**,
  and `spectral_weights`/`dynamical_structure_factor` with it, could
  drop one copy of a degenerate level of $H_{\rm eff}(k)$ above the dense
  threshold (dimension 256) and return the next distinct level in its
  place. At $k=0.37$ on the `n_uc=2` critical Heisenberg cell at
  `maxm=10`, `[0.289896072 0.291597913 0.313428946]` becomes
  `[0.289896072 0.289896072 0.291597913]`, and the $S^x$ and $S^z$ weight
  fractions go from 0.058 to 0.184014 and from 0.339 to 0.041282, both
  now equal to the dense path's. `n=1`, `excitation_gap` and dimensions
  up to 256 are byte-identical (§18, finding 15).
- **`tevol_method="TDVP_GSE"` under `set_pad_bonds(K)`** on
  `itensor_version="python"` ran a different algorithm, one-site TDVP on
  the manifold of bond dimension $K$, its bond growth coming from a QR
  completion of the padded zero directions rather than from the Krylov
  expansion. Padded runs through `quench_tdvp_gse` and
  `evolve_and_measure_tdvp_gse` now follow the unpadded ones: on a
  10-site XXZ quench at $K=$`maxm`$=4$ the two went from 0.4928 apart to
  8.9e-16 at `tdvp_gse_sweeps=0` and from 4.1e-06 to 1.7e-07 at
  `tdvp_gse_sweeps=3`. Note the direction at `tdvp_gse_sweeps=0`, where
  the padded run used to sit 9.8e-05 from ED only because the larger
  manifold held the answer, and now sits 0.4929 from it, like the
  unpadded frozen product state, which is the correct one-site answer
  (§19, finding 16).

**And these now raise, or now work, where they used to be silent:**

| Call | Was | Now |
|---|---|---|
| `kpm_n_scale` not a positive integer, on `"python"`, `mode="ED"` or `"julia_live"` | rounded down silently (1.5 gave 1x, anything below 1 the 16-moment floor) | `TypeError`/`ValueError` naming it, as v2/v3 already did; `kpm_n_scale=2.0` raises too |
| a misspelled keyword to `submode="TDZ"` (`alpha=`, `nmax=`) | ignored, the default-parameter spectrum bit for bit | `TypeError` |
| a `toMPO()` operator to `submode="TDZ"` | a crash several frames deep | `TypeError` naming `toMPO` |
| `get_dynamical_correlator_MB(name="ZZ", i=1, j=1)` under `"TD"`/`"TDZ"` | $C[S^z_0,S^z_0]$, the sites dropped | the sites asked for (the public route was never affected; `"ROOTN"` on this route followed on 2026-09-25) |
| `get_kondo_spectrum(mode="ED")` with a keyword it does not read | ignored, so `Jrho=` for `Jrho_s=` removed the Kondo peak | `TypeError` naming the unknown keywords |
| `get_kondo_spectrum(mode="DMRG")` at a degenerate ground state | one arbitrary member's spectrum | the same by default; `n_gs=g` gives the equal-weight average over the manifold that `mode="ED"` takes |
| the potential term with an `es` that misses spectral weight | a silently low spectrum | `RuntimeWarning` from the sum rule |

### The 2026-09-24 second pass

A fourth hunt (`docs/audit_2026_09_24b_hole_hunt.md`, five lenses over
the single commit `30200a4` that closed the third) recorded 18 confirmed
findings, twelve of them older than that commit and reached by probing
next to it, and every one is fixed. Each item below names its finding;
the record carries the reproduction that was actually run.

**Results that are not comparable across this change.**

- **Every infinite-chain $S(k,\omega)$**, on v3 and `"python"`, was
  mirrored in frequency and interpolated off an FFT grid. It is now
  conjugated after the spatial sum and evaluated directly at each
  frequency: on the transverse-field paramagnet the $k=\pi$ magnon moves
  from $\omega=-1.045$, with 0.928 of its weight below zero, to $+0.905$
  against $\varepsilon=0.900$, and on a single magnon at $\delta T=6$ the
  curve goes from 21 per cent of the peak off the closed form to 2e-14
  (§18, findings 7 and 8).
- **`evolve_and_measure` and `evolution_ABA` on `mode="ED"` ran backwards
  in time**, and on every DMRG backend returned the conjugate of
  $\langle O\rangle$. Larmor precession of a +x chain in a field now gives
  $\langle S^y_0\rangle(t=1)=+0.4207$ on ED, where it gave $-0.4207$, and
  $O=S^z_0+iS^x_0$ on an eigenstate now gives $+0.5i$ on DMRG, where it
  gave $-0.5i$. A real Hamiltonian, a real start and a Hermitian
  observable with real matrix elements, which is what every earlier test
  measured, do not move (§7, findings 9 and 10).
- **A state set by hand now reaches the solver.** After `set_gs()` every
  DMRG correlator measured the session's own solved state and then
  overwrote the chain's with it (TD on a pure doublet member goes from
  2.04e-01 to 3.3e-06 off exact), and `set_initial_wf`/
  `set_initial_wf_guess` never reached the session, so the transverse-field
  Ising example plotted $M_z/n\approx0.001$ in the ordered phase where the
  seeded branch gives 0.4998 (findings 11 and 12).
- **`get_kondo_spectrum(mode="DMRG", n_gs>1)`** re-swept each member before
  measuring it, so on v2 and v3 an excited member split below `delta`
  relaxed into the lower one (1 of 6 runs at the average 1.5, now 6 of 6),
  left `gs_energy()` at the last member's energy afterwards, and was inert
  under `submode="EX"`, which now measures from the chain's own state
  (1.1392 to 1.8711 across seeds, now 1.512780 on every one; §17,
  findings 13 to 15).
- **Smaller moves**: the Kondo terms on a non-increasing `es` (3.035 to
  0.03183 off exact on a refined block appended after a coarse one,
  finding 17); a padded ground state evolved with `set_pad_bonds` cleared
  under `TDVP_GSE` at `tdvp_gse_sweeps=0` (0.4929 to 1.2e-15 off the
  unpadded run, finding 18); `mpsalgebra.disentangle_manifold` on a
  Hermitian operator the canonical proof cannot see (a non-orthonormal
  basis, Gram error 0.32, now 1e-15, and proven operators move at the
  gauge level, finding 1).

**And these now raise where they used to be silent:**

| Call | Was | Now |
|---|---|---|
| KPM with a pole outside the rescaled window (`kpm_scale` below 1/2) | DMRG spectra up to 109 times the true peak, ED integrals up to 1e6 | `RuntimeError` on every backend, the guard being 1.5 times the exact moment bound (findings 2 and 3) |
| `kpm_energy_truncate=True` on `mode="ED"` | the untruncated curve | `NotImplementedError`, also through `mode.py`'s fallback (finding 4) |
| `kpm_n_scale=1.5` on a non-Hermitian `mode="ED"` KPM | `TypeError`, where `mode="DMRG"` accepted it | accepted on both, neither reading it (finding 5) |
| a misspelled key, a method or `itensor_version` in `kpm_finite`'s `window_chain_kwargs` | ignored, the default spectrum bit for bit | `TypeError` (finding 6) |
| `name=(A,B)` with `i=`/`j=` in `get_dynamical_correlator` and every wrapper of it | the sites silently dropped | `TypeError` (finding 16) |
| `n_gs>1` under `submode="SECTOR"` | the single-state value | `NotImplementedError` (finding 15) |

### The 2026-09-24 third pass

A fifth hunt (`docs/audit_2026_09_24c_hole_hunt.md`, four lenses over the
single commit `867e2b4` that closed the second pass) recorded 18 findings,
six of them from that commit and twelve older, and every one is fixed; two
needed a rebuild of the compiled extensions. Each item below names its
finding.

**Results that are not comparable across this change.**

- **`gs_energy_fluctuation()` below full bond dimension, on every DMRG
  backend**, was set by truncating $H|\psi\rangle$ to `maxm`. It is now
  $\lVert(H-\langle H\rangle)|\psi\rangle\rVert$ with an uncapped
  application: on an 8-site Heisenberg chain solved and measured at
  `maxm=3` it goes from 6.7e-03 to 0.344 on `"python"` and from 1.5e-02 to
  0.347 on v3, and an exact state measured at `maxm=3` from 1.64 (v3) to
  1e-11. `mode="ED"` subtracts $\langle H\rangle$ first too, so its value at
  an exact eigenstate goes from the 1e-07 roundoff floor to 1e-15. With it,
  `gs_energy(maxde=...)` stops later, since it used to stop on an
  under-reported number, and returns the refined energy it leaves on the
  chain, -3.374933 where it returned the unrefined -3.279373; a
  correlator afterwards measures that refined state instead of re-solving
  at the original `maxm` (§3, findings 6 and 7).
- **After `set_gs()` of a state off the ground manifold** every submode on
  both modes measures it from its own energy. DMRG KPM and ED KPM, CVM,
  INV, ROOTN and TD move by $E_x-E_0$ (0.3 on the 3-site chain in a field,
  where the elastic line sat at +0.3), and ED `submode="ED"`, which read no
  state at all, now gives the set state's density, 2.834 away from what it
  returned on a 2.835 peak (§6, findings 1 and 2).
- **`promote_to_dense()` keeps the state the chain holds.** A state set in
  a sector and promoted with no read in between reads -0.957107, its own
  energy, where it read the sector ground energy -1.616025, and a carried
  state that is not the sector ground state is kept (-1.131526) where
  `"python"` re-swept it out of the sector to the global ground state
  -1.857107 (§3, findings 3 and 4).
- **`set_hamiltonian(H2, restart=False)`** now drops the stored ground state,
  so `gs_energy()`, `vev()`, `get_excited()` and the direct KPM moments answer
  for H2: -1.780099 where they gave H1's -1.616025 on a 4-site chain (finding
  5).
- **Weakly non-Hermitian operators.** The Hermiticity probe is scale-free,
  so an anti-Hermitian part below about 1e-2 in absolute size is no longer
  called Hermitian: a weak loss term keeps its decay rate (Im $E_0$ =
  -0.002134, where v2 and v3 returned 0 and `"python"` a real part 3 to 18
  per cent off), a non-Hermitian chain written in small units is solved as
  one, and `disentangle_manifold` diagonalizes such an operator rather than
  its Hermitian part (§2, finding 12).
- **`"python"` operators whose coefficients are all below about 2e-7**
  were built as a different operator, a lone `1e-7*Sz0` as the zero MPO;
  `vev(1e-7*Sz0)` goes from 0 to -1.8936e-08 (finding 13).
- **v3 `TDVP_GSE` from a start whose site 0 is one local basis vector** (any
  ladder operator or projector on site 0, or a product state) left site 0
  frozen: `evolution_ABA(A=C_0)` goes from 4.7e-01 to 1e-07 off exact, the
  public (Cdag_0, C_0) TD spectrum's peak from 0.081 to 0.47, and a Néel
  start is exact in 8 of 8 runs where up to 5 of 8 failed (§7, finding 14).
- **Every `mode="ED"` real-time route** (`evolve_and_measure`,
  `evolution_ABA`, `submode="TD"`) uses an exact propagator, and moves by
  1e-08 to 1e-06 on the small chains the tests use and up to 1e-03 at
  `dt=0.2` on an 8-site chain with an extensive energy (§7, finding 17).

**Faster, with no number changed.** The first read after `set_gs()` no
longer solves the upper band edge and an energy fluctuation it discarded
(7.1 s on a 24-site `"python"` chain for a 0.04 s result), and `"python"`'s
upper band edge caps its local Krylov dimension at 20, costing about one
ground-state solve where it cost 5 to 9 on a Heisenberg chain (findings 9
and 10). A malformed KPM call raises before any ground-state work again,
and a SECTOR call makes no solve on the caller's chain (finding 11).

**And these now raise, or now work, where they used to do something else:**

| Call | Was | Now |
|---|---|---|
| a misspelled keyword to `evolve_and_measure`/`evolution_ABA` on DMRG | ignored, the run at the defaults | `TypeError`, as on ED (finding 15) |
| `h=` to `evolve_and_measure`/`evolution_ABA` on ED | `TypeError`, "multiple values for argument 'h'" | evolves under `h`, as on DMRG (finding 16) |
| `submode="SECTOR"` after `set_gs()` of a state that is not its sector's ground state | the ground state's spectrum | `NotImplementedError` (finding 8) |
| `disentangle_manifold` on an ED manifold | `AttributeError` for every operator | the eigenbasis (finding 18) |
| an unknown keyword to `gs_energy_fluctuation()` on DMRG | forwarded and dropped | `TypeError` (finding 7) |

### The 2026-09-25 open items

A sixth pass (`docs/audit_2026_09_25_open_items.md`) took ten of the items
the five hunts had left open or recorded as unreviewed leads, reproduced
each on `8dd2198`, fixed it and handed every fix to a reviewer briefed to
refute it; one needed a rebuild of both compiled extensions. Each item
below names its entry in that record.

**Results that are not comparable across this change.**

- **A setting passed to a chain constructor** now takes effect: a 12-site
  Heisenberg chain built with `maxm=4, nsweeps=10` on v3 goes from
  -5.1420906326, the `maxm=30` answer, to -5.1323602278, the number the
  same request made by assignment returns, and a constructor `mode="ED"`
  answers every read that does not pass `mode=` itself by ED (the KPM ZZ
  peak of a 4-site Heisenberg chain in a field of 0.2, 0.205144 on
  `"python"` and 0.205151 on v3, both DMRG, becomes 0.205190). The same
  holds for `Thermal_Spin_Chain(..., mode="ED")`, which ran DMRG (§1,
  init-kwargs).
- **v2 and v3 Hamiltonians in small units** (largest coefficient below
  about $10^{-6}$): the ground state, the excited states, both band edges,
  the KPM spectra and `gs_energy_generalized` now match the unit-scale
  calculation, where a 6-site Heisenberg chain written as $sH$ returned the
  Néel $-1.25$ for $E_0/s$ against $-2.4936$ from $s\approx4\times10^{-7}$
  (v3) and $10^{-7}$ (v2) down. Every v2 or v3 calculation whose largest
  coefficient is below 1 now runs on $2^kH$, which moved nothing beyond the
  run-to-run noise at ordinary scales (§2, small-units).
- **Operators with coefficients below $10^{-8}$** keep their terms on every
  backend: `vev(eps*Sz0)/eps` at `eps=1e-9` goes from exactly 0 to
  -0.189361 on a 6-site chain in a field, and $E_0/s$ of a Hamiltonian at
  $s=10^{-8}$ from 0 to the right answer on ED and `"python"`. A term at or
  below $10^{-12}$ of its operator's largest coefficient is now dropped
  where the absolute rule kept it when it was above $10^{-8}$, and an
  anti-Hermitian part between about $10^{-10}$ and $10^{-8}$ of the largest
  coefficient now makes `gs_energy()` take the non-Hermitian route
  (§2, clean-threshold).
- **`"julia_live"` warm starts**: `set_initial_wf_guess()` of an exact
  doublet member goes from $|\langle t|\mathrm{gs}\rangle|^2=0.0008$ (0.0008
  to 0.68 over runs) to 1.0000, and `set_initial_wf(x)` followed by
  `gs_energy()` from the solved $-1.0$ to $\langle x|H|x\rangle$ (§3,
  julia-warm-start).
- **`get_gs(wf0=x, reconverge=False)` on a solved chain** returns x with
  `e0` = $\langle x|H|x\rangle$ (0.0388284989 where it returned the stored
  $-2.5231886435$ on a 6-site `"python"` chain), and every later reader
  measures x; `get_gs(wf0=x)` sweeps from x (§3, get-gs-wf0). Since the
  2026-09-25b pass the state returned and measured is $x/\lVert x\rVert$,
  and the call works on the routes that resolve to ED, where it raised
  `TypeError`.
- **Readers after a correlator that followed `gs_energy_generalized()`**
  measure the generalized state: on a Hermitian chain never solved before,
  `e0` goes from $-2.493577$ to $\lambda=-3.597994$ and $\langle
  S^z_0\rangle$ from 0 to $-0.4801$ (6 sites, $A=1+0.8S^z_0$); on a
  non-Hermitian chain with no correlator before the generalized solve,
  solved first or not, `e0` goes from $-1.596396$ to
  $\lambda=-2.17581-0.213083i$ (§3, generalized-cache). Since the
  2026-09-25b pass `e0` is the generalized state's own energy instead of
  $\lambda$, which is kept as `lam_generalized` (next subsection).
- **`tc.MBChain` after `Thermal_Spin_Chain.get_gs()` at $T>10^{-5}$**:
  on a 3-site chain at $T=1$, `gs_energy()` goes from $-2.25$ to $-0.416388$
  and the KPM sum rule from $-0.166370$ to $-0.069291$ on the DMRG
  backends, and on `mode="ED"` `vev(Sz0*Sz1)` from 0 to $-0.069398$ and
  `gs_energy()` from $-2.25$ to $-1.0$, the lowest eigenvalue (§9,
  thermal-bypass). The 2026-09-25b stepper moved these again, to
  $-0.428230$ for `gs_energy()`, $-0.071372$ for `vev(Sz0*Sz1)` (both
  exact) and $-0.071331$ (DMRG) and $-0.071188$ (ED) for the sum rule, and
  the switch is now at $T>10^{-5}W$, $W$ the spectral width.
- **`gs_energy(wf0=x, reconverge=False)` on a non-Hermitian chain** is
  $\langle x|H|x\rangle$ on `"python"`, v2 and v3, where it returned the
  NH-DMRG $-1.596396$ (§6, nh-injected).
- **`submode="ROOTN"` on the lower-level route** (`get_dynamical_correlator_MB`
  with a string name) honours `i=`/`j=`: at (1,1) on a 4-site `"python"`
  chain it goes from the (0,0) curve, $4.07\times10^{-2}$ off ED's (1,1) on
  a 0.103 peak, to $4\times10^{-16}$ (rootn-ij).

**And these now raise, where they used to do something else:**

| Call | Was | Now |
|---|---|---|
| a chain constructor keyword that is not a setting (a misspelling, the chain's state, a model-built operator list) | ignored | `TypeError` naming every offending key (init-kwargs) |
| `maxm=0` or an unknown `mode=` at construction | ignored | `ValueError`, as on assignment (init-kwargs) |
| an unknown keyword to `submode="ROOTN"` | ignored | `TypeError` (rootn-ij) |
| `get_gs(best=True, wf0=x)` on a solved chain | the stored state | `TypeError`, as on a fresh chain (get-gs-wf0) |
| non-Hermitian `submode="KPM"` after `set_gs()` | a spectrum built on the left state of an earlier solve | `RuntimeError` naming the missing left state (nh-injected) |
| `gs_energy(wf0=x)` on a non-Hermitian chain | the NH-DMRG energy, x dropped | `TypeError`; `reconverge=False` takes x (nh-injected) |

**And these now work:** on `"julia_live"`, `set_gs()` and
`gs_energy(wf0=x)` on a solved chain, which raised `AttributeError` and
`TypeError`; `gs_energy_generalized()` on a v3 MPO Hamiltonian, which raised
`AttributeError` (-3.59799449, the `MultiOperator` route's value); and the
first correlator after a plain NH solve no longer repeats the solve.

### The 2026-09-25b hole hunt

A sixth hunt (`docs/audit_2026_09_25b_hole_hunt.md`, four lenses over the
single commit `e7b1196` that fixed the open items above) recorded 29
findings and two unreviewed leads, and its fix pass found one more
(finding 30). Three of the 29 came from that commit and the rest are
older, reached by probing next to it, and seventeen are one family: a
threshold in absolute energy units, which the relative term cutoff of
`e7b1196` let a Hamiltonian or an operator written in small units reach
for the first time. Every one is fixed, and both compiled extensions were
rebuilt. Each item below names its finding; the record carries the
reproduction that was actually run, and every number is from it.

**Results that are not comparable across this change.**

- **A state whose norm is not one**, set with `set_gs()`,
  `set_initial_wf()` or `set_initial_wf_guess()`, or passed as `wf0=` with
  `reconverge=False`, is now normalized once, where it becomes the chain's,
  on every backend. Before, `e0`, the session's `vev()` and the energy
  fluctuation divided by $\langle x|x\rangle$ while KPM, CVM, TD, TDZ,
  ROOTN, `evolve_and_measure()` and, on `mode="ED"` and `"julia_live"`,
  `vev()` did not, so each of those now drops by exactly
  $1/\langle x|x\rangle$. On a 4-site Heisenberg chain at $x=2s$, $s$ its
  ground state: the KPM sum rule of $(S^z_0,S^z_0)$ goes from 0.999995 to
  0.249999, `evolve_and_measure(Sz0*Sz1)` at $t=0$ and ED's `vev(Sz0*Sz1)`
  from $-0.910684$ to $-0.227671$, `gs_energy_fluctuation()` on ED and
  `"julia_live"` from 9.696152 to 0 ($8\times10^{-9}$ on `"julia_live"`),
  and `"julia_live"`'s
  `get_excited_states(n=2)` from $[-6.464102, -0.957107]$ to
  $[-1.616025, -0.957107]$. `get_gs()` hands back $x/\lVert x\rVert$, and
  `get_rdm()` is the density matrix of the ray on all four backends, where
  it was $\rho/c^2$ for a state of norm $c$ (trace 0.25 at $c=2$). An
  explicit `wf=` to `evolve_and_measure`/`evolution_ABA` is left as given
  (findings 1 and 11).
- **Readers after `gs_energy(wf0=x, reconverge=False)` on a route that
  resolves to ED** (the chain's `mode="ED"`, a `mode="ED"` call, or v3's own
  fallback below three sites) measure x, where the ED ground state stayed
  on the chain: on a 4-site Heisenberg chain with $0.4S^z_0+0.3S^x_3$,
  `vev(Sz0)` goes from $-0.2286763037$ to $\langle x|S^z_0|x\rangle$,
  $-0.1089088536$ and $0.0390101221$ for the random states drawn on
  `"python"` and v3. The returned energy stays the lowest eigenvalue
  (finding 2).
- **A chain whose `mode` is `"DMRG"` no longer overrides a `mode="ED"`
  call**, so the ED cross-check is ED again: `gs_energy(mode="ED")` on an
  8-site Heisenberg chain in a staggered field at `maxm=2` goes from
  $-3.6734578613$ to the exact $-3.7040879103$, and
  `get_correlation_matrix(T=1)`, which is ED only, from occupations up to
  0.149 off the Fermi function to $5.6\times10^{-16}$, and from 4.2 s to
  0.1 s (finding 3).
- **`gs_energy(reconverge=True)` and `gs_energy(maxde=...)` on a solved
  chain** reach the solver, with `get_gs()` alike: the first sweeps from the
  stored state ($-4.2548001917$ to $-4.2548333556$ on a 10-site Heisenberg
  chain at `maxm=6` and one sweep, `"python"`), and the second refines
  ($-4.1431954920$ to $-4.2580352072$ at `maxm=3`, exact $-4.2580352073$)
  (finding 5, and the 2026-09-25 record's `maxde=` lead).
- **`"julia_live"` solves on a Hamiltonian whose couplings skip a site**
  leave the product state they were trapped in (§3): the ground energy goes
  from $-0.5$ to $-1.0$ on the Heisenberg chain on the even sites of 6 and
  from $-1.5$ to $-3.232051$ on an 8-site chain with next-nearest-neighbour
  exchange only, `Thermal_Spin_Chain` at $T=0$ from
  $\langle H\rangle=-0.5$ to $-1.0$, `gs_energy_generalized` from
  $-0.833333$ to $-1.496331$, the non-Hermitian solve from
  $-1.4997+0.0994i$ to $-3.219401$, and the lowest excited state from
  $-3.190943$ to $-3.232051$, all now exact. Every other `"julia_live"`
  solve moves within its run-to-run noise, and a warm 16-site solve costs
  about 40 per cent more (finding 7).
- **`gs_energy()` and `e0` after `gs_energy_generalized()`** are the
  generalized state's own energy (§4), where they were $\lambda$: on a
  4-site Heisenberg chain in a field of 0.3, from $-2.162930$ to $-1.385986$
  for $A=1+0.8S^z_0$, from $-0.808013$ to $-1.616025$ for $A=2\,\mathrm{Id}$
  and from $-1.115761$ to $-1.565921$ for $A=1.5+0.4S^z_0$, on `"python"`,
  v3 and `"julia_live"`, and on a non-Hermitian chain the biorthogonal
  energy of the pair. $\lambda$ is still the return value and is kept as
  `sc.lam_generalized`. Every KPM, CVM, ROOTN and TDZ spectrum afterwards
  moves rigidly by $\lambda-E_{w_g}$ onto the lines TD and EX already gave
  ($-0.777$ for $A=1+0.8S^z_0$, $+0.808$ for $A=2\,\mathrm{Id}$), and on
  `"julia_live"` the KPM window takes its lower edge from a solve of $H$,
  so the calls that raised "KPM moments diverging" return, and the
  $A=1+0.8S^z_0$ line's height goes from 1.2248 to 1.3037
  (findings 8 and 10).
- **`submode="CVM"` whenever $\eta\lVert B|\mathrm{GS}\rangle\rVert$ is
  small, and on exact solves at small $\eta$** (§6): on a 6-site Heisenberg
  chain with $0.3S^z_0$, every frequency of $(S^z_0,S^z_0)$ at an operator
  scale of $10^{-4}$ was the flat $\eta\langle AB\rangle/\pi$ (0.0159 after
  dividing by $\epsilon^2$) and is now the ED curve, and the same for
  $sH$ at $s=10^{-4}$; `get_kondo_spectrum(mode="DMRG", submode="CVM",
  order=2, T=0)` at its default `delta=2e-6` on three spins at
  $J=10^{-3}$ goes from about $10^{-8}$, flat, to the exact curve on the
  same grid (4.6981 at the ends, 0.6763 in the middle); the on-line point
  $\omega_0=0.52710639$ of that 6-site chain goes from
  $1.5915\times10^{-4}$ to 13.2636 at $\eta=2\times10^{-3}$ and from
  $1.5915\times10^{-5}$ to 132.6333 at $\eta=2\times10^{-4}$, as ED; and on a
  10-site chain on a 121-point grid, v3, 10 wrong points (up to 0.989 of
  the peak) become none at $\eta=0.05$, and 45 become none at $\eta=0.02$.
  At unit scale the tolerance tightens by $1/\lVert b\rVert$ (tenfold at
  $\eta=0.2$), so ordinary curves move within the old tolerance, the
  6-site one from $6.8\times10^{-7}$ to $6.7\times10^{-9}$ of the peak on
  `"python"`. A truncated solve still stops early and warns, and is not
  converged either way: a 20-site chain at `maxm=cvm_maxm=30` gives
  0.30333897 at $\omega=0.3$ where it gave the flat 0.01193662. The
  121-point grid takes 1214 s where it took 677 s, and a truncated point
  about twice as long. `applyinverse` stops relative to the norm of the
  vector it inverts against, so `CVM_explicit` on
  $(\epsilon S^z_0,\epsilon S^z_0)$ is $1.4\times10^{-6}$ of the peak off at
  every $\epsilon$ on v3, where it was 0.37 off at $\epsilon=10^{-4}$
  (findings 13 and 14).
- **Non-adjoint pairs under `CVM_explicit`, the non-Hermitian CVM and INV,
  and `cvm_solver="variational"`** return their own $C[A,B]$ (§6), where an
  absolute adjoint gate answered small pairs with another pair's density:
  `CVM_explicit` on $(10^{-2}S^x_0,10^{-2}S^y_1)$ from 2.004 of the peak off
  to $3.5\times10^{-5}$, the variational solver on
  $(10^{-2}S^z_0,10^{-2}S^z_3)$ from 2.124 to $5.9\times10^{-8}$, and ED's
  non-Hermitian CVM/INV on $(10^{-5}S^x_0,10^{-5}S^y_1)$ from 2.064 to
  $1.4\times10^{-15}$ (finding 16).
- **Every finite-temperature `Thermal_Spin_Chain` result** (§9). At
  $T=0.5$, on 10 sites ($\langle H\rangle$, `"python"` DMRG at `maxm=64`)
  from $-2.777892$ to $-3.166391$ (exact $-3.166396$), on 12 sites from
  $-3.287097$ to $-3.849203$ (exact $-3.849213$), on 6 sites on `mode="ED"`
  from $-1.674494$ to $-1.800863$, and on 3 sites from $-0.754223$ to
  $-0.769459$ (exact $-0.769460$), now the same at every scale and under a
  constant offset, where an offset of 20 gave 0.393848. On that 3-site
  chain in a field $B$ at $T=B$, $\langle S^z_{\rm tot}\rangle$ goes from $-0.089480$,
  $-0.013179$ and $-0.002545$ at $B=10^{-2}$, $5\times10^{-3}$ and
  $10^{-3}$ to $-0.231057$ at all three (exact $-0.231059$). A float $T$
  above 5 returns ($-0.071119$ at $T=5.5$) where it raised
  `ZeroDivisionError`, and a numpy scalar above 5 gets its temperature
  ($-0.055408$ at `np.float64(7.0)`) where it got $T=\infty$. The
  2026-09-25 thermal-bypass numbers move with it, `tc.MBChain.gs_energy()`
  at $T=1$ on 3 sites from $-0.416388$ to $-0.428230$ and `vev(Sz0*Sz1)`
  from $-0.069398$ to $-0.071372$. On `"julia_live"` a 4-site chain at
  $T=0.5$ comes out $2.3\times10^{-5}$ off where the other backends are
  $2\times10^{-8}$ off, since its band-edge solves returned a narrower
  width (not examined further). The cost grows with $\beta W$: 8.6 s where
  it was 4.9 s on 12 sites at $T=0.5$, and 19.8 s where it was 0.7 s for
  the field chain at $B=10^{-3}$ (findings 17 to 19).
- **`get_excited(n, mode="ED")` above 2000 states in small units** keeps
  every copy of a degenerate level: on a 12-site ferromagnet at
  $s=2\times10^{-7}$ the six-fold ground level came back with a magnon at
  $-2.715926s$ in place of a copy of $-2.75s$ in 8 of 8 calls, and the
  calls that stalled at $s=10^{-5}$ and $10^{-6}$ return. Below an infinity
  norm of 1 the levels also move at roundoff (finding 20).
- **`submode="ROOTN"` in small units** keeps its Lanczos basis, where it
  collapsed to the seed alone and returned one Lorentzian: the peak of
  $sC_s$ on a 6-site chain goes from 0.393371 to the unit-scale 0.157205 at
  $s=10^{-12}$ on ED and $s=10^{-10}$ on v3 (finding 21).
- **A KPM cross-correlator of two small operators** is no longer read as
  an autocorrelator: $C[\epsilon S^z_0,\epsilon S^z_3]/\epsilon^2$ at
  $\epsilon=1.2\times10^{-10}$ and $10^{-11}$ was $C[S^z_3,S^z_3]$, 2.070 of
  the peak off, and is now $C[S^z_0,S^z_3]$ to $10^{-14}$ on v2, v3 and
  `"python"` and to $7\times10^{-5}$, its run-to-run noise, on
  `"julia_live"`; `get_distribution` likewise, from 1.935 to $10^{-14}$
  (finding 23).
- **VUMPS in small units or next to a large constant**, on v3 and
  `"python"`, reports `converged=True` where it could not: TFIM at $D=8$
  from $s=0.1$ down to $10^{-8}$ and at constant offsets of $+10$, $+100$
  and $-100$ on v3; below about $s=10^{-6}$ the energy moves too, $e_0/s$
  from $-0.440126707917$ to $-0.440127030549$ at $s=10^{-8}$
  (finding 24).
- **v3 iDMRG in small units**: the energy density of TFIM is
  $4.8\times10^{-12}$ off the closed form at every $s$ down to $10^{-14}$,
  where it was 0.12 off at $s=10^{-13}$ and of the wrong sign at $10^{-14}$
  (finding 27).
- **NH-DMRG in small units or next to a large constant**, on v2, v3 and
  `"python"`, lands on the lowest level where it returned an excited one:
  $E_0/s$ on a 6-site Heisenberg chain with $0.3iS^z_0$ at $s=10^{-7}$ goes
  from $-0.9904-0.0568i$ to $-2.4610410218$ on v2, $E_0-c$ at
  $c=5\times10^5$ from $-1.9919-0.1109i$ to $-2.4610374186$ on `"python"`,
  and v3 at $s=10^{-13}$ from 0.570 off to $7\times10^{-15}$. At unit scale
  the tie window between Ritz values is about three times wider than it
  was, which moved nothing measured (findings 25 and 27).
- **v2 and v3 Hamiltonians whose duplicate terms cancel** are solved at the
  scale of the MPO they build (§2): $sH+S^z_0-S^z_0$ at $s=10^{-10}$ from
  0.09 to 0.53 off in $E_0/s$ on a 6-site Heisenberg chain to
  $5\times10^{-15}$. On v3 the XX chain at $J=1$, whose realified
  coefficients are 0.5, now also solves at scale 2, moving within its
  run-to-run noise (finding 28).
- **`"python"` operators whose largest coefficient is below 1** are built
  at unit scale (§2): a Heisenberg MPO at $s=10^{-7}$ goes from
  $1.1\times10^{-9}$ off relative to itself ($2.5\times10^{-4}$ at
  $s=2^{-40}$) to $10^{-15}$ at every scale, on numpy with OpenBLAS, and
  every `"python"` `MultiOperator*MPS` in small units moves with it,
  $\lVert(sH)|u\rangle\rVert/s$ reading 0.897242774928 at every $s$ down to
  $10^{-16}$, where it read 1.432 at $10^{-16}$ (finding 30).
- **`mpsalgebra.lowest_energy_arnoldi` in small units**, a non-default
  route: $E_0/s$ on a 4-site Heisenberg chain at $s=10^{-6}$ goes from
  $-1.6150192976$ to $-1.6160253791$, and at $s=10^{-7}$ with
  `delta=s*1e-3` from $+0.3510023868$ to $-1.6160254038$ (lead
  `scale-arnolditk-absolute-stop`).

**New attributes.** `sc.lam_generalized` holds $\lambda$ after
`gs_energy_generalized()`; `tc.anneal_step` and `tc.anneal_order` set the
thermal stepper (§9); `sites.SETTINGS` is the explicit list of the 36
settings a chain constructor accepts (§1); and on `mode="ED"` the state
gains `normalize(tol=)` and `norm()`, as on the MPS backends (§2).

**Quieter changes.** With `verbose` on, v2 and v3 print one line before
each solve that runs at $2^kH$, saying that the energies logged below it
are $2^k$ times those of the operator (finding 29); the returned energies
never were. NH-DMRG's convergence certificate is relative to the
Hamiltonian's units and constant, so a run it used to accept silently in
small units or next to an offset now retries up to `ntries` times and
warns with its "best relative residual" (finding 26). `State.normalize()`
on `mode="ED"` prints the MPS backends' warning where it was silent below
its floor (finding 22).

**And these now raise, or now work, where they used to do something
else:**

| Call | Was | Now |
|---|---|---|
| a constructor keyword naming one of nine attributes that are not settings (`hopping`, `hubbard`, `pairing`, `exchange`, `fields`, `resorder`, `resordered_indexes`, `hubbard_matrix`, `fit_td`) | accepted; `hubbard=2.0` added $2\,\mathrm{Id}$ to the Hamiltonian | `TypeError` naming the key, `Thermal_Spin_Chain` included; the last five are gone from the chain (finding 4) |
| a misspelled keyword (`wf=`, `reconverg=`) to `gs_energy()`, `get_gs()` or `get_excited(n=1)` on a solved chain | swallowed, the stored answer returned | `TypeError`, as on a fresh chain (finding 5) |
| a reader on a chain with no Hamiltonian | an error not naming the cause | `ValueError` saying to call `set_hamiltonian()` (finding 6) |
| `gs_energy(H=H2)` on a non-Hermitian chain | H2's pair stored as the chain's state | `TypeError` naming `nhdmrg(H=...)` (finding 9) |
| `get_gs(wf0=x, reconverge=False)` on a route that resolves to ED | `TypeError` | $x/\lVert x\rVert$ (finding 2) |
| an MPS as `wf0=`, or a misspelled keyword, to `gs_energy()` on a route that resolves to ED | ignored | `TypeError` (finding 2) |
| a set state whose norm is zero or not finite | `None` stored as the state | `ValueError` (finding 1) |
| an unknown single-site name on an ED spin chain (`ISy`, `Adag`) | `RuntimeError: No active exception to reraise` | `ValueError` naming it (finding 6) |
| `mode="ED"`, `submode="ED"` with the averaged manifold wider than `delta` | silent | `RuntimeWarning` (finding 15) |
| `Thermal_Spin_Chain` with a negative or NaN `T` set after construction | the ground state | `ValueError` (finding 19) |
| `get_rdm(i=ns-1)` on `"julia_live"` | `BoundsError` | the matrix (finding 12) |
| `get_rdm()` or the bond entropy under an ED mode on `"julia_live"` | the DMRG matrix, or `AttributeError` | `NotImplementedError`, as on the other backends (lead `session-julia-ed-guard-carveout-rdm-bond-entropy`) |
| `CVM_explicit`, or the non-Hermitian CVM/INV, on a non-adjoint pair | `NotImplementedError` | $C[A,B]$ (finding 16) |

Results from before this pass are not comparable wherever a number above
moved; everywhere else the calculation is the one it was.

### The 2026-09-26 Kondo exchange diagram

Not an audit: a check of the Kondo spectrum against the paper found that
its eq. 25 puts the third-order Kondo term's exchange-diagram log at
$eV+\epsilon_{im}$ where the second-order T-matrix of its own
Hamiltonian puts it at $eV-(\epsilon_f-\epsilon_m)$ (§17, "Where the
exchange log sits"). `get_kondo_spectrum` now uses the latter on both
`mode="ED"` and `mode="DMRG"`. Every third-order spectrum with an
inelastic transition out of an occupied state moves, by up to 5–20% of
the third-order term at $T=0$ and a few per cent of the total at 1 K
(the Fig. 7d 10 T overshoots from 1.226/1.183 to 1.248/1.203); zero-bias
values, a free $S=1/2$ at $B=0$, `order=2` and the potential term do not.
Results from before are not comparable. The lower-level
`kondospectrumtk.twotime.kondo_term_from_two_time` now takes
`(t, G, Gx)` triples and raises on the old `(t, G)` pairs, and its
kernel `K_W` is replaced by the one-sided `K_F`.

### The 2026-09-26 review of `"python"` real-time evolution

Not an audit: a check of `itensor_version="python"`'s real-time evolution
against exact propagation. The integrators themselves were right. Two-site
and one-site TDVP reproduce $e^{-iH\,dt}$ to $10^{-11}$ at full bond
dimension on spin-1/2 (long-range and Dzyaloshinskii-Moriya), spin-1,
Jordan-Wigner fermion and boson chains, at real and complex $dt$, and below
full bond dimension they track ED as closely as v3 does. Three things
around them changed numbers:

- **The Krylov exponentiator** behind every `"python"` TDVP route (TD,
  TDZ, `evolve_and_measure`, `evolution_ABA`, METTS, the infinite-chain
  window, the Kondo two-time construction) now stops when
  $|z|\,\beta_k\,|[e^{zT_k}]_{k1}|<10^{-10}$ for $e^{zH}$, an error
  relative to the evolved vector and free of units. It used to stop on
  $\lVert v\rVert\,\beta_k\,|[e^{zT_k}]_{k1}|$, which carries the units of
  $H$ and the norm of the state, and it returned a step its 50-vector
  budget could not take unconverged (0.31 off at $|z|$ times the spectral
  width equal to 100); such a step is now split. This closes the "absolute
  Krylov error goal" the 2026-09-25 record left open, on `"python"`:
  $C[\epsilon S^z_0,\epsilon S^z_3]/\epsilon^2$ under `submode="TD"` was
  $8.8\times10^{-2}$ off $C[S^z_0,S^z_3]$ at $\epsilon=10^{-8}$ and $0.24$
  at $10^{-9}$, and is $10^{-11}$ at both, and a Néel quench under $sH$ at
  $dt/s$ was $0.48$ off ED at $s=10^{-12}$ and is at the $2.9\times10^{-6}$
  of $s=1$. At ordinary units results move below $10^{-10}$. v3's
  `applyExp` is vendored ITensor and keeps its absolute goal.
- **`evolve_and_measure` and `evolution_ABA`** on `"python"` (TDVP,
  TDVP_GSE, TEBD) and on v3 TEBD now put the state back to its initial
  norm after every step, as v3's TDVP and every `"julia_live"` loop
  already did. Real-time evolution conserves the norm, so what the
  truncation removes from it is error, and it used to scale every later
  $\langle\psi(t)|O|\psi(t)\rangle$: on a 12-site Néel quench at
  `maxm=8`, $\langle\psi|\psi\rangle$ fell to 0.982 by $t=5$ under TDVP and
  to 0.970 under TEBD, and $\langle H\rangle$ drifted by
  $4.9\times10^{-2}$ where v3 drifted by $1.8\times10^{-4}$ (now the
  same $1.8\times10^{-4}$ on both). Nothing moves where nothing truncates,
  and the `quench` loops behind `submode="TD"` always renormalized.
- **`tevol_method="TDVP_GSE"` on `"python"`** now normalizes each Krylov
  vector $H^k|\psi\rangle$ before choosing the new directions, as v3's
  expansion does. The choice used to depend on $\lVert H\rVert$: that
  8-site Néel quench was $1.0\times10^{-4}$ off ED at $s=1$ and
  $1.3\times10^{-3}$ at every $s\le10^{-4}$, and is $2.7\times10^{-5}$ at
  all of them.

Results from before are not comparable where these apply. The
regressions are in `tests/test_pyitensor_time_evolution_review.py`. One
thing was measured and left as it is, on every backend: under
`TDVP_GSE` the bond dimension stops growing after `tdvp_gse_sweeps` steps
(3 by default), so a quench whose entanglement keeps growing saturates.
On the 12-site Néel quench the largest error up to $t=5$ stays near
$2\times10^{-3}$ from `maxm=16` to 64, where `"TDVP"` reaches $9\times10^{-7}$ at
`maxm=64`. Raise `tdvp_gse_sweeps` to the number of steps, or use
`"TDVP"`, for such a run.

### The 2026-10-14 documentation pass

These bugs were found while the user guide was rewritten. The regressions
are in `tests/test_docs_pass_2026_10_14.py`. Four fixes change numbers:

- **DMRG on `itensor_version=2` and `3` now does 4 Davidson steps per
  two-site solve**, where it did ITensor's default of 2. With 2 steps a
  chain whose Hamiltonian conserves a charge the sites do not (QNs are off
  by default) could stop short of its ground state at the default
  `nsweeps=15`. A 4-site spinless chain with hopping and a
  nearest-neighbor interaction gave between -1.6215 and -1.7015600 over
  repeated runs, against ED -1.7015621187. It now gives the ED value to
  1e-15 in every run, and a 30-site chain of the same kind moved by about
  1e-6. Every v2 and v3 ground-state energy can move a little. A sweep
  costs about 1.5 times more. `"python"` already solved each two-site
  problem to convergence and is unchanged.
- **The chain returned by `meanfield.spinchain_meanfield` reports the
  mean-field energy.** Its Hamiltonian now includes the constant
  $-(1-p)\sum_{ij}J_{ij}\langle\mathbf S_i\rangle\cdot\langle\mathbf S_j\rangle$.
  Before, its `gs_energy()` counted the decoupled exchange twice: -2.5
  against -1.25 for a 6-site Heisenberg chain in the Néel state. The
  state and the magnetization do not change.
- **`get_fidelity(fmode="PT", n=...)` uses `n`.** The sum used to run over
  the default number of states of `get_excited_states()` whatever `n` was:
  2 states on DMRG and 10 on `mode="ED"`. Now it is `n` states on both,
  with the default `n=2`. An ED result computed with the default changes.
- **`wf.get_dm(inds=...)`** used the first `len(inds)` sites whatever
  `inds` said. Only `inds` of the form `range(k)` were right.

These used to fail and now work:

| Call | Was | Now |
|---|---|---|
| `Parafermionic_Chain(n, Z=2)` | process abort on v2/v3 (also with `mode="ED"`), `ValueError` on `"python"` | works on ED, v2, v3 and `"python"` (the transverse-field Ising chain) |
| `get_charge_gap(mode="ED")` | `TypeError` | works, agrees with DMRG |
| `get_dynamical_correlator(mode="ED", submode="ED", dex=...)` after `set_gs()` | `TypeError` | works; `dex` has no effect on a set state |
| `get_full_SS_correlator(mode="ED")` | left the last state of the ground manifold set on the chain | the chain is left as it was |
| infinite chain `gs_energy()` that does not converge | only `converged=False` | also a `RuntimeWarning` with the reason |

The last one matters for a J1-J2 chain at $J_2=0.4$ on a one-site cell.
Its ground state is dimerized, so no uniform state of one site is a fixed
point. On `"python"` VUMPS at `maxm=4` it gave +0.006, -0.001, +0.154 and
-0.050 in four runs, and -0.380 at `maxm=30`, all unconverged. On a
two-site cell it converges to -0.3801177 at `maxm=4`.

### The 2026-10-15 effective Hamiltonian

- **`get_heff` and the two fits in `effectivehamiltonian.py` take a
  `projector=`, the model space of the effective Hamiltonian.** With it,
  the $n$ lowest eigenstates are projected on the model space and Löwdin
  orthonormalized, and the fit is $H_\mathrm{eff}=\sum_nE_n|\tilde n\rangle\langle\tilde n|$
  (des Cloizeaux), which has exactly the eigenvalues $E_n$.
  `effectivehamiltonian.single_occupancy_projector(fc)` is the singly
  occupied space, where the spin operators of a Hubbard chain act. Without
  `projector=` the call is unchanged and returns the same numbers as
  before: the operators are fitted inside the span of the eigenstates.
- **The exchange of the Hubbard dimer changes when the projector is
  passed**, which the user guide and its figure now do. Without it the
  singlet carries doubly occupied weight, where $\mathbf S_0\cdot\mathbf S_1=0$,
  and the fit gives $J=(E_T-E_S)/(1/4+3w/4)$, with $w$ the singly occupied
  weight of the singlet. With it, $J=E_T-E_S$, on ED and on DMRG:

| $U/t$ | without projector | with projector | $E_T-E_S$ |
|---|---|---|---|
| 1 | 2.18109 | 1.56155 | 1.56155 |
| 4 | 0.93064 | 0.82843 | 0.82843 |
| 20 | 0.19949 | 0.19804 | 0.19804 |

- The check for linearly dependent states in `orthonormalize` is now
  relative to the largest eigenvalue of the Gram matrix (1e-10), not a
  test for a non-positive one. A manifold larger than the model space
  raises a `ValueError` that names the model space.

### The 2026-10-15 infinite chains

No returned number moves. Two kinds of state now give a `RuntimeWarning`
when an observable is read off them
(`tests/test_audit_2026_10_15_infinite.py`).

- **iDMRG on a one-site cell can end in a dimerized state.** On the
  spin-1/2 Heisenberg chain the central bond of the growing chain
  alternates between a strong and a weak bond from one step to the next
  ($3\langle S^z_0S^z_1\rangle=-0.4721$ and $-0.4140$ at `maxm=16`), so the
  fixed point of iDMRG at finite `maxm` has a period of two sites. The
  extraction of the cell is exact: the cell reproduces both bonds of the
  growing chain, AKLT at `maxm=2` and Majumdar-Ghosh on a two-site cell
  give exact correlators on both backends, and on `n_uc=2` the mean of the
  two bonds is the energy per site to $4\times10^{-7}$ at `maxm=16`, the
  truncation error (unchanged from `etol=1e-10` to `1e-13`). On `n_uc=1`,
  `correlator("Sz",0,"Sz",1)` reads only the first bond of the cell
  ($3\langle S^z_0S^z_1\rangle=-0.4137$ against $e=-0.4431$ at `maxm=16`),
  and the energy per site alternates between macro-iterations, so
  `converged` stays `False`. `gs_energy`, `vev` and `correlator` now warn
  when the Schmidt spectra of the two bonds of the cell differ, with
  their entanglement entropies (0.909 and 0.968 at `maxm=16`). The
  alternation of the two-site cell decreases with `maxm`: bonds $-0.4970$
  and $-0.3887$ at `maxm=8`, $-0.4719$ and $-0.4143$ at 16, $-0.4607$ and
  $-0.4256$ at 32. VUMPS on the same two-site cell at `maxm=16` finds a
  lower energy ($-0.44311147$ against $-0.44308908$), with nearly equal
  bonds and Neel order instead.
- **An unconverged VUMPS state gives wrong correlators while its energy
  looks right.** On the Heisenberg chain on one site at `maxm=16` both
  backends give $e=-0.44284628$, while the sum of the bond correlators is
  $-0.391$ on `itensor_version=3` and $-0.467$ and $-0.434$ in two runs
  on `"python"`, with $\langle S^z\rangle\neq0$ and a gauge mismatch of
  1.5. VUMPS does not converge on this one-site cell; the reason was not
  investigated. `vev`, `correlator` and `excitation_energies`
  now warn when `converged` is `False`, with the gauge mismatch.

### The 2026-10-15 fidelity susceptibility

- **`get_fidelity(fmode="derivative")` on a ground state that is
  degenerate within `delta` changed.** It returned $|\det U_d|$, with $U_d$
  the second difference of the overlap matrix of the manifold, which scales
  as $\chi^g$ for $g$ states. It now returns the second difference of
  $|\det U|$, the same form as for a single state, which is the sum of
  $\chi$ over the $g$ states:
  $\sum_{a\in\mathrm{GS}}\sum_{m\notin\mathrm{GS}}|\langle m|H_1|a\rangle|^2/(E_m-E_0)^2$.
  With a single ground state nothing changes. Open Ising chain,
  $h_0=4\sum S^zS^z$, $h_1=2\sum S^x$, `dl=0.02`, $\chi/n$:

| case | before | now |
|---|---|---|
| ED, $n=12$, $\lambda=0.6$, `delta=1e-4` (one state) | 0.19304 | 0.19304 |
| ED, $n=12$, $\lambda=0.6$, `delta=1e-2` (doublet, split 2.8e-3) | 0.3454 | 0.3421 (= 0.1930 + 0.1490, even plus odd) |
| ED, $n=8$, $\lambda=0$, exact doublet, total $\chi$ | 0.7657 | 1.74996 (exact 1.75) |
| DMRG v3, $n=24$, $\lambda=0.6$, default `delta` | 0.4357 | 0.2694 |

- The two states of the doublet do not have the same $\chi$ on an open
  chain, so the new value is not twice the value of one state. A call with
  `delta` below the splitting, on DMRG, still gives a meaningless number
  (55 at $n=24$, $\lambda=0.6$, `delta=1e-12`): DMRG lands on an arbitrary
  superposition of the two states, and that path did not change.
- An unknown `fmode` raises `ValueError`; it returned `None`.

### The 2026-10-22 tangent-space Krylov route

- **`get_kondo_spectrum(mode="DMRG")` without a `submode` changed on
  `itensor_version=3` and `"python"`.** The default was `"KPM"`, with the
  second-order and potential terms from the broadened dynamical correlator
  and the Kondo term from two-time TDVP. It is now `"TASK"`, the exact sums
  of `mode="ED"` over the tangent-space Krylov spectrum of the ground state
  (arXiv:2510.07279), with no frequency or time grid. The result is exact
  when `maxm` saturates the Hilbert space (`cutoff=0`) and `nkry` exhausts
  the Krylov space. On `itensor_version=2` and `"julia_live"` the default
  is still `"KPM"`.

| case | before (`"KPM"`) | now (`"TASK"`) |
|---|---|---|
| 3-site chain of the Kondo guide page, against ED | 0.5% off, 119 s | 1e-15, 0.02 s |
| S=1 impurity and 4 spins, saturated, against ED | broadened by `delta` | below 1e-9 |
| 10-site S=1 impurity chain, saturated, `nkry=400` | not run (two-time TDVP too slow) | 2e-11 |

- With the implicit default, the grid keywords of the old route (`es`,
  `delta`, `dt2`, `n_t2_half`, `dtau`, `n_tau_half`) raise `TypeError`,
  whose message says to pass `submode="KPM"`. An explicit `submode="KPM"`
  gives exactly what the default gave before.
- On a chain too short for the session (v3 below 3 sites, `"python"` on 1
  site), the TASK route uses the exact T=0 ED spectrum, as the other DMRG
  routes do.
- `get_dynamical_correlator(submode="TASK")` is new on both backends;
  nothing it replaces changed.

## The 2026-10 audit

`docs/audit_2026_10_hole_hunt.md`. No fix changed a number that was
returned before. `taskdmrg.get_poles` gained the `missing_weight` entry and
a warning; the potential term's coverage warning now fires on the spinful
fermion chains; `TaskKondoSpectrum` warns when handed a state above the
ground state. `get_kondo_spectrum(order=3)` with a correlator submode on a
chain too short for the session returns the exact ED Kondo term where it
raised `AttributeError`, and raises `NotImplementedError` on v2 where it
raised `AttributeError`. A non-integer `nkry` raises where it was cut to an
integer on the TASK correlator.

## The 2026-10-23 audit

`docs/audit_2026_10_23_hole_hunt.md`. Two calls return different numbers
now, and in both the old number was wrong:

| Call | Chain | Before | After |
|---|---|---|---|
| `excited_vev(Sz[0]*Sz[1], n=3)`, every backend and `mode="ED"` | 4-site XXZ, Jz=0.7 | the ground-state value, once, whatever `n` | one value per state, equal to ED to 1e-5 |
| `get_bond_entropy` of `2*wf` on v2 and v3 | 8-site XXZ, Jz=0.7 | 2.08 to 3.52 above the exact entropy | exact to 1e-10 |

The bond entropy of a unit-norm state, every solver output, is unchanged.
Four calls raise where they returned a wrong number: `vev(O, T>0)` on DMRG
(`NotImplementedError`; it returned the T=0 value), `vev` with an unknown
keyword on DMRG (`TypeError`), `Spin_Chain.get_correlator(name=...)`
(`TypeError`; it returned <Sz Sz> for every name), and `metts_vev` with a
non-Hermitian basis operator, or with an all-diagonal basis whose charge H
conserves (`ValueError`; `("N",)` on a hopping chain returned the value of
one particle-number sector with an error bar of 0). `Fermionic_Chain.excited_vev(mode="ED")`
works where it raised a matmul `ValueError`.

Afterwards, while fixing the broken examples. `submode="maxent"`,
`submode="CVMimag"`, `get_distribution_maxent` and
`reconstruct.reconstruct_distribution` return a result where they raised
`NotImplementedError`, since `dmrgpy.maxenttk` and `dmrgpy.padetk` now
exist. `"CVMimag"` returns `-Im G/pi`; its code had `-2 Im G/pi`, twice the
weight of every other route, which no earlier result could have used since
the route never ran. `Spinon_Chain.gs_energy()` returns the projected
energy (-2.4935771 on 6 sites, equal to the Heisenberg ED) where every call
raised `AttributeError`.

Afterwards, the reviewed leads (the record's last section, findings 6 to
11). Two calls return different numbers now, and in both the old number was
wrong:

| Call | Chain | Before | After |
|---|---|---|---|
| `get_site_entropy`, `get_pair_entropy`, `get_mutual_information`, every backend and `mode="ED"` | any state with a site or pair density-matrix eigenvalue at or below 1e-6, e.g. a 4-site chain in a staggered field with XY coupling 0.003 | the -p ln p of each such eigenvalue dropped: 5.625e-7 | exact: 8.657e-6, at most about 1.4e-5 higher per dropped eigenvalue |
| `gs_energy` and everything after it on `"python"` | two equivalent spins on a `SpinBoson_Chain` (exact swap symmetry inside the first two-site block) | an excited level, -4.470573 in 11 of 12 runs | the ground state, -5.917370 |

Every other fresh `"python"` solve agrees with the old one to its
convergence: the random part that now enters each Lanczos start is there
on the first sweep only, from a generator of its own, so numpy's global
stream and every seeded start are where they were. A warm start takes no
noise and is unchanged. Calls that raise now
where they returned a number: `get_pair_entropy`/`get_mutual_information`
are scale invariant where they raised (or, at norm^2 within 1e-3 of 1, were
up to 3e-4 off per 1e-3); `gs_energy_generalized` with a non-Hermitian
metric (`ValueError`) or one whose `<psi|A|psi>` goes to 0 or below
(`RuntimeError`; A=-1 returned the largest eigenvalue, 2.4936 on a 6-site
Heisenberg chain, and on v3 a singular A aborted the interpreter); and
`metts_vev` with an all-diagonal basis on a chain whose conserved charge H
keeps (`("Nupdn",)`, `("F",)`, `("N2",)`, ...: one charge sector, error bar
0). An NH-DMRG state that did not converge prints its warning again on
every reuse.

## The 2026-10-25 Davidson solver on `"python"`

The two-site solve of `"python"` DMRG is now a Davidson solver with a
diagonal preconditioner, at least 4 steps per bond, as v3 does. Before, it
was Lanczos with up to 200 steps per bond. A ground state in a conserved
sector is much faster: on a 4-cell c-f chain on native spinful sites,
sector (8, 0), `maxm=300`, 20 sweeps on one core, 323 s before and about
20 s now (15 s on v3). Excited states keep a larger budget, 20 steps with
a 1e-8 residual stop. The spectral-bound solve is unchanged.

| quantity | before | now |
|---|---|---|
| E0 of the sector chain above, against v3 (-4.081749584520) | 7e-11 | 5e-12 |
| energy variance of an exact gapped product state (Néel state of a staggered field) | 7e-15 | 2e-12 |
| energy variance of a 16-site Heisenberg chain at `maxm=64` | 9.8e-6 | 9.7e-6 |

So the energy is unchanged at its convergence. The eigenvector of an exact
state is converged a little less, to about 1e-6 in norm, since each bond
stops once its energy is stable. A truncation-limited state is unchanged.

## The 2026-10-29 non-Hermitian real-time evolution on `"python"`

Real-time evolution on `"python"` with a non-Hermitian Hamiltonian was
wrong. Every TDVP route exponentiated the local generator with a Lanczos
recursion, and that recursion is correct only for a Hermitian operator.
This covers two-site TDVP, `tevol_method="TDVP_GSE"`, and `Chain.tdvp_step`
as TDZ and the two-time Kondo construction use it. Now a non-Hermitian MPO
takes an Arnoldi exponentiator. A Hermitian Hamiltonian still takes the
Lanczos one, so its results do not change. Measured on a 4-site Heisenberg
chain with $0.5 S^x_0 + 0.7i S^z_0$ added, $dt=0.05$, 40 steps, as the
largest error of $\langle S^z_2(t)\rangle$ against the exact normalized
evolution:

| backend | before | now |
|---|---|---|
| `"python"`, two-site TDVP | 3.6e-3 | 9.0e-7 |
| `itensor_version=3`, two-site TDVP | 9.0e-7 | 9.0e-7 |

The remaining 9e-7 is the time-step error that the two backends share.
`mode="ED"` returns the unnormalized $\langle\psi|O|\psi\rangle$ for a
non-Hermitian $H$, while both DMRG backends normalize the state after each
step. So ED and DMRG still answer different quantities there; this is not
changed yet.

## The 2026-10-30 Lindbladian spectrum on `"python"`

`Lindblad_Chain.get_spectrum` with random starts now begins its second
branch from a traceless state, as in arXiv:2509.07709. The exact evolution
conserves the trace, so this branch no longer contains the steady state and
resolves the slowest decaying modes instead. A seeded start
(`start=(psi, phi)`) is already traceless, so its numbers do not change.
Measured on the driven, dephased 4-site XXZ chain at the defaults, as the
distance of each ED eigenvalue to the nearest Krylov one:

| eigenvalue | before | now |
|---|---|---|
| steady state | 1.0e-6 | 1.3e-6 |
| gap mode, $-0.1439$ | 2.2e-4 | 8.9e-5 |
| $-0.2281 - 1.6373i$ | 1.9e-4 | 6.2e-5 |
| $-0.2281 + 1.6373i$ | 2.3e-4 | 3.0e-4 |

The magnetization profile of the steady state is unchanged, 2.9e-6 off ED.

`get_krylov_spectrum` on a Hermitian generator no longer runs the contour
probe and takes the angle $\pi/8$ directly. The probe could only return
$\pi/2$ there, so the angle, and every number, is the same unless the
probe misfired on an unconverged slowest eigenvalue. On a non-Hermitian
generator the probe now bisects its angle grid instead of scanning it. The
two give the same angle, since instability grows monotonically with the
angle; they could differ only where the heuristic test itself is not
monotonic.

The non-Hermitian Arnoldi exponentiator now stops on its error estimate
relative to the result rather than to the input vector. A unitary step is
unchanged. A dissipative step that shrinks the vector now takes more
iterations. On the 5-site Bose-Hubbard Lindbladian at dt=0.5 the old test
stopped some local steps after one iteration with a result 5e-19 of the
input. `Lindblad_Chain.get_spectrum` also projects the trace out of its
second branch after every step and sub-steps its TDVP when a step does not
conserve the trace. On chains where neither triggers, as on the driven
4-site XXZ chain, every number above is unchanged. On the seeded 3-site
Bose-Hubbard chain the occupations go from 4.8e-8 to 1.6e-8 off ED, and on
the 4-site one each of the slowest eight eigenvalues comes closer to ED,
by factors 1.1 to 10. The 5-site check gave no steady state at all before (top
eigenvalue +0.485). It now gives $\lambda_1$ 7e-4 off ED and the
occupations 1e-3 off, with spurious modes still in the list; see
`docs/clik_mps_lindblad_plan.md`.

A seeded `Lindblad_Chain.get_spectrum` whose sector identity checks out
now leaves out every Ritz mode whose charge variance
$\langle(Q_\mathrm{ket}-q)^2+(Q_\mathrm{bra}-q)^2\rangle$ exceeds 0.5. So
`lam`, `res` and the index `k` of `obs` can shift where such modes were
present. On the 5-site Bose-Hubbard check four of the five slowest values
were dropped, all with variance 2.4 to 8.8; on 3 and 4 sites nothing is.

## The 2026-11-01 non-Hermitian TDVP_CBE on v3

`tevol_method="TDVP_CBE"` on `itensor_version=3` now takes Arnoldi local
steps for a non-Hermitian H, as `"python"` does, and Lanczos steps for a
Hermitian one, which are unchanged. On a driven 3-site XXZ Lindbladian on
the doubled chain, 20 steps exp(dt L) at dt=0.1 from a product state, the
worst `<Sz_i>` moves by 9e-10 and now equals the `"python"` value to 1e-13.

## The 2026-11-01 Gram threshold of the `"python"` SVD

`pyitensor/svd.py` now trusts its Gram-matrix route only while the
smallest kept singular value is at least 1e-5 of the largest, up from
1e-7, and takes the exact SVD below that. Since the 2026-10-30
refactorization of the Gram factors, the stiff seeded Bose-Hubbard
Lindbladian (3 sites, kappa=10, dt=0.5) came out 8.6e-3 off ED in the
occupations; it is 5.4e-5 now, against 2.6e-5 with the exact SVD
everywhere, and its slowest pair is unchanged at 1.2e-3 and 6.9e-3. On a
30-site Heisenberg chain at maxm=50 the ground-state energy moves by 9e-14
and a KPM `Sz Sz` correlator by 3e-7 at a peak of 0.17. Every `"python"`
result whose SVD keeps singular values between 1e-7 and 1e-5 of the
largest moves at this level.

## The 2026-11-06 ports of `"python"` methods to v3

Two calls on `itensor_version=3` now take a different route, so their
results move. `cvm_solver="variational"` on a v3 chain used to fall back
to the conjugate gradient without a word; it now runs the variational
correction vector, which agrees with `"python"` and with ED to about
5e-12 of the peak on 6-site Heisenberg and spinless fermion chains.
`kpm_finite` on a v3 infinite chain used to build its finite window on
`"python"`; the window now runs on v3, and on a 4-site TFIM window the two
spectra agree to better than 1e-3 relative. The iMPS algebra
(`apply_operator`, `overlap`, `summps` under `gs_method="vumps"`) and
`spectral_weights` raised on v3 before, so no earlier v3 number exists for
them.

## The 2026-11-07 warnings in scripts

No number changes. `algebra/kpmextrapolate.py` installed
`warnings.filterwarnings("ignore")` at import, and every chain imports it,
so every warning of dmrgpy (and of anything else in the script) was silent
outside pytest, which resets the filters per test. The filter is now
limited to the fits of the moment extrapolation, so warnings that were
always issued, for instance the TASK missing-weight warning, the
excited-state fluctuation warning and the metastable-sector warning of
`ysr.subgap_energies`, now appear in plain scripts
(`tests/test_warnings_reach_scripts.py`).

## The 2026-11-07 sector solves on `"python"`

Every `itensor_version="python"` ground state solved inside a conserved
sector (`set_conserved_sector`) moves, because each local Davidson solve
now stops on the scale of H without the charge penalty. With the penalty in
the scale the local solves stalled at 2 matvecs per bond, and the state
kept an admixture of the next state of the sector. On the coupled surrogate
dimer (L=3, J=0.671, Delta=0.1, J12 = t_b = 0.01, maxm=64, nsweeps=20) the
parity-route dI/dV moved from 1.06e-4 to 2.5e-6 of the peak off ED, and its
energy from 6.6e-11 to 5.8e-12 above the ED sector energy. A sector solve
costs 35% to 38% more per sweep. Plain solves, every v3 solve and ED do not
change. `pad_bonds` (TASK) and `nrgthermo` are new and move nothing at their
defaults.

The same day, the other penalized `"python"` routes in a sector moved in the
same way. Excited states (`get_excited_states`) moved by up to 3.6e-11 and
`dmrg_method="CBE"` by up to 1.5e-13, toward sector ED (Heisenberg chains of
6 and 8 sites at Sz=0 and 2). `gs_energy_generalized` in a sector now reports
<H>/<A> of its converged state under the plain H, not the quotient of the
compressed penalized MPO, and moves by 1e-12 to 5e-12 toward the generalized
eigenvalue of the sector block. With `sector_penalty=None` the penalty
strength now follows each new Hamiltonian given to `set_hamiltonian`. On the
coupled YSR surrogate dimer above, the parity-route spectrum moved by at most
2.9e-6 (its error against ED from 2.46e-6 to 2.00e-6 of the peak). Plain
solves on every route are bit for bit unchanged. `expand_bonds` (TASK) and
`nsweeps_warm="auto"` are new and move nothing at their defaults.
`zaverage.stm_poles`, `zaverage_stm_spectrum` and `surrogate.get_stm_spectrum`
now default to `parity="auto"` (before: False). A plain ground state whose
elastic weight is above 1e-6 of the sum rule, a parity mixture, is replaced
by the ground state of its parity sector, so such a spectrum loses its
elastic weight and its split subgap pole (on the 8-site chain near the
transition, poles between 0.0032 and 0.0189 Delta become one pole at
0.0190312 Delta). A state of definite parity gives the same numbers as before,
and at Delta=0 nothing changes. `subgapscan.warm_sweeps(nsweeps, True)` raises instead of returning
1, and `Chain.task_dynamical_correlator` and `Chain.task_projected_spectrum`
of `pyitensor/chain.py` are removed.

## The 2026-11-07 spin chain on an island and the ED of the mixed chain

`set_conserved_sector(Nf=..., Sz=...)` on a `Mixed_Spin_Fermion_Chain` with
both spin and fermion sites was accepted on v3 and `"python"`, with Sz graded
on the spin sites only, so such a sector counted the Sz of the spins and
ignored the Sz of the electrons. It now raises NotImplementedError unless the chain is
pinned to `mode="ED"`, where Sz is the total of spins and electrons. Results
of sector solves on such chains from before are not comparable.
`submode="SECTOR"` on such a chain is refused with a message naming KPM, TD
and CVM. `mode="ED"` on a `Mixed_Spin_Fermion_Chain` is new, and the v3 ns<3
and `"python"` ns<2 fallbacks now give the ED answer there instead of
raising. `ysr.island_chain`, `island_energies` and `island_spin_correlations`
are new. `ysr.bath_quasiparticle_gap` and `zaverage.bdg_poles` take an array
of pairings, and `impurity_spin` reads `fc.tip_spin` when a chain has one;
both are byte-identical on every existing chain, and no `kondo_chain` number
moved (all `tests/test_ysr*.py` pins pass unchanged).

`set_hamiltonian(H)` with the default `restart=True`, and every other path
through `Many_Body_Chain.restart()`, now starts the next v2 and v3 solve from
a fresh random MPS instead of the previous Hamiltonian's state, as
`"python"` already did. A chain reused across Hamiltonians on v2/v3 (a field
or parameter sweep on one chain object, `bandwidth()`, which solves h and
then -h on one clone, `thermal.py`'s plain ground state) moves by its solver
noise, and a sweep across a level crossing in total Sz no longer stays in an
old sector (3.3e-2 at B=0.58 on the Kondo chain c S c S c, in about 40% of
the passes on v3). A solve that was converged moves at the level of its
convergence. `set_hamiltonian(H, restart=False)` and every explicit start
(`set_initial_wf_guess`, `wf0=`) are unchanged. The extensions need a
rebuild (`make pybind`) for this.

The same day, three changes moved `"python"` numbers.
`_davidson_ground_state` no longer stops when its preconditioned correction
vanishes; it takes the residual as the next direction. Only solves that used
to stop there move: on a field-polarized S=1 chain with energies of 1e-2 the
excited states went from 1e-5 to 6e-5 above ED to 1e-17, and the `n_gs` and
`submode="EX"` Kondo spectra on it moved with them (one EX point of
dI/dV/2pi from 5.82 to 0.9287, against 1 on ED). `groundstate.best_gs` (and `get_gs(best=True)`) clears the
session's state before each of its n solves on v2, v3 and `"python"`, so the
n solves are independent fresh starts; before, every solve after the first
was warm-started from the previous answer. The padding strip of one-site TDVP drops weights below 1e-28,
so a padded entangled state evolved with the flag off follows the unpadded
run to 3e-15 instead of 8.9e-8.

## The 2026-11-08 parity push on `julia_live`

Most of what landed on `itensor_version="julia_live"` raised before, so it
moves no number. These results do move, and only on `julia_live`:

- **Bond entropy of a state that is not normalized.** The entropy is now
  that of the normalized state. On an 8-site Heisenberg chain with
  $0.1 S^z_0$, the state `2*gs` at bond 3|4 gives 0.4549713888, where the
  old formula gave 3.7252918892. Unit-norm states do not change.
- **`MPS.aMb` and `vev` are exact contractions.** Before, $M|b\rangle$ was
  truncated at `maxm` and `cutoff` before the overlap. At `maxm=6` on an
  8-site Heisenberg chain, $\langle gs|H|gs\rangle$ was -3.373267500 and is
  now -3.373289247, equal to `gs_energy()`. This moves everything that reads
  `aMb` (the fermionic parity, the explicit density matrix and correlation
  entropy, `thermalvev`) by the truncation of $M|b\rangle$, and nothing once
  `maxm` is large enough for the chain.
- **`gs_energy_fluctuation()` is $\|(H-\langle H\rangle)|\psi\rangle\|^2$,**
  as on the other backends. On a 10-site Heisenberg chain at `maxm=4` it
  went from 9.243220e-02 to 1.215252e-01, the exact value for that state.
- **`bond_ramp` is on by default**, as on the other backends. 24-site
  Heisenberg energies do not change to 1e-10.
- **`set_hamiltonian(H, restart=False)` sweeps from the old state**, and
  `gs_energy(maxde=...)` returns the stored state when its fluctuation is
  already below `maxde`, instead of a fresh random start.
- **Hermitian TDVP uses Lanczos** instead of the KrylovKit default
  (Arnoldi). On 16 sites the evolution differs from the old route by 4e-16.
  The `TDVP_GSE` loop restores the input norm after every step, which
  changes a non-Hermitian evolution and only roundoff for a Hermitian one.
- **`get_kondo_spectrum` defaults to `submode="TASK"` on `julia_live`**, as
  on `"python"` and 3, instead of KPM.
- **`cvm_solver="variational"` runs the variational solver.** Before, it
  ran the conjugate gradient without saying so. At truncated `cvm_maxm` the
  two differ: on 10 sites at `cvm_maxm=6` the conjugate gradient was 0.91 of
  the peak off ED and the variational solver 0.59. Converged, they agree to
  about 1e-6.

## The 2026-11-08 order of an MPO product

`toMPO(A)*toMPO(B)` on `itensor_version=2`, 3 and `"python"` was the
operator `B*A`, with `A` acting first. It is now `A*B`, with `B` acting
first, as for `MultiOperator`, `mode="ED"` and `"julia_live"`. Products of
commuting operators do not change, and neither does the trace of a product
of two. What changes is a product of operators that do not commute: for
`toMPO(Cdag[i])*toMPO(C[j])` with i and j different the sign flipped, and
for `toMPO(Sp[0])*toMPO(Sz[0])` the matrix element came out as that of
`Sz[0]*Sp[0]`. Inside the library, the products are of commuting operators (powers of
H, S^2, parity strings), with one exception. `multioperatortk/longoperator.py`
chains the pieces of a long term; at the default `maxp=4` they act on
disjoint sites and nothing moves, while at `maxp=1` the old order was wrong
(off by 0.15 on a Jordan-Wigner string) and the new one is right.

`atom.get_orbital_cotunneling(mode="DMRG")` raised `TypeError` on every
DMRG backend, at the subtraction of the expectation value from an MPO. It
now builds its operators as MultiOperators and runs, matching `mode="ED"`.
The `mode="ED"` spectra do not change (to 6e-17 on the trigonal d-shell
atom of `tests/test_atom_iets.py`).


## The 2026-11-10 TASK Kondo spectrum

`get_kondo_spectrum(mode="DMRG", submode="TASK")` is 3 to 4 times faster
on NumPy (not on JAX) and keeps its spectrum on the chain, with no change of its numbers: old
and new code agree to 3e-10 of the peak on the same exported state.

It now warns when the Krylov space has not converged the poles below
max|eV|. At $T=0$ every pole is a sharp step, and a pole that is not
converged sits at an energy that moves with `nkry` and with the rounding
of the ground-state solve. Two solves of a 24-site S=1/2 chain
(`maxm=40`, `nkry=100`) whose states have an overlap of 1 to 1e-15 gave
curves different by up to 3e-3 of the peak, at the biases a pole had
crossed, and the curve differs from the `nkry=200` one by 1.3e-2; the
poles with no residual agreed to 3e-13. Any `submode="TASK"` Kondo curve from a
long chain carries this, before and after this date. Compare such curves
old against new on one state, not across runs.

`get_kondo_spectrum(mode="DMRG", submode="TASK")` used to raise at `T>0`.
It now takes `T` as the temperature of the electrodes, with the sample in
its ground state, and raises `ValueError` when the Boltzmann factor of the
lowest pole is above 1e-3, where `mode="ED"` also occupies excited states.
The other DMRG submodes still raise at `T>0`.


## The 2026-11-11 leading-log Kondo spectrum

`get_kondo_spectrum(order="LL")` is solved as one flow on the columns of
the occupied states. Its values do not change beyond the tolerance of the
integration (1e-11 on chains of 3 to 5 spins 1/2), and 9 spins 1/2 with
241 biases take 392 s where the old code was not usable.
`leadinglog.tip_vertex` takes any mix of `Us` now, where it raised for
more than one value and its opposite.

What changes is which biases are NaN or warned. The running tip coupling
used to be the largest ratio of the flowed to the bare vertex over every
final state with a bare vertex above 1e-8 of the largest one. It is now
taken over the transitions that are open at the bias, and a bare vertex
below 0.1 of the largest one counts as 0.1 of the largest one. On a
chain of 6 or more spins 1/2 at `Jrho_s=-0.05` most biases were NaN (211
of 241 at 9 spins) and are finite now. On small systems a bias can
change either way: the S=1 model with anisotropy in a tilted field at
`Jrho_s=-0.15` had one NaN bias of 21 and has none, and the S=1/2 dimer
in a field at `Jrho_s=-0.15` had none and has 3, near its first step,
where the only open transition is the elastic one, which the old check
did not read because its bare vertex is zero. The finite values are the
same as before.


## The 2026-11 Kondo hole hunt

`docs/audit_2026_11_hole_hunt.md` has the evidence. Most of its fixes make
the Kondo routes faster or smaller and leave their numbers alone. Five move
numbers.

- `mode="ED"` at $T>0$: the second-order term now drops the initial states
  with a Boltzmann weight below 1e-12 of the largest one, as the
  third-order terms already did (`P_CUT`). On 10 spins 1/2 at 1 K and 41
  biases the curve moves by 9.8e-15 relative; at $T=0$ by roundoff. On
  `submode="TASK"` nothing changes, since only the ground state is
  occupied. `p_cut=0` gives the old sum back.
- At $T>0$, on every route that uses the thermal Kondo log: `Theta_prime`
  keeps its digits for small arguments, which moves the table nodes
  between 1e-2 and 0.05 kT. On 10 spins 1/2 at 1 K the curve moves by
  7.6e-13 relative.
- `get_kondo_spectrum(order="LL")` on a real Hamiltonian runs in real
  arithmetic, and the adaptive integrator then takes other steps. The
  curve moves by 1.2e-12 (6 spins 1/2) and 2.7e-11 (7 spins 1/2) relative,
  inside the integration tolerance. A field along y keeps the old route,
  up to roundoff.
- `get_kondo_spectrum(order="LL")` on a tip site with no spin on its
  occupied states returned NaN at every bias, with a warning that the
  Kondo scale is above Gamma0. It now returns the potential scattering
  $2\pi\cdot 4U^2$ (1.5708 at U=0.25), as `order=2` and `order=3` do.
- The two-time Kondo term of the correlator route (`order=3` with
  `submode="KPM"` or another correlator submode) builds G from bra
  trajectories evolved backward instead of ket trajectories evolved
  forward. At saturation the term moves by 3.5e-11 (v3) and 3.4e-13
  (`"python"`) relative. Below saturation the two are different TDVP
  approximations, and the term moves by up to 8.7e-4 of the ED peak on v3
  (8 sites, `maxm=4`), 7.3e-5 (`maxm=8`), and 1.8e-3 and 1.5e-4 on
  `"python"` (10 sites). The error against the exact term is the same size
  before and after.

The `submode="TASK"` warning about unconverged poles fires less often at
$T>0$: it now weighs each pole by how far it can still move against the
width of the thermal step. The returned curves do not change.


## The 2026-11-12 leading-log Kondo spectrum at T>0

`get_kondo_spectrum(order="LL")` used to raise at `T>0`, and
`leadinglog.leading_log_dIdV` raised for a spectrum at `T>0`. Both now
return the thermal leading-log spectrum, whose first order is the thermal
third order. At `T=0` the code path is the same as before, line for line,
so no `T=0` number changes. The `info` dict of `leading_log_dIdV` has two
new entries, `n_occ` and `n_chunks`.

## The 2026-11-13 leading-log flow on a GPU

With the JAX backend on a GPU, `leading_log_dIdV` now plans for at most
0.95 of the limit of JAX's allocator, which is
`XLA_PYTHON_CLIENT_MEM_FRACTION` of the card, 0.75 by default. A flow
above it is cut in chunks of biases, also with `mem_gb=None`. A larger
`mem_gb` warns and is lowered to it. When not even 8 biases fit, it raises
a `ValueError` before the flow starts. Before, such a flow ran for
minutes and then failed with RESOURCE_EXHAUSTED. The tip part now takes
its block form when the occupied columns need 3 or more chunks of at most
8 columns. The two
forms agree to 1.2e-15, so no number changes beyond roundoff. The NumPy
route and JAX's CPU device are unchanged.

## The 2026-11-13 re-read of the Kondo commits

`get_kondo_spectrum(submode="KRYLOV", su2=True)` on a chain of spinful
fermions with no `Nf` sector **changes numbers**. It kept the states of
the smallest $\lvert S^z_{\text{tot}}\rvert$, which is 0 when even and odd
electron numbers occur together, and so it dropped every multiplet of
half-integer spin. On a 3-site Hubbard chain at $T=0.3$ it was 0.338 of the
peak away from `mode="ED"`, and it now agrees to $10^{-11}$. Spin chains
and chains in an `Nf` sector are unchanged.

`get_kondo_spectrum(mode="DMRG", n_gs=2)` at $T>0$ on a truncated
degenerate manifold raised a `ValueError` below about 17 mK on a 9-site
chain, while $T=0$ and 0.1 K ran. It now runs. A call that ran before
gives the same number.

`get_kondo_spectrum(order="LL")` now takes `mem_gb`, which used to raise a
`TypeError`. Without it nothing changes.

## The 2026-11-14 speedups of the ED Kondo route

The changes of `docs/kondo_speedup_plan.md` (items 1, 3, 4, 5 and 6; item
2 was measured and not applied) move no `get_kondo_spectrum(mode="ED")`
curve above roundoff. On the three
chains of the plan the curves agree with the code before to $2.1\times
10^{-15}$ of their peak at $T=0$, 1 K and 20 K, and the tests hold every
term to $10^{-12}$ or better against the old form, on real and complex
Hamiltonians, with degenerate levels, and with blocks of one state.

One number moves above $10^{-14}$ of itself.
`conductance.third_order_potential_dIdV` at $T>0$ now reads its $-eV$
direction off the $eV$ one, since $F$ is even. The table of `FBuilder`
is even only to about $10^{-14}$ of $F$, and where the term is a near
cancellation this is a larger part of it: on 8 spins at 1000 K, where the
term is $10^{-7}$ of its scale, it moves by $2\times 10^{-11}$ of itself,
which is $2\times 10^{-18}$ of the second-order term. A callable `Fb`
without `odd_part` keeps the old form exactly.

`stepfunctions.Theta` has the right cubic term below $\lvert x\rvert =
10^{-4}$ ($-x^3/180$, was $-x^3/360$) and the right tail above
$\lvert x\rvert = 40$ ($(\lvert x\rvert - 1)e^{-\lvert x\rvert}$, was
$(\lvert x\rvert + 1)e^{-\lvert x\rvert}$). Theta moves by at most
$2.7\times 10^{-15}$, and no dI/dV above roundoff.

A spectrum whose matrices are real for $S_x$ and $S_z$ and imaginary for
$S_y$ (every ED spectrum of a real $H$, and the TASK and Krylov spectra
when theirs are) now builds its Levi-Civita coefficients in real
arithmetic, and the real eigh of a real $H$ picks another basis inside a
degenerate level than the complex one did. For the sums of orders 2 and 3
both are roundoff only, since every sum is a trace over each level.

`get_kondo_spectrum(order="LL")` reads the same spectrum, and its flow is
an adaptive integration whose steps follow the last digits of the
matrices. Where the spectrum has degenerate levels it now sees another
basis inside them, and the curve moves at the tolerance of the
integration (`rtol=1e-10`): on 5 spins at zero field by $4.3\times
10^{-12}$ of the peak at $T=0$ and by $1.8\times 10^{-11}$ at 1 K. With a
field (no degeneracy) it moves by $3\times 10^{-15}$ at most. The old
basis was not better: it was whatever the complex eigh returned.

## The 2026-11-14 memory model of the leading-log flow

`leadinglog.memory_model` counted complex numbers also where the flow
takes the real route (a real Hamiltonian, the common case), which holds
half the bytes (`docs/kondo_speedup_plan.md`, item 13). It now takes
`real=` and the CPU route passes the same test the flow uses
(`_block_is_real`). With `mem_gb` set, a call on the real route is cut in
about half as many chunks as before, and each chunk solves the couplings
again, so its dI/dV moves by the step sequence of the integration, below
$10^{-9}$ of itself (the size the chunking test allows). With
`mem_gb=None` nothing moves; the call now warns when the model puts the
one flow above what the process can still take (`usable_memory`, the
cgroup limit or MemAvailable), and names `mem_gb`.

`nrgmps.head_tail_poles` moves no number either; it warns when the MPO of
the head has dropped the channels of a Wilson bond inside the hand-over
block (`nrgmps.lost_wilson_bonds`), which on v3 happens to every hopping
below about $3\times 10^{-7}$ of the unit of H.

## The 2026-11-14 flip-symmetric hand-over of the NRG route

`nrgmps.head_tail_poles` and `ysr.get_stm_spectrum(submode="NRG",
head="dmrg")` now hand over, for a head with an odd number of electrons
(2Sz != 0) at B = 0, the left basis of the state joined with that of its
flipped partner (`symmetric="auto"`, the default, picked by the decider and
confirmed by the author;
`symmetric=False` gives the old basis). The curves of such heads move. On
3 spins with the metal under the middle spin (a marginal flow) the error
against the exact route below w_join/3 goes from 3.4% to 1.5% of the
peak, and its mean from -2.9% to -0.4%; with the metal under the end spin
the curve moves by about 0.1% of the peak. A head with 2Sz = 0, and every
call in a field, is unchanged. The route is from 2026-11-13, so only
results of the last day are affected.

## The 2026-11-14 weight cut of the SU(2) reduction of the Krylov route

`get_kondo_spectrum(mode="ED", submode="KRYLOV", su2=True)` keeps a spin
multiplet when $e^{-(E-E_0)/kT} > $ `p_cut`, the cut of the full sum on
each of its members, whatever its $2S+1$. Before, it kept a multiplet
when $(2S+1)e^{-(E-E_0)/kT}$ was above `p_cut` times the largest weight,
so it also took the multiplets of larger spin just below the cut of the
full sum. Now `su2=True` and `su2=False` take the same states, and
`su2=True` results move by about `p_cut`. On the zero-field 12-spin chain
of `docs/kondo_speedup_plan.md` at 1 K, where an $S=2$ and an $S=1$
multiplet at 18.5 kT are now dropped, the curve moves by
$2.4\times 10^{-8}$ of the peak, and it agrees with `su2=False` to
$2.5\times 10^{-12}$, the size of the Krylov error at `nkry=100`. On 7
spins at 1.5 K and the default `p_cut`, where no level lies between the
two cuts, nothing moves above roundoff; at `p_cut=1e-14` the old cut kept
34 multiplets and the new one 32, and the curve against `su2=False` went
from $3.5\times 10^{-14}$ to $2.5\times 10^{-15}$ of the peak. At $T=0$
nothing changes.

On the same day `su2=None` became the default of the route. A call
without `su2` now takes the reduction when $H$ commutes with the total
spin, and the full sum otherwise; `su2=False` gives the old default. On
a chain with that symmetry a default call moves by the difference
between the Krylov spaces of the two routes: $2.5\times 10^{-12}$ of the
peak on the zero-field 12-spin chain at 1 K (`nkry=100`), and
$2.5\times 10^{-15}$ or less on 7 spins at 1.5 K and on a 3-site Hubbard
chain with no Nf sector. With a field nothing moves.

## The 2026-11-14 speedups of the TASK Kondo route

Items 6, 8 and 9 of `docs/kondo_speedup_plan.md` move no converged
number. `order=2` builds only the column it reads, which is the same bit
for bit. $S_y$ on a real basis is applied as $i$ times a real operator,
and on one v3 state the matrices agree with the complex products to
$4\times 10^{-16}$ and dI/dV to $2\times 10^{-16}$ of the peak. The block
Krylov space reads its overlaps off the projection pass, and the converged
Ritz energies move by $4\times 10^{-15}$ of the largest entry of the
projected $H$, which is what the old code itself does when its starts
change at rounding. A pole that is not converged is a step at $T=0$ and
moves with rounding, as before: by $7\times 10^{-9}$ of the peak on the
20-site chain of the plan at `nkry=100`.

`get_kondo_spectrum(mode="DMRG", submode="TASK")` on
`itensor_version="python"` with a real $H$ **changes numbers**. The
spectrum is now built on the state rotated to a real gauge
(`taskdmrg.real_gauge_state`), with $H$ written as a real MPO, so that
it runs in real arithmetic. The rotation drops the imaginary part the
solve left, and the spectrum object keeps its norm as
`imaginary_dropped`; above $10^{-6}$ of the norm of the state the complex
gauge is kept. On the 20-site chain of the plan the part dropped is
below $3\times 10^{-8}$, the floor of the measure. The converged poles
move by $4\times 10^{-15}$ of the width of the spectrum. dI/dV moves by
$3\times 10^{-14}$ of its peak at `nkry=300` (at $T=0$ and at 0.3 K), by
$1.6\times 10^{-10}$ at `nkry=100` and 0.3 K, and by $2\times 10^{-7}$
to $1.5\times 10^{-6}$ at `nkry=100` and $T=0$, where the poles that are
not converged are steps that move with any change of the state. A complex
$H$, and a state that is not real up to a phase, keep the complex gauge
and do not move: a member of a degenerate manifold (`n_gs>1`) is in
general a complex mixture of two real states. v3 and `julia_live` export
their state as it is, and `get_poles` and `dynamical_correlator` with
`submode="TASK"` are not changed (they take the real gauge since
2026-12-23, see the entry of that day).

`get_kondo_spectrum(mode="DMRG", submode="TASK", n_gs=g)` with $g>1$
**changes behaviour between calls**. The members of the manifold are now
kept on the chain, under a digest of the solved ground state, $H$, $g$
and the solver settings, and a repeat call at the same state takes the
same members instead of solving them again. Repeated calls, for instance
a scan over `Jrho_s`, `U`, `T` or the biases, therefore give exactly the
same manifold, where before each call took new members and the curves
differed by the solver noise of the manifold: by $4\times 10^{-9}$ to
$2.6\times 10^{-8}$ of the peak on a 9-site truncated doublet at $T=0$
and 0.1 K, and more on a longer chain, where the poles that are not
converged are steps. The first call gives what it gave before, bit for
bit. A new $H$, other solver settings (`maxm`, `nsweeps`, `cutoff`,
`noise`, `excited_gram_schmidt`), a new solve of the ground state,
`restart()`, a backend switch and a copy of the chain all solve the
manifold again. The other submodes still solve it at every call.

## The 2026-11-14 block Gram-Schmidt of the Krylov route

`get_kondo_spectrum(mode="ED", submode="KRYLOV")` **changes numbers at
roundoff** where a Krylov space is truncated. Each new block is now
orthogonalized against the whole space at once, and this changes the
basis at roundoff. On the chains of `docs/kondo_speedup_plan.md` in a
field, dI/dV moves by $2.9\times 10^{-13}$ of the peak on 10 spins and
$3.0\times 10^{-13}$ on 12 spins with `eigsh` seeded; on Triton against
the pushed master, the 12-spin chain moves by $1.5\times 10^{-12}$ in the
field and $4.6\times 10^{-13}$ at zero field. The matrices of the truncated
6-spin space of `tests/test_kondo_speedups_krylov.py` move by
$3.6\times 10^{-13}$ of their largest element. For scale, two runs of
the same code on 12 spins differ by $9\times 10^{-12}$, since `eigsh`
draws its start vector at random. The residual stop of the same day,
`tol=`, is opt-in, and a call without it does not move. The same day the
route reads the exchange table of -eV off the one at +eV (plan item 2):
nothing moves at $T=0$, and at $T>0$ dI/dV moves by the odd part of the
tabulated F, $2\times 10^{-16}$ of the peak on the test chains. The full
ED route does not take it.


## The 2026-11-14 fade join of the NRG route

`nrgmps.head_tail_poles` and `ysr.get_stm_spectrum(submode="NRG",
head="dmrg")` now join the NRG tail and TASK on the head with a fade
(`join="fade"`, the default, the author's pick): each pole gets a share
that goes from the tail at w_join/Lambda to TASK at Lambda w_join as a
cosine in log|w|. `join="cut"` gives the old step at w_join. Only the
poles in that window move; below w_join/Lambda and above Lambda w_join
every pole is the same as before, and the broadened curve there moves by
0.3% of A at most at nkry = 90 (through the width of the kernel). Against the exact route, averaged over two meshes,
the largest error in the window at nkry = 90 goes from 4.5% to 1.2% on
3 spins (metal under the end spin) and from 0.5% to 0.2% on one spin at
rho J = 0.2; the joined weight stays within 0.4% of the sum rule.
`task=False` and `head="exact"` do not move. The route is from
2026-11-13, so only results of the last two days are affected.


## The 2026-11-14 per-bond cutoff of the MPO build

Every MPO built from terms on v2, v3 and `"python"` (the Hamiltonian, `vev`,
correlators, every operator a session builds) now takes a cutoff that is one
per bond: the cutoff of the build is lowered by $m^2$, $m$ the strongest
coefficient crossing the weakest bond over the largest coefficient, floored
at $(10^{-14})^2$ (`mo_terms.h`'s `bond_cutoff_args`,
`pyitensor/mpobuilder.py`'s `_bond_cutoff_factor`). An operator whose
every crossed bond holds a term of the largest size ($m=1$) is built
exactly as before, and so are, measured to the bit on v3 and `"python"`,
the uniform Heisenberg, XX, dimerized, $J_1$-$J_2$, $1/r^2$ and Hubbard
chains and the NRG heads of 12 to 14 Wilson sites. What moves is any
operator with a bond whose strongest term is far below its largest
coefficient, which lost channels before, and whose numbers were wrong:
`vev` of $sH+1$, $sH+S^z_0$ and of a weak link $J'=s$ at $s=10^{-7}$ read a
third of the exchange on v2 and v3 and nothing (or 0.09) on `"python"`,
and now read it to $10^{-6}$; the ground-state energy of $sH+1$ and
$sH+S^z_0$ at $s=10^{-7}$, $-1.25$ and $-1.00$ in units of $s$ against
$-2.4936$ and $-2.0926$, is now right to $10^{-6}$ on v2 and v3. A Wilson
chain longer than about 21 sites at $\Lambda=4$ moves: its hoppings below
about $3\times10^{-7}$ of the unit of H were out of the MPO, and the
lowest block levels of a 30-site chain were off NRG by 0.36 to 1.8 of the
shell energy past the Wilson site 21; they now agree to $8\times 10^{-4}$
down to the site 25.

## The 2026-11-14 sum of H and the charge penalty on `"python"`

A `"python"` sector solve runs on H plus the charge penalty
$\lambda\sum_k (Q_k-q_k)^2$, summed by `mps_sum` (`Chain._penalized`). That
sum was cut at $10^{-14}$ of the weight of each bond, and the constant of the
penalty sets that weight, so a bond of H far below it left the solve. On 20
Wilson sites (one spin, $\Lambda=4$) $\langle H+P\rangle - \langle
H\rangle - \langle P\rangle$ was $2.4\times10^{-4}$, and a chain of 30 Wilson
sites lost its hoppings from the Wilson site 13 on, while the MPO of H alone
kept them all. The cut is now lowered by the per-bond factor of H
(`mpobuilder._bond_cutoff_factor`) and by $(c_{\max}/s)^2$, with $c_{\max}$ the
largest coefficient of H and $s=\lambda\sum_k \max(1,q_k^2)$ the constant of
the penalty, floored at $(10^{-14})^2$ (`Chain._penalized_cutoff`). On the 20
Wilson sites the difference is now $5.6\times10^{-7}$, which is rounding, since
a cutoff of 0 gives the same.

Measured from the same seed on `"python"`: the Heisenberg chain of 20 sites
at $S^z=0$, the t-V chain of 16 sites at $N_f=8$ and the Hubbard chain of 8
sites at $N_f=8$, $S^z=0$ are unchanged to the last digit, with the same
link dimension of the solve H. The NRG heads of 12 Wilson sites move: the
ground-state energy by $2\times10^{-15}$ with one spin and by
$1.8\times10^{-11}$ with three spins, where the old sum was off by
$7\times10^{-10}$ and $9.5\times10^{-8}$ on the solved state. Their solve H
has link dimension 10 and 11 instead of 8, and in one run each the solves
took 17% and 28% longer. Longer Wilson heads move more: the 30-site head
passes `nrgmps.real_gauge` now (it failed at $1.9\times10^{-3}$) and stops
at `graded_basis`, with a block charge off an integer by
$3.3\times10^{-8}$ against the tolerance $10^{-8}$
(`tests/test_nrgmps.py::test_a_python_sector_solve_keeps_the_deep_wilson_hoppings`,
which fails on the old cut).

## The 2026-11-14 S^z blocks of the leading-log flow

`get_kondo_spectrum(order="LL")` and `leading_log_dIdV` run the flow on
the blocks of total $S^z$ by default at $T=0$ when the spectrum has 32
states or more and H conserves $S^z$ (`sz_blocks=None`, the author's
picks). In a
field along $z$ the blocks drop only what the eigenbasis leaks off them,
and dI/dV moves by $6.5\times10^{-16}$ of the peak on 8 spins and by
$4.8\times10^{-13}$ on 9 spins, where four level crossings make the flow
run in the eigenbasis of $S^z_{\rm tot}$. At $B=0$ every flow runs in that
eigenbasis, and dI/dV moves at the rtol of the flow, as for any change of
basis inside the degenerate levels: $3.3\times10^{-11}$ and
$2.2\times10^{-11}$ of the peak on 5 and 6 spins, $3.6\times10^{-12}$ on 9
spins, and up to $3.3\times10^{-11}$ on 3 Hubbard sites. D_stop and the
sample coupling of `info` are maxima over entries and are read in the
rotated basis (D_stop of a stopped flow moved by $6\times10^{-10}$
relative). Below 32 states, at $T>0$, with a transverse field and on a GPU
nothing moves. `sz_blocks=False` gives the numbers of
before bit for bit.

## The 2026-11-14 implicit imaginary-time steps of METTS

`metts_vev` and `metts_dynamical_correlator` on `itensor_version=3` and
`"python"` evolve each sample by the implicit trapezoid steps of a
logarithmic grid (arXiv:2606.02930) whenever these are fewer than the TDVP
steps of `dbeta_half_step` (`itime=None`, the author's choice, "if this is
more efficient, just make it the default"). The implicit steps take 8 steps
per panel, which matches the time-step error of the TDVP default: on a
12-site Heisenberg chain from the Néel state, against ED at $\tau=\beta/2$,
TDVP with `dbeta_half_step=0.05` is off by $2.1\times10^{-5}$,
$1.7\times10^{-6}$ and $5.9\times10^{-8}$ in the energy at $\beta/2=5$, 10
and 25, and the implicit steps by $2.0\times10^{-5}$, $1.4\times10^{-5}$ and
$4.6\times10^{-8}$. With the default 0.05 the switch is below
$T\approx0.12$ in units of the largest coupling. On a 16-site Heisenberg
chain, the same seed and 8 samples, the mean energy moved by
$9\times10^{-5}$ at $T=0.1$, $2\times10^{-5}$ at $T=0.05$ and $10^{-6}$ at
$T=0.02$, in runs 1.4, 2.6 and 4.1 times faster. Such a run first solves the
ground state, whose energy is the shift of the steps (on a clone when the
chain holds a state the caller set). At $T\geq0.15$ there, on
`"julia_live"` and with `itime="tdvp"` the numbers are those of before, bit
for bit.


## The 2026-11-14 defaults of purification and of `applyinverse`

`Thermal_Spin_Chain` on `itensor_version=3` cools the purified state by the
implicit steps of a logarithmic grid (order 8, 2 steps per panel) whenever
the Taylor stepper would need at least 4 times as many MPO applications as
the grid needs solves and $T$ is at most 0.05 times the largest coupling
(`anneal_method=None`, the author's choice, "make it the default for those
much faster cases"). This happens on long chains: on 16 sites at `maxm=64` the runs were 1.87 and 2.80 times
faster at $T=0.05$ and 0.02, and the thermal energy moved by $2\times10^{-6}$
(relative) at both. On 10 sites at $T=0.02$, the Boltzmann energy is
reproduced to $8\times10^{-7}$ by the grid and to $5\times10^{-7}$ by
Taylor. Below that ratio, above that temperature, on `"python"`, on `mode="ED"`, with
`anneal_method="taylor"` and on a chain whose `anneal_step` or
`anneal_order` was set, the numbers are those of before, bit for bit.

`applyinverse` on `itensor_version="python"` without a conserved sector
solves by two-site sweeps when its operator is not proven Hermitian
(`inverse_solver=None`), so `submode="CVM_explicit"` and the
analytic-continuation route, whose resolvents $z-H$ sit off the real axis,
and the stochastic inverse trace of a non-Hermitian operator, take them
on that backend. With
every state held (8 sites) $\langle\psi|A^{-1}|\psi\rangle$ moved from
$10^{-10}$ to $10^{-12}$ off the exact value, and `CVM_explicit` agrees with
the ED Lorentzian to the printed digits as before, 26 times faster. Under
truncation (10 sites, `maxm=12`) `CVM_explicit` is $1.9\times10^{-2}$ of
the peak off with a warning on each frequency whose residual stays above
the tolerance, where BiCGSTAB returned $3\times10^{73}$ of the peak, and
on 24 sites at `maxm=40` one resolvent is $9\times10^{-4}$ off its
converged value in 67 s, where BiCGSTAB returned $3\times10^{9}$ after
1893 s. Shift-invert Arnoldi and IRAM pass a Hermitian $H-e$ and keep BiCGSTAB:
with the sweeps, a target next to a triplet gave an eigenvalue that is
not a level of the chain. `inverse_solver="bicgstab"` gives the numbers of
before, and every other backend is unchanged.

## The 2026-11-15 Krylov order of `TDVP_GSE` on `julia_live`

`tdvp_gse_krylov_order` is the dimension of the Krylov space
$\{\psi, H\psi, \dots, H^{k-1}\psi\}$ of the global subspace expansion, so
at the default $k=3$ the expansion adds $H\psi$ and $H^2\psi$, as
`pyitensor/gse.py` and v3's `addBasis` do. On `julia_live`, `tdvp.jl`'s
`gse_expand` handed $k$ itself to ITensorMPS's
`expand(...; alg="global_krylov", krylovdim)`, which counts the added
vectors, so it added $H^3\psi$ too. It now hands $k-1$. On a quench of an
8-site Heisenberg chain from the Néel state (`maxm=12`, `dt=0.05`, 40
steps, expansion at every step) $\langle S^z_0\rangle(t)$ on `julia_live`
moved from $3.3\times10^{-10}$ to $1.7\times10^{-7}$ off ED, and from
$1.7\times10^{-7}$ to $1.9\times10^{-9}$ off `"python"`. A larger
`tdvp_gse_krylov_order` gives back the extra vector. Every other backend
is unchanged.

## The 2026-11-15 density-matrix default of pyitensor's MPO application and MPS sum

On `itensor_version="python"` every MPO application and every MPS sum now
takes the density-matrix route (`pyitensor.mpsalgebra.APPLY_METHOD` and
`SUM_METHOD`, the author's pick "default everywhere"), the algorithm of
ITensorMPS.jl. Under truncation it keeps the same Schmidt vectors as the
exact route, so the states agree to about 3e-14, up to the choice inside a
degenerate Schmidt multiplet at a cut, and the KPM correlator of a 20-site
Heisenberg chain moved by 1.7e-8 of its peak, 1.8 times faster. What
moves more is a small result by cancellation: the density matrix carries a
roundoff of eps ||K||^2 ||x||^2, so on an 8-site Heisenberg ground state
held exactly `gs_energy_fluctuation()` went from 2.05e-12 to 4.5e-13, and
a residual at cutoff 0 floors near 1e-8 of ||K|| ||x||. Setting both names
to `"exact"` gives the numbers of before. The full suite had not run on
this change when it was made; 176 tests of the most exposed files passed.
The full suite then found one place where the route broke a result: the
in-sector start state of a `"python"` sector solve (`pyitensor/sector.py`,
a truncated sum of many product states of the sector). The density-matrix
route kept eigenvectors of roundoff-level eigenvalues there, which mix
charges, and a SECTOR excited state left its sector (`<(Q-q)^2> = 4`) and
an NRG head basis mixed $S^z$ by $2.4\times10^{-6}$. That sum is exact
again, so those results are those of before the default.

## The 2026-11-15 default `dmmode` of `get_correlation_matrix` on `"python"`

Outside a conserved sector, `get_correlation_matrix()` on a `"python"`
chain of spinless fermion sites (the interleaved spinful chain included)
called with no `operators=` now takes `dmmode="full"`, the one-sweep
session matrix, instead of `"fast"` (the author's pick). `"full"` is exact
where `"fast"` truncates $C_j|\psi\rangle$: on a 10-site chain the two
differ by $1.1\times10^{-11}$, and at 32 sites by $3\times10^{-8}$, in
0.21 s against 3.53 s. `dmmode="fast"` gives the numbers of before; v3,
`julia_live`, ED and native spinful chains are unchanged.

## The 2026-11-15 defaults of `julia_live`: sweep solves and the one-sweep correlation matrix

`applyinverse` on `julia_live` without a conserved sector now solves by
two-site sweeps when its operator is not proven Hermitian
(`inverse_solver=None`), as `"python"` does; a Hermitian operator and a
sector keep BiCGSTAB. On a 14-site Heisenberg resolvent $z-H$ with
$\mathrm{Im}\,z=0.1$ the Julia BiCGSTAB diverged (relative residual
$10^{63}$ after 320 s) and the sweeps reached $9\times10^{-4}$ in 11 s; on
6 sites the two agree to every printed digit. `submode="CVM_explicit"`,
`CVMimag` and the non-Hermitian `CVM` on `julia_live` take the sweeps
since. `get_correlation_matrix` on a `julia_live` chain of spinless
fermion sites without `operators=` now takes `dmmode="full"`,
ITensorMPS's `correlation_matrix`, instead of `"fast"`: 0.09 s against
14 s at 32 sites, the two differing by $5\times10^{-9}$, the truncation of
`"fast"`. `inverse_solver="bicgstab"` and `dmmode="fast"` give the
numbers of before.

## The 2026-11-15 METTS steps and native spinful four-point tensor of `julia_live`

`metts_vev` and `metts_dynamical_correlator` on `julia_live` now follow
the `itime=None` rule of v3 and `"python"`: the implicit steps of the
logarithmic grid whenever the grid needs fewer solves than TDVP needs
steps (below $T\approx0.12$ in units of the largest coupling), TDVP
otherwise, in a conserved sector and for a non-Hermitian $H$. On a
10-site Heisenberg chain at $T=0.05$ the same Markov chain took 10 s
against 521 s by TDVP, the energy $-4.257268$ against $-4.257258$, inside
the statistical error. `itime_options=` without `itime=` no longer raises
there. `get_four_correlation_tensor` on native spinful sites of
`julia_live` now takes `ctmode="full"` (`gs_extra.jl`'s
`four_correlation_tensor_spinful`) instead of `"explicit"`: 0.35 s against
0.49 s at 3 sites, the two equal to $10^{-10}$. `itime="tdvp"` and
`ctmode="explicit"` give the numbers of before.

## The 2026-11-15 correlation matrix of `itensor_version=3`

`get_correlation_matrix` on a v3 chain of spinless fermion sites without
`operators=` now takes `dmmode="full"` outside a sector too, and
`"full"` is now one environment walk per row in C++
(`Chain::correlation_matrix_sweep`, the algorithm of ITensorMPS.jl's
`correlation_matrix`) instead of one AutoMPO per pair. The walk equals the
per-pair loop to $5\times10^{-15}$ on 64 sites; the default moves from
`"fast"` by its truncation, $4\times10^{-9}$ to $6\times10^{-8}$ on 16 to
64 sites. On 64 sites it takes 0.37 s against 19 s for `"fast"` and 30 s
for the per-pair loop. `dmmode="fast"` gives the numbers of before.

## The 2026-11-15 exact sum of one-site chains on `"python"`

`pyitensor.mpsalgebra.sum_many` and `sum` on the exact route returned the
last operand alone for a chain of one site, since the block placement has
no bond to place the operands along; they now return the sum of the site
tensors, as the density-matrix route already did. `mpo_is_hermitian`
builds on it, so on one site it no longer reports a Hermitian MPO as
non-Hermitian. Chains of two sites or more are unchanged.

## The 2026-11-15 four-point tensor of `itensor_version=3` in a sector

`get_four_correlation_tensor` on a v3 chain with a conserved sector
aborted the whole process (ITensor's "Mismatched QN Index arrows") on its
default route for spinless fermion sites, `ctmode="sweep"`, and on
`ctmode="fold"` for native spinful sites: the closing delta at the right
end took its link from the tensor already folded, with the ket's own
arrow. It now takes it from the next tensor, and in an `Nf=3` sector the
two routes equal `ctmode="explicit"` to $10^{-15}$; without a sector
nothing changes, since a dense index has no arrow. `ctmode="full"`,
one raw AutoMPO per tuple, aborted inside ITensor on spinless sites in any
sector and on native spinful sites when $S^z$ is conserved; it now raises
`ValueError` there and names the route that works.

## The 2026-11-15 non-Hermitian DMRG sweep

`nhdmrg()`, `nhdmrg_generalized()` and `gs_energy()` on a non-Hermitian
Hamiltonian, on v2, v3 and `"python"`, now sweep the transposed left
state and solve each bond with a Krylov-Schur restart
(`docs/audit_2026_11_15_hole_hunt.md`, finding 3). When several
eigenvalues share the smallest real part, the old sweep could stop at a
pair that is not an eigenpair. On the 10-site PT-symmetric XX chain with
an imaginary staggered field $0.3i$ it returned $\mathrm{Re}\,E$ up to
0.03 below the spectrum, with a relative residual of about 0.3, on every
attempt. It now returns an eigenvalue to $6\times10^{-11}$, with a
residual of $3.4\times10^{-6}$ at the cutoff $10^{-10}$. Where the old
sweep converged, the eigenvalue does not move. The left state now comes
back scaled to $\langle\psi_l|\psi_r\rangle=1$ exactly. As before, every
attempt starts from a fresh random state, so which member of a set with
one real part comes back can change from run to run. `restarts` now
counts thick restarts, so the default `restarts=2` is three Krylov
builds. `julia_live` is unchanged.

## The 2026-11-15 non-Hermitian ground state by imaginary time

`gs_energy()` and `get_gs()` on a non-Hermitian Hamiltonian with
`mode="DMRG"` on `itensor_version=3` and `"python"` now solve by
imaginary time (`nh_gs_method="imaginary_time"`, `nhlevels.py`). When
that pair fails the residual check NH-DMRG runs too and the pair of
smaller residual is kept; a backend without the route (v2, `julia_live`,
a conserved sector) uses NH-DMRG as before. Where NH-DMRG
converged the eigenvalue is the same, within the residual check
($10^{-14}$ to $10^{-7}$ against ED on the `tests/test_nh_dmrg.py`
models and the 10-site PT-symmetric XX chain). The stored right and left
states are now Ritz vectors: on a degenerate eigenvalue they can be a
different vector of the same eigenspace, and where several levels share
the smallest real part, the member that comes back can differ from
NH-DMRG's. At first the smallest real part of the accepted Ritz values
was taken. From `ef9a885` the best converged accepted pair within
$10^{-4}(c+|E-e_{\rm id}|)$ of it was taken, and that could be another
level; see the non-Hermitian entry of "The 2026-11-21 hole hunt" below.
`nh_gs_method="nhdmrg"` gives the NH-DMRG route of before.


## The 2026-11-18 tip vertex on a chain with several baths

`ysr.tunneling_operators` and `ysr.get_stm_spectrum` with `imp=` and no
`site=` on a chain with several baths (`fc.bath_sites`, which
`ysrtk/surrogate.surrogate_kondo_chain` stores) took the electron at the
first site of the first spin's bath, whatever spin was under the tip. They
now take the first site of the bath of the tip spin. The values of
`surrogate.get_stm_spectrum` do not change, since it always passed
`site=`; only a direct call with `imp=` of another spin moves. Chains with
one bath, `kondo_chain`, `island_chain` and `spin_chain_on_metal` with an
int `site`, do not move.
A list `imp=` (several sites at once) on such a chain with no `site=`
now raises, since no single bath is under the tip; it took the first
spin's bath before. `nrgmps.twin_chain` passes `fc.Upen` to the twins of
a Kondo chain too, as it does for an Anderson chain; before, a chain
built with its own `Upen` got twins with the default one, which leaves
the states of one electron per spin site, and so the spectrum, as they
were.

## The 2026-11-20 degenerate ground level of the ED STM spectrum

`ysr.get_stm_spectrum` on ED (and so `surrogate.get_stm_spectrum` on ED)
averages over a degenerate lowest level with equal weights
(`ground_level=None`, the default), the T = 0 limit. Before, ED handed
the correlator one member of the level, picked by the eigensolver from a
random start, so the curve depended on the run when the members give
different spectra: on 3 spins between two equal superconducting leads at
JK = 2 the tip on the left and on the right spin differed by 0.13 of the
peak, and they now agree to below 1e-8 of it (the bound of the test). A level degenerate only by spin
rotation (a Kramers doublet, a multiplet at zero field) gives the same
spin-summed curve for every member, so there the curve moves by the
tolerance of the correction vector only (below 1e-8 of the peak on the
chains of `tests/test_ysr_chains_on_metal.py`) and the call costs one
spectrum per member. `ground_level=False` is the old behaviour, and a
state set with `set_gs` is measured as it is. The ED correction vector
(`edtk/dynamics.py`) solves each frequency once instead of twice
(`solve_cv_pair`), with the same numbers to the last bit
(`tests/test_ed_cvm_pair.py`). The ED objects start with `e0 = None`,
which `lowest_energy()` assumed: a `set_gs` on an ED chain of fermions or
spins that had not solved its ground state raised `AttributeError` in the
KPM, CVM and ROOTN routes.

## The 2026-11-21 homodyne part and kept states of the ESR-STM spectrum

`get_esr_spectrum` (commit bedb9bf, not pushed) changed in two ways that
move its numbers. The homodyne part (`vrf_over_vdc` not zero) now keeps
each line only within 30 widths of its resonance, with a smooth cut from
15 widths on, the width being that of the line with its power
broadening and at least $1/(\pi T_2)$, on the rate equation and on
`method="floquet"` alike. Before, every kept line added its
dispersive tail, which falls only as one over the detuning, so the
homodyne part depended on which states were kept: it moved by 1e-2 (6
spins) to 4e-2 (12 spins) of the DC line when the window was zoomed onto
a line, and by 4e-3 of the peak as the kept states grew. It now moves by
1e-11 to 4e-5 of the DC peak under the same zoom; the far background is
left out. The DC part is not affected, and the default output
(`vrf_over_vdc=0`) has no homodyne part. The kept states also end one
$kT\ln(1/p_{\rm cut})$ above the window instead of two, so that
`p_cut` is the accuracy of the DC part: on 10 spins (J = 240 GHz,
T = 1.2 K) the DC part changes by 1.8e-8 of the peak at the default
`p_cut=1e-8`, with 56 states instead of 372, and by 1.3e-4 at
`p_cut=1e-4`. On DMRG fewer `nstates` are needed for the same call.

## The 2026-11-21 residual check of BiCGSTAB

`applyinverse` on DMRG, when it takes BiCGSTAB (always on
`itensor_version=2` and 3, and for a Hermitian operator or a conserved
sector on `"python"` and `"julia_live"`), now measures the true relative
residual $\lVert Ax-b\rVert/\lVert b\rVert$ of its answer. Above 10 times
the requested `delta` it warns; above 1, where the answer is worse than
zero, it raises `RuntimeError`. Before, it returned whatever its recurrence
held: on 10 sites at `maxm=12`, $(z-H)^{-1}S^z|\mathrm{GS}\rangle$ came back
with a norm $3\times10^{64}$ times that of the right-hand side on v3, and
earlier records found $3\times10^{73}$ of the peak in
`submode="CVM_explicit"` on `"python"` and $3\times10^{9}$ for one
resolvent on 24 sites. Calls that reach it: `CVM_explicit`, `CVMimag` and
the analytic continuation of the correlators, the shift-invert Arnoldi
and IRAM solvers, and the non-Hermitian dynamics. The numbers of a solve
that converges do not change; a call that returned such a vector now
raises.

## The 2026-11-21 exact recurrence of BiCGSTAB on `itensor_version=3`

On v3 without a conserved sector, the BiCGSTAB recurrence now forms every
MPO application and every sum exactly and truncates once, with the chain's
`maxm` and `cutoff`, as the `"python"` recurrence does. Before, it took
ITensor's density-matrix `applyMPO` and its pairwise `sum()`, whose floor
is of order $10^{-8}\lVert A\rVert\lVert x\rVert$. It serves `applyinverse`
(the calls of the entry above) and v3's `submode="CVM"`. In a conserved
sector the old recurrence is kept.

The numbers change where that floor was above the tolerance, that is, next
to a level with every state held, the regime of shift-invert. On 8 sites
at a shift of $10^{-8}$ ($\lVert x\rVert/\lVert b\rVert=9\times10^{7}$)
and `delta` = $10^{-5}$, the old recurrence stopped at a relative residual
of 0.62 with a norm 10% off, after 2.5 s, and the new one converges to
$6.9\times10^{-6}$ in 0.3 s. At a shift of $10^{-4}$ and `delta` =
$10^{-9}$ the residual goes from $4.8\times10^{-9}$ to
$8.4\times10^{-10}$. At shifts of $10^{-6}$ and $10^{-4}$ with `delta` of
$10^{-4}$ and $10^{-6}$ the residuals are the same as before.

Where `maxm` limits the solve nothing gets better, and the solve is 2 to 4
times slower. On 10 sites at `maxm=12`, $H-e$ below the spectrum stops at
the same floor ($1.3\times10^{-2}$, 0.35 s against 0.16 s), and $z-H$ with
$z=E_0+1+0.1i$ diverges with both recurrences, as it does on 20 sites at
`maxm=40` (2258 s against 539 s); the residual check raises on both. An
8-site Hubbard chain at `maxm=100` diverged on the old recurrence after
3981 s and was not run on the new one. Since both recurrences diverge in
the same cases, the divergence under truncation does not come from the
route of the apply.

## The 2026-11-21 default `p_cut` of the ESR-STM spectrum

The default `p_cut` of `get_esr_spectrum` is $10^{-6}$ (it was $10^{-8}$),
by the author's pick. It is the relative Boltzmann weight below which a
state is empty, and since the kept states end $kT\ln(1/p_{\rm cut})$ above
the window it is also roughly the accuracy of the DC part. Against a
converged curve ($p_{\rm cut}=10^{-10}$), with the default the DC part is
$1.1\times10^{-5}$ to $1.2\times10^{-5}$ of its peak off on 10 and 12
Heisenberg spins at J = 240 GHz and 1.2 K, with 29 and 45 states instead
of 56 and 100, and $9\times10^{-6}$ on 12 spins at J = 30 GHz and 50 mK,
with 56 states instead of 73; with $10^{-8}$ it was about $10^{-7}$. A
call that wants the old numbers passes `p_cut=1e-8`.

## The 2026-11-21 relaxation partners of the DMRG Krylov ESR route

`get_esr_spectrum(mode="DMRG", submode="KRYLOV")` drops a relaxation
partner that copies the vectors already in its basis: a converged Ritz
state with more than 0.9 of its weight in the span of the states below
the window, the final states of the window lines and the partners kept
before it, within `ritz_tol` of its energy. The tangent spaces of the
populated states reach the same eigenstates, so most partners were copies
(52 of 60 on 14 spins at J = 30 GHz and 50 mK with a tip field), many of
them poorly converged. The copies left the common eigenproblem
ill-conditioned: V and D of the ground state moved by 3e-6, while the
energies stayed within 1e-8 GHz of ED. On that chain the curve goes from
1.1e-6 of the peak off ED in 306 s to 1.6e-7 in 216 s, on one core. On 10
spins it goes from 1.1e-6 to 4.8e-7 without a tip field in H, and from
1.2e-7 to 6.6e-8 with it, and the 12-spin example from 7.8e-6 to 4.4e-6.
Without any partner the 14-spin curve was 3.3e-7 off, and 2.4e-7 of that
comes from the two states that only the partners supply.

## The 2026-11-21 hole hunt

`docs/audit_2026_11_21_hole_hunt.md` has the evidence. Its 22 findings
were fixed on 2026-11-21. Most of the fixes move numbers, and in each case
the old number was wrong. Others raise where a wrong number came back, and
a few answer where the call raised. The entries follow the order of the
findings.

- `get_esr_spectrum(mode="ED", submode="KRYLOV")` (findings 1, 2 and the
  KRYLOV half of 3). The basis now holds every eigenstate below the
  window, and the states that $S^a_k|n\rangle$ and $V|n\rangle$ reach from
  them and from the final states of the window lines. The old values,
  measured in the record:
  - The dimer of finding 1 (J = 30 GHz, B = 5 GHz, tip field 3 GHz along
    z, T = 0.03 K, `tip=[0,0,1]`): a DC peak of 5.793588e-05 at
    30.149627 GHz, against -1.159115e-05 for the eigenstate route. At zero
    tip field it was exactly 0, against -4.744056e-05.
  - The 4-spin chain of finding 1: 5.53 of the peak off in its windows W1
    and W2.
  - 4 spins with a tilted tip at B = 8, 8.5 and 9 GHz: 1.6e-2, 2.1e-2 and
    2.7e-2 of the peak off.
  - The saturated spin 1 at `rabi=5e-3` and 50 mK, with a window that
    keeps |+1>: 0.2375 against 0.3704. The reviewer read this one off the
    code; it was not run on the Krylov route.

  The tests of the fix measure the route equal to `submode=None` to 1e-8
  of the peak on the dimer at both tip fields, on the tilted chain at
  B = 8.5 GHz, and on the saturated spin 1 at T = 0 and 50 mK, with the
  two rungs equal or 10 MHz apart. The 4-spin chain of finding 1 on ED and
  the tilted chain at 8 and 9 GHz were not measured after the fix. The
  chain of `tests/test_esr_stm.py`, which has a transverse tip field,
  stays within the 1e-8 of the eigenstate route that its test asked before.
- `get_esr_spectrum(mode="DMRG", submode="KRYLOV")`: a call that answers
  returns the same numbers. When H conserves a charge that $S^+_k$ changes
  (Sz on a spin chain), the call now raises, naming `submode=None`, where
  the basis misses a relaxation partner below `emax`. Before, these calls
  came back wrong without a warning: the dimer about 1.2e-4 of the peak
  off (the record measured this cut on ED; the 2-site DMRG run was not
  made), and the 4-spin chain of finding 1 1.28e-4 off in W1 and 5.53 in
  W2.
- `get_esr_spectrum(mode="ED")` at low T under a drive (finding 3): the
  state a second photon reaches is now kept. The chain is a spin 1 with
  H = h F0 Sz, F0 = 20 GHz, the tip at 0.7 rad from the field,
  T1 = 100 ns, T2 = 50 ns, `f_ref=20` and the window 19.9 to 20.1 GHz,
  read at 20.000 GHz, at T = 0 and 50 mK. Old and new values:
  - `rabi=1e-4`: 2.504623e-04 to 2.505795e-04.
  - `rabi=5e-3`: 2.374778e-01 to 3.703562e-01.
  - `rabi=0.05`: 3.801012e-01 to 7.574350e-01.
  - `rabi=1e-3` (the default, 50 mK): up by 4.3e-2 of its value.
  - `rabi=2e-3`: up by 1.4e-1.
  - With h d Sz^2, d = 5 MHz, and `rabi=5e-3`: 2.375093e-01 to
    2.845573e-01 at 19.995 GHz, 1.485821e-01 to 2.112560e-01 at 20.000
    and 6.997870e-02 to 1.176617e-01 at 20.005.

  The new values are the record's reference, a window that keeps all
  three levels. At `rabi=1e-3` and 0.05, at T = 0 and 50 mK, the tests
  measure the new result equal to that window to 1e-12 of the peak and to
  a three-level rate equation to 1e-8, and `method="floquet"` equal to its
  own three-level window to 1e-10. The other rows were not measured after
  the fix. At 0.2 K nothing moves. `method="floquet"` moves the same way,
  since it reads the same kept states, and `return_poles` lists the new
  pairs. Any ED call below about 70 mK at 20 GHz whose lines populate an
  upper state above `p_cut` can move like this.
- `get_esr_spectrum(mode="ED")`, the band above the window (finding 4): the
  band now counts power-broadened widths. On one spin 1/2 at 20 GHz with
  T1 = 100, T2 = 50, `rabi=0.05` (xi = 14.3), T = 0 and the window 19.70
  to 19.80 GHz, the DC part at 19.80 GHz went from 0 to 1.885591e-02
  (4.96e-2 of the peak), and with `vrf_over_vdc=0.3` from 0 to
  1.145991e-02. The tests measure that window equal to the Bloch line to
  1e-10 of its peak, with and without the homodyne part. With the line put
  2 MHz above the old band, the record's Bloch reference gives 0 to
  3.401346e-03 at 1 mK (8.9e-3 of the peak), to 2.975927e-04 at 5 mK
  (7.8e-4), to 2.241122e-05 at 20 mK (5.9e-5), and to 1.344845e-03
  (3.5e-3) at T2 = 2 ns, `rabi=0.25` and 50 mK; these were not measured
  after the fix. At weak drive the band grows by a factor
  sqrt(1 + xi_est^2), 1 + 4e-5 at `rabi=1e-4` and T2 = 2 ns, and a number
  moves only when a state lies in that sliver.
- `get_esr_spectrum` on every route with `site_weights[site]` not 1
  (finding 5): T1 and T2 are now those of the tip spin.
  - One spin 1/2 at 20 GHz, T = 1.2 K, T1 = 100, T2 = 50, `rabi=5e-3`,
    `site_weights=[0.5]`: width 5.5704 to 6.3662 MHz, peak 1.197078e-01
    to 9.761624e-02.
  - The same spin with `[2.0]`: width 7.9577 to 6.3662 MHz, peak
    6.542108e-02 to 9.761624e-02.
  - The dimer of the guide (J = 15, B = 25, tip field 4 GHz, T = 1.2 K,
    `rabi=1e-3`, `f_ref=25`) with `[0.5, 0.5]`: widths [6.1149 6.5362
    6.8941 6.9847 7.406] MHz to the default's [7.4552 8.2977 9.0136
    9.1948 10.0373], peak 4.202449e-03 to 1.909163e-03.

  On the free spin with both weights the tests measure the weak-drive
  width 1/(pi T2) to 1e-12, and the line at `rabi=5e-3` equal to the Bloch
  line of the T1 and T2 passed to 1e-10 of its peak; the dimer with
  `[0.5, 0.5]` equals the default to 1e-12. An old result comes back with
  T1/w and T2', 1/T2' = 1/T2 - 1/(2 T1) + w/(2 T1), where
  w = `site_weights[site]`. Calls with w = 1 or w = 0 do not move. The
  DMRG eigenstate route and both `submode="KRYLOV"` routes move through
  this finding only. The DMRG eigenstate route has a new RuntimeWarning,
  "... can take part under this drive ...", when the drive needs more
  states than it keeps.
- `metts_vev` on `julia_live` and `metts_dynamical_correlator` on every
  backend now raise `ValueError` for a collapse basis frozen in one charge
  sector (finding 6). Before, `("Sz",)` on a 4-site Heisenberg chain at
  T=0.5 gave <Sztot^2> = 1, 4 and 0 by seed on `julia_live`, for an exact
  0.370. C(0) = <(3+Sztot)^2> came out 16, 4, 4 on `"python"`, 16, 1 on
  `julia_live` and 25, 1, 9 on v3, for an exact 9.370.
- A non-Hermitian basis name (S+, S-) now raises on every backend and in
  both METTS calls. Before, `julia_live` froze at <Sztot^2> = 4 with
  `("S-",)`. The `"python"` dynamical correlator froze with `("S+",)` and
  gave 9.54 for 9.37 with `("S-",)`.
- Where the guard ran before, `metts_vev` on `"python"` and v3, it now
  also raises in four more cases (finding 7):
  - A single non-diagonal name whose sum H conserves: `("Sx",)` on the
    isotropic Heisenberg chain gave <Sxtot^2> = 1 on `"python"` and 4, 4,
    0 on v3, for 0.370.
  - A spin-1/2 parity: `("Sx",)` on the Ising chain with its field along
    x gave <Px> = -1 on `"python"` and +1 on v3, for 0.038.
  - The fermion parity: `("N",)` on a 4-site Kitaev chain gave
    <(-1)^N> = -1 on `"python"` and +1 on v3, for 0.043.
  - The aliases n, projOcc, projEmp and FermiPhase of N on a
    number-conserving chain: <Ntot> = 3, 1, 1 on `"python"` and 4, 0, 2 on
    v3, for 1.854.
- METTS on a chain of fermion sites (spinless, `Spinful_Fermionic_Chain`
  or `Spinful_Fermionic_Chain_Native`) with a parity-even H now always
  raises, by the author's pick: through the charge Nf when H conserves N,
  and through the fermion parity when it does not. Such a model is sampled
  as a spin chain through the Jordan-Wigner transformation. Unchanged: the
  default basis `("Sz","Sx")` on spin chains draws no witness, so its
  seeded results are the same.
- `get_correlation_matrix(operators=X)` in a conserved sector with the
  default `dmmode`, on `"python"`, v3 and `julia_live` (findings 8 and 9),
  and every reader that passes `operators=` on: `get_correlation_eigenvalues`,
  `get_correlation_entropy`, `get_correlated_orbitals`,
  `get_correlated_density` and `get_correlation_entropy_density`. Before,
  the answer was the matrix of the chain's own C, whatever X was. Now it is
  $\langle X_a^\dagger X_b\rangle$ of the operators passed, by
  `dmmode="explicit"`.
  - The 4-site hopping chain at Nf=2 of the record, with a Hadamard
    rotation of modes 0 and 1: entry [0,0] was 0.401066 and is 0.907759.
    The largest entry change is 0.507.
  - The 6-site interacting chain at Nf=3: the reversed list changes by
    0.123 and the momentum basis by 0.541.
  - `operators=fc.C[:2]` returns a (2, 2) matrix, not the (n, n) one.
  - The correlation entropy of `operators=fc.C[:3]` on the 6-site free
    chain at Nf=3 was 0.000000 and is 0.720480 (ED 0.720480).
  - A call whose operators are exactly the chain's own C, in order, is
    unchanged.
- An explicit `dmmode="full"` with `operators=` that are not the chain's
  own C, in a sector or outside one, now raises `ValueError` naming
  `dmmode="explicit"`, before the ground state is solved. Before, it
  returned the matrix of the chain's own C (0.507 off on the 4-site chain
  above).
- Two raises became answers, both by `"explicit"` on `"python"` and v3.
  `get_correlation_matrix()` and `get_correlation_entropy()` with no
  keywords on `Spinful_Fermionic_Chain_Native` in an Nf sector: on the
  record's 4-site Hubbard chain at Nf=4 they agreed with ED to 3e-12 on
  `"python"` and 3e-11 on v3. A `Spin_Chain` in an Sz sector with
  `operators=[Sz_i]`: 1.5e-13 and 7.5e-14 from ED on the 6-site XXZ chain
  at Sz=0.
- No sector: a call whose `operators=` are exactly the chain's own C, in
  order, now takes the one-sweep `"full"` instead of `"fast"`, on
  `"python"`, v3 and `julia_live`. The matrix is the same up to the
  truncation of the operator applications that `"fast"` makes. Every other
  call without a sector takes the same route as before.
- `Thermal_Spin_Chain.get_gs()` (finding 10) now purifies again whenever
  T, `anneal_step`, `anneal_order`, `anneal_method`, `anneal_options` (an
  edit of the dict in place included), `mode`, the backend of `MBChain` or
  a solver setting of `MBChain` (`maxm`, `nsweeps`, `cutoff`, `noise`,
  `mpomaxm`, the bond ramp, the sector, `dmrg_method`) changed after the
  previous solve. Before, it returned the first state at every later call,
  so a temperature sweep on one object gave the first temperature's state
  at every T: on the 3-site Heisenberg chain, -0.206813 at T=0.2 after a
  solve at T=2.0, against the exact -0.991668, on `mode="ED"` and on
  `"python"`. It now gives -0.991668, the value of a fresh object, which
  the tests measure to 1e-6 on both. An invalid T, `anneal_method` or
  `anneal_options` set after a solve now raises `ValueError`, as on a fresh
  object; before, it returned the old state. A caller who builds one
  object per temperature, or who changes nothing between two calls, gets
  the same numbers as before.
- On a non-Hermitian Hamiltonian, `gs_energy()`, `get_gs()` and `vev()`
  now return the eigenvalue of smallest real part, and Im only breaks a
  tie (findings 11 to 13). This holds on the imaginary-time route of v3
  and `"python"` (`nh_gs_method="imaginary_time"`, the default) and on
  `mode="ED"`. Before, the imaginary-time route took the best converged
  Ritz pair within $10^{-4}(c+|E-e_{\rm id}|)$ of the smallest real part,
  and ED sorted by $\mathrm{Re}\,E+10^{-3}\,\mathrm{Im}\,E$. Both could
  return a level of higher real part when it lay close to the lowest one.
  - The 6-site PT-symmetric XX chain with $0.3i(-1)^iS^z_i$ and a field
    $5\times10^{-5}S^z_{\rm tot}$. Its lowest level is $-1.39617641$, with
    $\langle S^z_{\rm tot}\rangle=-1$. The imaginary-time route returned
    $-1.39612641\pm0.20120744i$ or $-1.39607641$ in 3 of 4 seeded runs on
    `"python"` and in 3 of 3 runs on v3, and ED returned
    $-1.39612641-0.20120744i$. The tests now measure the lowest level on
    `"python"` and v3, three seeds each.
  - A 4-spin decoupled impurity, $-\sum_{i\geq1}S^z_i+(10^{-4}-0.5i)S^z_0$:
    ED returned $-1.49995-0.25i$ with $\langle S^z_0\rangle=+0.5$, and the
    lowest level is $-1.50005+0.25i$ with $-0.5$.

  Only a narrow band of cases moves. On ED, the level returned before had
  a real part above the minimum by less than $10^{-3}$ times its lower Im;
  on the imaginary-time route, by less than $10^{-4}(c+|E-e_{\rm id}|)$.
  Every other result is the same. The non-Hermitian DMRG excited states
  are sorted the same way. `algebra.biorthogonal_ground_state` and the ED
  NH-KPM correlator (`get_dynamical_correlator(mode="ED")`, default
  submode) raised when a complex-conjugate pair shares the smallest real
  part, and they now answer. On a degenerate ground level the left state
  is now the one of largest overlap with the right state, so the
  correlator there can differ from before.
- `get_kondo_spectrum(mode="ED", submode="KRYLOV", tol=...)` (finding 14).
  The residual stop now waits for every Ritz state whose energy minus its
  residual reaches the window of open final states. A call where the old
  stop fired before a final state of the window had a Ritz value there now
  gives a different curve, the one of the default call. The 12-spin
  ferromagnetic chain (J = -1 meV, B = 0.1 meV along z, tip on site 0,
  T = 0, `nkry=100`, `tol=1e-8`, max|eV| = 0.105 meV) was 0.143 (order 2)
  and 0.144 (order 3) of the peak below the default call, and the tests
  now measure it equal to the default call to 1e-10 of the peak at both
  orders. At order 2 the missing part was the k=0 magnon step,
  2pi/24 = 0.262. The record measured 0.143 for every max|eV| from B to
  B + 0.0112 meV, at 2 mK as at T = 0. On the 8-spin AF test chain the old
  stop lost 0.64 of the peak, but only in a band of 2e-6 of max|eV| at
  0.31282 meV. A call without `tol=` does not change.
- `get_kondo_spectrum(mode="ED", submode="KRYLOV")` when H conserves
  S^z_tot (finding 15). The initial state and its starts are put exactly
  on their S^z_tot sectors, so the Krylov space stops at the reachable
  sectors: 13 states instead of 301 on the polarized 12-spin chain. dI/dV
  moves at roundoff (1.0e-15 of the peak in the record's comparison). On a
  space truncated by `nkry` the change of basis can move numbers by more
  than that, as any change at roundoff does there (6.7e-12 on 12 spins for
  a reordering of the starts, rule (1) of the Krylov route in
  `.claude/rules/kondo.md`).
- `mpsalgebra.check_bicgstab`, the residual check of every BiCGSTAB solve
  of `applyinverse` on DMRG (findings 16 and 17), now forms $Ax$ and
  $Ax-b$ with nothing truncated and reads the norm off the orthogonality
  centre. This holds on `"python"`, on `itensor_version=3` without a
  conserved sector, and on `"julia_live"`. Before, it took the
  density-matrix apply and sum of the sessions, whose floor is set by
  $\lVert A\rVert\lVert x\rVert$. On 8 sites next to a level, with
  $\lVert x\rVert/\lVert b\rVert=9\times10^{7}$, it read 1.0 on `"python"`
  and 0.54 on v3 for a true residual of $1.4\times10^{-7}$ and
  $2.4\times10^{-7}$. A converged v3 solve at `delta=1e-4` and a shift of
  $10^{-6}$ warned at $2.6\times10^{-3}$, for a residual of
  $1.2\times10^{-4}$. No solve changes. The value of the check changes,
  and with it which calls warn: a converged solve close to a level no
  longer warns. v2, and v3 in a sector, keep the old route. The change on
  `julia_live` was not measured.
- Every MPO built from terms on v2, v3 and `"python"` now also lowers the
  cutoff of the build by the square of its weakest multi-site coefficient
  below $10^{-5}$ of the largest one, whatever else crosses its bonds
  (findings 18 and 19). The span of a term is now read after the
  Jordan-Wigner strings that cancel in pairs (`mo_terms.h`'s
  `bond_cutoff_factor`, `pyitensor/mpobuilder.py`'s `_bond_cutoff_factor`).
  An operator with no such term and no such string is built exactly as
  before. The eight reference chains of
  `tests/test_audit_2026_11_21_mpo_cutoff.py` (Heisenberg, XX, dimerized,
  $J_1$-$J_2$, $1/r^2$, Hubbard, native Hubbard and an NRG head of 12
  Wilson sites) build the same MPO to the bit: on `"python"` by the test,
  which finds their factor unchanged, on v3 by their site arrays compared
  before and after the rebuild, and on v2 by reading only.

  Before, as measured in the record (6 S=1/2 sites at $s=10^{-7}$ unless
  said otherwise):
  - A weak link in a ring, the same link next to a strong $S^z_0S^z_5$,
    and an Ising chain plus $s(XX+YY)$ read 0 of the weak part on v2, v3
    and `"python"`.
  - The ground-state energy of the ring with one weak link was $0.1405\,s$
    above ED.
  - A geometric chain jumped by a strong $S_0\cdot S_{11}$ lost its bonds
    of $10^{-7}$ and $10^{-8}$.
  - The YSR chain on a metal lost its Wilson hoppings of $10^{-8}$ and
    below in the `"comb"` layout and in the `"sides"` layout with a left
    contact. On v3 it kept 0.25 of the $10^{-8}$ hopping. A Wilson chain
    reaches that depth from about 27 sites at $\Lambda=4$.

  After the fix, the linearity probes of these cases read 1 within
  $10^{-2}$ in the new tests on `"python"`, v2 and v3; the ground-state
  energy of the ring was not measured again. Three classes of MPO change
  without a change of the physics:
  - Every `"sides"` layout, the default for several contacts, now builds
    at a lower cutoff, also for short Wilson chains. The size of that
    change was not measured.
  - So does any native spinful operator whose fermionic terms near the
    left end are stronger than its weakest bond. This was not measured
    either; the uniform native Hubbard chain above does not move.
  - Long power-law tails enter the window, and their MPO is expected to
    grow (not measured). By reading, on v3, where the realified $S^+S^-$
    carries $J/2$, a $1/r^2$ chain enters from 225 sites and a $1/r^3$
    chain from 38. On v2 and `"python"` they enter from 318 and 48 sites.

  By reading, Wilson heads in the linear order do not move at any length,
  since their weakest multi-site term is their deepest bond.
- `nhlevels.py` now combines its Ritz vectors with
  `sum_mps_weighted(method="exact")`, the direct sum truncated once, on
  `"python"` and v3 (findings 20 and 21). Before, it took the
  density-matrix sum on `"python"` and ITensor's tree of truncated pairwise
  sums on v3. So the vectors of `get_nh_levels(vectors=True)` and the
  state of the default non-Hermitian `gs_energy()` on DMRG move. Before
  the fix, on the 10-site PT-symmetric XX chain, one v3 level with
  sum|c| = 117 was 1.35e-5 off its own Ritz combination, and the
  `"python"` vectors agreed between the two sums to 1e-6. The values after
  the fix were not measured. The default of `sum_mps_weighted` is
  unchanged on both backends, so the ESR-STM Krylov route does not move.
- `nrgmps.max_sites` no longer reads the band D (finding 22). The default
  tail of `ysr.get_stm_spectrum(submode="NRG")` (`head="dmrg"` and
  `head="exact"`) is now min(N_MAX, 2 ln(1/OMEGA_MIN)/ln Lambda) sites at
  every D, 99 at Lambda = 4. At D = 1 nothing changes, to the bit, for
  every Lambda. At any other D the default tail length changes: at
  Lambda = 4 it was 109 sites at D = 1e3, 116 at D = 1e5 and 120 at
  D = 1e8 (the record), and 89 at D = 1e-3 (computed from the old
  formula), and it is now 99 at all of them. A result moves only when its
  NRG run reached the end of the tail (`stop = "chain"`, no fixed point
  before it); a run that stops at its fixed point is the same as before.
  Before the fix, on 3 spins with the metal under the middle spin
  (`head="exact"`, keep 256), the default tail moved the curve by 7.3e-3 of
  its peak at D = 1e5 and by 9.2e-2 at D = 1e8, against a tail of 113
  clean sites. After the fix the tests measure the exact head at D = 1e5
  and 1e8 to be the D = 1 calculation with every energy times D, to 1e-5
  of the peak of A; the move against the old curves was not measured. With
  `head="dmrg"`, a correct hand-over raised `ValueError` in `_check_prefix`
  from D of about 1e4 on, after the DMRG solve of the head; it now runs.
  The check is now 1e-12 of the largest hopping of the head, so at D = 1
  it is about 2 times tighter than the old absolute 1e-12 (largest hopping
  about 0.58 at Lambda = 4); two chains of one mesh agree to about
  1e-16 D.

## The 2026-11-21 explicit state of the ED `vev`

`vev(op, wf=x, mode="ED")` now returns $\langle x|op|x\rangle$, unnormalized,
as `vev(op, wf=x)` does on DMRG. At T=0 the ED route dropped `wf=` and
returned the ground-state value of `op` without a warning, so every such
call before this date measured the ground state of the chain, not `x`. On
a 4-site chain with H the total number, $\langle N\rangle$ of a two-fermion
state came out as 0 (the vacuum), and is now 2. `wf=` at T>0 raises, and a
`wf` that is not an ED state raises `TypeError` (`tests/test_gaussian_mps.py`).

## The 2026-11-22 fermion strings of a long-range v3 Hamiltonian

On `itensor_version=3` a Hamiltonian whose hoppings and pairings would
carry more than `groundstate.NATIVE_STRING_FACTORS` = 10000 explicit `F`
factors in total, on a chain of spinless fermion sites, now goes to
ITensor's AutoMPO with the names `C` and `Cdag` of those terms kept, and
the AutoMPO threads their Jordan-Wigner strings itself. The operator is
the same, but its MPO is built another way, so energies and states move
at the level of the solver noise: 6e-8 on the 128-orbital Gaussian-basis
Anderson chain at `maxm=16`, against an error of 2e-4 there. Below the
threshold nothing changes, to the bit, and that covers every Hamiltonian
with short-range hopping; a dense complex hopping matrix on spinless
sites crosses it from 33 sites. Parity-odd terms, four-fermion terms, every other operator and
the real-time routes keep the explicit strings. ED, `"python"` and
`julia_live` are untouched (`tests/test_native_fermion_strings.py`).

## The 2026-11-22 installer rework: what is said at import

No number moves: on x86-64 with GCC the compiler command, the flags and
the order in which compilers and LAPACK/BLAS are tried are the same as
before (`tests/test_installer.py` pins the command). What changes is what
`import dmrgpy` says. A compiled extension that is there and does not
load, because it was built for another interpreter or because a library
of an environment module is missing, now gives a `RuntimeWarning` with the
reason; before, it counted as "not compiled", and the chain ran on
`"python"` or, with an explicit `itensor_version=3`, on ED, under that
wrong label. An extension that is older than its C++ sources gives a
`RuntimeWarning` that names `python install.py --extension-only`; it is
decided by a hash that the build records, so an extension built before
this date has no record and gives no warning until it is rebuilt. The
message printed when an explicit C++ version falls back to ED carries the
same reason (`tests/test_backend_status.py`).

## The 2026-11-27 growth gate of CLIK-MPS

A Lindblad spectrum (`Lindblad_Chain.get_spectrum`, `get_krylov_spectrum`
with `traceless=True`) changes only where the old gate rejected a step
whose norm grew by more than e^1. On the real branch a growth up to
(1/2) ln D is now accepted, so a run that settled at more sub-steps, or
ended in "reduce dt", now runs at fewer sub-steps or finishes. On the
complex branch such a step is redone at twice the sub-steps and kept when
both agree to 10%. A run whose steps all grew by less than e^1 is the
same to the bit. On the seeded 3-site Bose-Hubbard at dt=2 the call that
raised now returns, with a `RuntimeWarning` that one mode took over the
complex branch; its fifth level is 0.25 off ED, the other five of the
slowest six 2e-9 to 9e-3 (`tests/test_clik_growth_gate.py`, `docs/clik_mps_lindblad_plan.md`).

## The 2026-11-27 guard of the variational correction vector

No returned number changes; a call that returned wrong numbers raises.
`cvm_solver="variational"` on v3 and `"python"` raises a `RuntimeError`
when its MPO of (H-E0-omega)^2+eta^2 is off its exact value on the ground
state by more than a tenth of eta^2, and `cvm.py` raises on every backend
when a weight is below -1e-6 of ||B|GS>||^2/(pi eta). On two spins on two
Wilson chains at cutoff 1e-10 this is every call from 16 sites on, whose
weights were negative or wrong (-7.4e-5 against 0.0097 at zero bias on
44 sites). Below that, as on every chain of `tests/test_ddmrg_v3.py`,
nothing changes (`docs/known_issue_ddmrg_compressed_operator.md`,
`tests/test_ddmrg_operator_guard.py`).


## The 2026-11-30 Arnoldi route for non-Hermitian excited states

`get_excited_states(n>1)` and `get_excited(n>1)` of a non-Hermitian $H$ on
DMRG (v2, v3, `"python"`, `julia_live`) return other states, and in part
other levels. Before, the default searched one state at a time, each
deflated against the ones before, with `ncv=10`. For a non-Hermitian $H$
this gives the Schur vectors and not the eigenvectors: the eigenvalue of
the second state was right to 3e-9 and its residual
$\lVert H\psi-E\psi\rVert$ was 0.28 to 0.59 on the two 10-site chains of
`docs/nh_eigensolver_plan.md`, and on the non-reciprocal one the third and
fourth values were not levels at all. Now the default is one search for
n+6 levels with `ncv=40`, then $H$ diagonalized in the span of the states
found with their measured overlap matrix, and the n lowest are kept. On
both chains at 10 sites, four levels and three seeds, every level is
found, with residuals of 4e-9 on ED vectors and of 4e-6 to 1.5e-5 on
`"python"` MPS at `maxm=64`, 45 to 58 s for four levels, where the
search of before took 61 to 75 s for three
(`docs/nh_eigensolver_plan/checks_phase1_public.out`). `recursive=True` gives
the old search, now followed by the same diagonalization. A degenerate
copy is still found only through rounding, as in ARPACK.

Four more changes go with it. The chain's `maxm`, `cutoff` and sweep
parameters are now sent to the session on this route, which nothing did
before: with `is_hermitian()` answered from its cache, a `maxm` raised
after a first call left the session at its old value. The residual of
every returned state is measured, with nothing truncated on MPS, stored as
`excited_residuals`, and a `RuntimeWarning` names every state above
1e-6 of the scale of the NH-DMRG certificate, on MPS above 30 times the
square root of the cutoff when that is larger; at `maxm=20` on 10 sites
the search reported a bound of 1e-8 for states with a residual of 0.1.
`shift_invert_excited_states`, behind `get_gs_degeneracy` of a
non-Hermitian $H$, and `generalized_excited_states` get the same
diagonalization in the span. And the Arnoldi extension of `arpacktk.py`
wrote 1 in place of 0 on the subdiagonal of its Hessenberg matrix after an
invariant subspace, where it restarts from a random vector, so any search
whose Krylov space closed (a degenerate level, a space as small as the
Krylov size) worked with a wrong projected matrix: on a 4-site chain with
`ncv=16`, the dimension of the space, two states had residuals of 7e-5 and
6e-3, and now 1e-15. A search whose Krylov size the space cannot hold
raises in `arnolditk.random_state` after 20 random starts, where it
looped without end, and a request the space cannot hold (n+2 states, or
n+2 directions for the recursive search) raises `ValueError` naming
`mode="ED"`. The vectors are formed by the exact MPS sum, in groups of
four, on `"python"` and on v3 outside a conserved sector. The order of the
returned states is that of the Ritz values with the tie window of
NH-DMRG: the four lowest levels of the PT chain share one real part, and
on MPS `get_excited(n=2)` kept a pair set by the noise of the run.

In a conserved sector the Krylov size is capped by the dimension of the
sector, counted on the ED object for chains of at most 10^4 states. On
`"python"`, whose dense SVDs leak about 1e-16 into the other sectors, the
diagonalization in the span keeps only its directions with a measured
charge variance below 1/2, and fewer than n of them raises
`RuntimeError` naming `itensor_version=3` and `mode="ED"`. On the PT
chain at Sz=0, whose lowest pair is tied in real part with levels of
Sz=+-1, the search of the first version of this change returned a level
of Sz=+-1 on `"python"` (6 and 8 sites) and raised on v3 at 6 sites,
where the sector has 20 states; the old recursive search returned the
sector's pair on `"python"` and on v3 at 8 sites, and was 4e-4 off on v3
at 6 sites. Now all four give the sector's pair with residuals of 1e-13
or less. `eigenvalue_degeneracy` sends the sweep parameters too. In a sector whose
levels lie above those of other sectors the leak of `"python"` grows
toward the lower sectors over the restarts: at Nf=2 on the 8-site
non-reciprocal chain the second state was a level of Nf=3, and before
this change the first state was the global ground state, of Nf=4. A
projector onto the sector in the products would cure it at the root and
is left open. The dimension of a boson site was counted as its code,
104 for four levels, so no Krylov size of a boson chain was capped.

`submode="EX"` on a non-Hermitian $H$ reads this route with `nex=20`, so
a search for 26 levels. On the 6-site non-reciprocal chain on `"python"`
it took 178 s before and 34 s now. It is far from ED both times, a
largest deviation of 0.74 before and 0.46 now against a largest value of
0.40, since `dcex.py` diagonalizes the projected $H$ with `eigh`; that is
a separate item of `docs/nh_eigensolver_plan.md`.

Left open. A deflated search of `shift_invert_excited_states` and of
`generalized_excited_states(recursive=True)` can stop unconverged,
residuals 9e-3 and 2e-2 on 6-site and 5-site chains, with or without the
new step, and neither route measures or warns. One Arnoldi search finds
two or three copies of a 7-fold level, and some of its states pass the
Ritz bound with residuals of 3e-3 to 1e-2, as before; the new warning
reports them. (The recursive search of a Hermitian A also had a wrong
deflation, fixed on 2026-12-23. The unconverged first state of a
non-Hermitian A is still open.) A sector smaller than `ncv` of a chain
above 2^14 states (one particle on 30 sites) raises from the random restart, naming `ncv`.
The exact sum in groups of four holds (4 maxm)^2 numbers per site and
group, and its memory at a large `maxm` and length was not measured
(`tests/test_nh_excited_states_repair.py`).

## The 2026-12-01 EX correlator of a non-Hermitian Hamiltonian

`get_dynamical_correlator(submode="EX")` of a non-Hermitian $H$ returns
other numbers on `mode="ED"` and on the DMRG backends. The route
diagonalized $H$ in the span of its basis with `scipy.linalg.eigh`, which
reads one triangle of a matrix that is not Hermitian, and took the
conjugate of each right state as the bra of $B|GS\rangle$. Now $H$ in the
span is diagonalized with `eig`, and the result is the Lehmann sum
$\sum_n\langle GS|A|R_n\rangle\langle L_n|B|GS\rangle/(z-E_n)$ over the
levels in the span, the sum the non-Hermitian CVM computes when the span
is the whole space, with $\langle GS|$ the conjugate of the right ground
state. On ED vectors $\langle L_n|$ is the true left eigenvector of the
level, from a search on $H^\dagger$, so that a truncated basis drops the
poles it does not hold and keeps the exact residues of the others. On MPS
it is the left vector of the projected problem, whose residue differs by
$\langle L_n|(1-P)B|GS\rangle$, with $P$ the projector on the span, and
a `RuntimeWarning` names the weight of $B|GS\rangle$ in the span and the
bound kappa times the square root of the missing weight when that bound
is above 0.1 or the weight below 0.9. On the 6-site non-reciprocal chain
of `docs/nh_eigensolver_plan.md`, the pair $(c_2, c^\dagger_2)$ and a peak
of 0.91, the largest deviation from the exact correlator goes from 0.88
to 7e-13 on ED with the whole Fock space as basis, and from 0.80 to
9.5e-3 on ED with the default `nex=20`, which is the exact sum over the
20 lowest levels. On `"python"` at `maxm=64` with `nex=20` it was 0.87
and is 0.16 to 0.63 over three runs, since the Arnoldi basis of
`get_excited_states` changes from run to run and its upper states are
not converged (residuals up to 0.1, which that search warns about); the
new warning fires there, with a bound of 0.74
(`docs/nh_eigensolver_plan/ex_non_hermitian.out`). A Hermitian $H$ takes
the route of before, unchanged, which the existing EX tests pin
(`tests/test_dynamical_correlator.py` among others); the new cases are in
`tests/test_dcex_non_hermitian.py`. Only ED and `"python"` were run.

## The 2026-12-01 SVD of the `"python"` backend

Every truncation of `"python"` goes through `pyitensor/svd.py`, and two
things changed there. First, when numpy's SVD raises "SVD did not
converge" on a finite matrix, the SVD is redone with LAPACK's
QR-iteration driver `gesvd` instead of the divide-and-conquer `gesdd`.
This only changes calls that raised before, so no number of a call that
finished moves. The failure is inside MKL: sixteen calls of Phase 5 of
`docs/nh_eigensolver_plan.md` raised it on Triton after 6 minutes to 3
hours,
on finite complex matrices of 111x128 to 287x256 with smallest singular
values of 1e-16 to 7e-10, and `gesvd` converged on every one of the nine
that were captured. Second, a spectrum with NaN or inf values now raises
`LinAlgError`, where before it went on into the MPS. numpy returns inf
singular values without raising for some matrices with an inf entry, and
a JAX SVD returns NaN for a NaN entry, so a calculation that went on with
such numbers raises now. A failed `eigh` of the Gram route takes the exact
SVD, and the SVD split of CBE takes the same fallback. The tests are in
`tests/test_pyitensor_svd_fallback.py`.

## The 2026-12-01 experimental mark

Four methods warn once per process with
`dmrgpy.capabilities.ExperimentalWarning` when they are called. No number
changes. A script that turns every warning into an error raises on its
first call of one of them. The four were picked by the author on
2026-12-01, each for an open record:

| Call | Why it is marked |
|---|---|
| `sc.kpm_energy_truncate=True` on `submode="KPM"` | at the default `kpm_scale` the spectrum of a 6-site XXZ chain is 2.8e-2 off ED, 12% of the peak, with no other warning (`docs/known_issue_kpm_energy_truncation_window.md`) |
| `sc.cvm_solver="variational"` on `submode="CVM"` | it raises from about 16 sites on a Kondo chain, and its 44-site reference of the chains on a metal came out negative (`docs/known_issue_ddmrg_compressed_operator.md`) |
| `get_esr_spectrum` | the open items of the 2026-11-21 hunt, and no run on `"julia_live"` |
| `ysr.get_stm_spectrum(submode="NRG")` | the exact first shell is not converged at 8 spins (16% between keep 3200 and 6400), a 30-site DMRG head stops at its graded basis, and there is no `"julia_live"` route |

A method stops warning when the tests of its validation gate (ED on two
models, and a second MPS backend at a larger size) are named in its row
of `src/dmrgpy/capabilities.py`. The mechanism is in
`docs/development.md` 4.11, and the tests are `tests/test_capabilities.py`
and `tests/test_capability_conformance.py`.

## The 2026-12-01 restart of the Arnoldi route

The implicit restart of `algebra/arpacktk.py` (`apply_shifts`), behind
`get_excited_states(n>1)` of a non-Hermitian $H$ on DMRG, the
shift-invert search of `get_gs_degeneracy` and the generalized search,
now puts its Hessenberg matrix back to exact Hessenberg form after every
shift and leaves the exact zeros of $Q$ out of the new basis $VQ$. The
algorithm is the same. What moves is the roundoff below the subdiagonal,
which a small subdiagonal next to a converged pair raised to entries of
$Q$ up to 2.6e-9. On ED vectors, both 10-site chains of
`docs/nh_eigensolver_plan.md`, ten seeds each, the same four levels come
back. On the PT chain the largest residual of a call goes from 7e-11 to
9e-8 before to 1e-11 to 4e-8 now, and on the non-reciprocal chain it
stays between 9e-11 and 4e-10 (`restart_rule_gate_ed.out` before,
`banded_restart_gate.out` now). On
`"python"` MPS at `maxm=64` the levels and residuals are the same in six
seeds per chain, with 7 to 14 per cent fewer MPS sums
(`docs/nh_eigensolver_plan/banded_restart_gate.out`).

## The 2026-12-01 coefficient read of the ESR Krylov route

`get_esr_spectrum(mode="DMRG", submode="KRYLOV")` reads the eigenstates
of its common basis from their coefficients (`esrtk/spectrum.py`'s
`_sum_spectrum`, over an `mpssum.MPSBasis`) instead of contracting each
of them into one MPS at `maxm`. V, D, K, the norms and the energy error
sigma are now those of the uncontracted eigenstates, and the curves move
by the truncation error of the contraction they no longer have. On
`chain(n, tip=True)` of `tests/test_esr_stm.py`, read twice from the same
DMRG states:

| Chain | Backend | Change of the curve, of its peak |
|---|---|---|
| 8 spins, `maxm=16` | `"python"`, v3 | 2.1e-9, 1.0e-8 |
| 12 spins, `maxm=32` | `"python"`, v3 | 2.6e-8, 4.2e-8 |
| 14 spins, `maxm=64` | `"python"`, v3 | 2.7e-8, 1.9e-8 |

Their errors to ED were 1.3e-7 to 1.6e-7 at 14 spins and 3.5e-6 at 12, so
the change is 5 to 100 times below them. sigma, and so the
`position_bound` of `return_poles`, is now that of the state whose V, D
and K are read. Where the truncation is strong this can decide the
degeneracy test: on 8 spins at `maxm=8` on `"python"` the state at 34.47
GHz has sigma 0.186 GHz uncontracted against 0.101 GHz contracted, so two
states 0.24 GHz apart above the window are degenerate within their errors
and the call raises, where the contracted read ran with a curve 1.7e-2 of
the peak off ED. v3 already raised there with the contracted read, on
the same pair of states, so the two backends now raise in the same
case. At `maxm` 2, 3 and 4 on 8 spins both reads raise the
same degeneracy error. When the closure guard runs (H conserves a charge
that S^+_k changes) nothing changes, since the states are contracted as
before.

## The 2026-12-01 operator set of the variational correction vector

`cvm_solver="variational"` on v3 and `"python"` now keeps its operator
M = (H-E0-omega)^2 + eta^2 as a set of uncompressed terms, two layers of
H, H and a number (`docs/development.md` 4.13), where it was one MPO
compressed at the DMRG cutoff. Three things move.

- **It returns numbers where it raised.** On two spins on two Wilson
  chains at cutoff 1e-10 the old MPO failed the operator check from 16
  sites on, so every call there raised a `RuntimeError`. Now
  <GS|M|GS> is right to 1e-9 eta^2 from 8 to 44 sites and the call
  returns. Below 16 sites, and on every chain of `tests/test_ddmrg_v3.py`,
  the weights are the same to the solver tolerance.
- **b = -eta B|GS> is applied without truncation**, where it was
  truncated to `cvm_maxm`, and the start is that b made canonical and
  truncated to `cvm_maxm` once. The weight then cannot exceed the exact
  weight of the ground state. It moves the result only where B|GS> needs
  more than `cvm_maxm`: on the 8-site Kondo dimer at omega 0 the weight is
  0.0141 against 0.0079 before at `cvm_maxm=4` (ED 0.0740), and the same
  to 1e-7 at `cvm_maxm=16`.
- **v3 drops its solver scale** `hscale_up_` on this route. It was an exact
  power of two and nothing in the route meets an absolute threshold, so
  only roundoff moves (`test_v3_small_scale_hamiltonian` still passes at
  1e-9 of the peak).

New behaviour: the route warns with a `RuntimeWarning` when local solves
of its last sweep end at `cvm_local_maxiter` (a new chain setting,
default 200, the old fixed cap), naming the count; it is common from
about 16 sites at the default, where the local systems have a condition
number of about (bandwidth/eta)^2. `get_dynamical_correlator(submode="CVM",
info=True)` returns a third element, a dict with the operator check, the
local solves, those at the cap, those with negative curvature, W per
sweep and the cost, on the global CG as well (iterations and residual per
frequency). The default return is unchanged. The route stays experimental,
since the weights are not shown to be converged in `cvm_maxm` above 12
sites. `julia_live` is not changed: its capability cell is now "partial",
since `ddmrg.jl` still squares a compressed MPO
(`docs/known_issue_ddmrg_compressed_operator.md`).

## The 2026-12-02 pole check of the TASK correlator

No returned number changes. `get_dynamical_correlator(submode="TASK")`
now computes the two-site variance of the poles that carry part of the
curve on `es`, and raises one `taskdmrg.TaskPoleWarning`, a
`RuntimeWarning`, when such a pole has sqrt(variance) above the
broadening `delta`. The curve is returned as before. On two spins on two
Wilson chains (8 to 14 sites, eta 0.02) the pole near omega=0.3 is
displaced and split, the curve there is 1.8 to 5.7% off ED, and the call
now warns; before it was silent, since `missing_weight` is 3e-7.
`ysr.get_stm_spectrum`, `zaverage.stm_poles` and
`zaverage.zaverage_stm_spectrum` warn once per call, not once per
correlator or twist. A script that turns every warning into an error
raises on such a call. Of the TASK tests, one call warns: the S=3/2
degenerate pair before padding in `tests/test_task_bond_padding.py`,
4.8e-2 off ED.

Four outputs grow. `return_poles=True` adds `"loose_poles"`, the
flagged lines. `taskdmrg.get_poles` adds `"scale"`, the product of the
largest coefficients of A and B. `zaverage.stm_poles` returns
`"variance"` (NaN for the poles not checked) and `"loose_poles"`.
`get_dynamical_correlator` takes `variance="relevant"` (the checked poles
only), and `variance=False` turns the check off. The default call costs
up to 12% more on two frequencies and 5 to 34% more on 201, at 12 and
14 sites (`docs/development.md`, section of TASK;
`tests/test_task_pole_variance_warning.py`).

## The 2026-12-02 direct solve of `CVM_explicit`

`submode="CVM_explicit"` on `"python"` and v3 solves the resolvent
(z - H) y = B|GS> by two-site sweeps of its own (`docs/development.md`, the
direct solve of the resolvent), where it went through `applyinverse`.
What moves:

- **Weights that were exactly 0 are not.** On the 8-site Kondo chain of
  `ysr.spin_chain_on_metal` (two spins, eta 0.02, omega 0.3) the old
  route returned 0 at `maxm` 4 and 8, the right-hand side handed back as
  the solution. It now returns 0.1454 and 0.9930 at `cvm_maxm` 4 and 8
  (ED 0.9341), both with a warning naming `cvm_maxm`.
- **The bond dimension of the solve is `cvm_maxm`**, not the chain's
  `maxm`, and B|GS> is applied exactly instead of being truncated to
  `maxm`.
- **`cvm_maxm` follows `maxm` unless it is set** (the author's pick of
  2026-12-02). Its default is `None`, meaning the chain's `maxm` at the
  time of the call. Before, it was 30 for every chain that did not set
  it: the default was taken before the constructor keywords were
  applied, so `Spin_Chain(..., maxm=64)` and `sc.maxm = 64` both left
  `cvm_maxm` at 30. So on `"CVM"` with the conjugate gradient and on
  `cvm_solver="variational"`, every chain whose `maxm` is not 30 and
  that never set `cvm_maxm` now solves its correction vectors at `maxm`:
  better converged and more expensive for `maxm` above 30, and less
  converged for `maxm` below 30. `"CVM_explicit"` already ran at the
  chain's `maxm` and does not move from this. A chain that sets
  `cvm_maxm` is unchanged.
- **One solve per frequency** for a Hermitian H and an adjoint pair; the
  result is the same to the solver tolerance.
- **The sweeps stop on the change of the weight** (below a tenth of the
  new setting `cvm_weight_tol`, default 1e-2) instead of the residual of
  the vector, so they run two or three sweeps where the old rule ran one
  to three. At a bond dimension that holds the correction vector the
  weight can then be off by about 1e-4 of itself (2.4e-4 on the 6-site
  fermion chain of the tests at omega 2); set `cvm_weight_tol` lower
  for tighter numbers (`tests/test_direct_correction_vector.py` uses 1e-7
  to pin agreement with ED at 1e-6).
- **v3 takes the sweeps instead of BiCGSTAB.** On 12 sites the old route
  did not return in 14 minutes; the new one gives the same numbers as
  `"python"` to 4e-7 of the weight.

New behaviour: two `RuntimeWarning`s, naming `cvm_maxm` when 100 times
the discarded weight of the last sweep is above `cvm_weight_tol` and
naming `inverse_nsweeps` when the weight still changed by more than a
tenth of it, and `info=True` (a third element, per frequency: the weight
per sweep, the discarded weight, the estimated error, the change, the
sweeps, the local solves, those at the cap, the products with H, the
seconds). A conserved sector keeps the old route with a warning.

`applyinverse` with `inverse_solver="sweep"` (the default on `"python"`
for an operator not proven Hermitian) no longer returns its start, the
right-hand side, unless the start meets the tolerance; it returns the
swept iterate of smallest residual, and its warning reports that
residual. It moves only where the first sweep raised the residual above
that of the start, and there the old answer was the right-hand side
itself. v3 has the same sweeps by name (`inverse_solver="sweep"`); its
default stays BiCGSTAB.

`cvm_solver="variational"` returns the same weights, and now warns naming
`cvm_maxm` when the weight its truncations lose is above `cvm_weight_tol`
of the returned weight (`info=True` key `truncation_loss`): on the 8-site
Kondo chain at omega 0.3 it fires at `cvm_maxm=8` (0.22 of ED) and not at
16. Its cap warning no longer suggests that raising `cvm_local_maxiter`
certifies the weight.

## The 2026-12-02 sweep check of the ground state

No returned number moves. A Hermitian ground-state solve on `"python"`
and on v3 now gives a `RuntimeWarning` when its energy still changes by
more than 1e-9 of the energy scale of H over its last sweep (the scale
is the sum of the magnitudes of the non-constant coefficients of H). The
warning names `nsweeps`, or `maxm` when the truncation moves the energy
more than the sweeps do, and it comes again on every reuse of the stored
state, as the NH-DMRG warning does. The certificate is
`chain.gs_certificate`. Seed solves inside the library
(`groundstate.seed_solve`) and solves with `maxde=` do not warn.

- On the 16-site chain of two spins on a metal at maxm=64 the 10-sweep
  energy was 2e-5 to 2e-4 above the converged one, and a dynamical
  quantity computed on it was off by a factor of two, with no warning.
  At the chain defaults (maxm=30, 15 sweeps) it is 1.3e-3 to 1.6e-3
  above the exact energy, half the gap. Both now warn.
- A script that turns every warning into an error raises on such a
  solve. A test that asserts that a solve gives no warning at all fails
  when its solve is not converged. `tests/test_ysr_island.py` did,
  through the seed solve of `ysr._seed_impurity_charge`, which is now
  marked as a seed.

## The 2026-12-06 random start of `"python"` on long chains

No number moves. `randomMPS` brought the norm onto its moving center and
overflowed near 300 sites at maxm=128, so every solve without a sector
raised `LinAlgError` before its first sweep. It now rescales the center
at every step; the state drawn is the same (the tensors of a 20-site draw
agree with the old code).

## The 2026-12-06 sum of H and the charge penalty on `"python"`

A `"python"` sector solve runs on H plus the charge penalty
$\lambda\sum_k (Q_k-q_k)^2$. That sum was compressed by SVD sweeps, which
lost H next to the penalty, whose weight grows as $\lambda N^2$. On the
Heisenberg chain $2\sum_i \mathbf{S}_i\cdot\mathbf{S}_{i+1}$ at $S^z=0$,
`maxm=128`, the 80-site solve returned +36.42 with no warning, for the
v3 value -70.530474; it now returns -70.5304740584. The Neel energy of the
summed operator was +151.6 for -39.5 at 80 sites and -5.2e6 at 120. The
sum is now the direct sum, exact, at a link dimension of H plus 3 instead
of H plus 1.

- Every `"python"` sector solve moves at the level of its convergence,
  since the operator it sweeps is a different MPO of the same H plus
  penalty (on 12-site heads of the NRG route by 1e-11 to 1e-8 in energy).
- The NRG hand-over (`nrgmps.graded_basis`) reads the charges of the left
  basis of the solved state, which are graded only to the accuracy of the
  solve: the 8-site head of `tests/test_nrgmps.py` moved from 5.7e-9 to
  2.6e-8 off an integer, against a tolerance of 1e-8. The old code was
  above it too at another coupling (3.4e-8 at JK = 0.5 A_Lambda).

## The 2026-12-06 real arithmetic of `"python"`

A ground-state solve, the excited states, the band-edge bound and the KPM
recursion of a real Hamiltonian from a real state now run in float64 on
`"python"`, about twice as fast as in complex128: the 60-site Heisenberg
chain at maxm=128 from 33.3 s to 15.1 s, the 100-site one from 171 s to
59 s, a KPM correlator on 30 sites from 108 s to 65 s. A Hamiltonian, an
operator or a state with an imaginary part keeps the complex route
(`pyitensor.chain.REAL_ARITHMETIC = False` turns the real route off).

- The fresh start is drawn real, so every seeded `"python"` solve of a
  real H starts from another state and moves by its solver noise. At
  convergence the energy is the same to rounding (the 60- and 100-site
  chains to 1e-12); the 10-site KPM spectrum agrees with the complex
  route to 3e-11 of its peak.
- Heavily truncated solves wobble more from sweep to sweep on the real
  route: at maxm=4 on the 16-site test chain of two spins on a metal the
  last-sweep change is 1.5e-10 to 2.6e-6 of the energy scale over six
  seeds, against 5e-9 to 1e-8 on the complex route. The sweep check of
  the ground state reads that and warns, naming maxm.

## The 2026-12-06 graded bonds of a `"python"` sector state

A ground state, a generalized ground state or an excited state solved in
a conserved sector on `itensor_version="python"` is now brought to a
graded form at the end of the solve (`pyitensor/grading.py`): every bond
basis is made of charge eigenstates and the state has no weight outside
its sector. Before, the penalty held the state in the sector to about
1e-11 in $\langle(\hat Q-q)^2\rangle$, and the bond bases were not closed
under the charges, since the dense SVD rotates the degenerate Schmidt
values of different charge blocks and the truncation cuts through them.

- **Energies move by the weight the state had outside the sector.** On
  one spin on 7 Wilson sites (Nf = 8, 2Sz = 0, `maxm=64`, 20 sweeps) the
  energy moved by 8e-12, 1e-12 and 3e-12 at JK = 0.3, 0.4 and 0.5
  `lambda_factor(4)`, and $\langle(\hat Q-q)^2\rangle$ went from 6e-11 to
  2e-15. On a 12-site Heisenberg chain at 2Sz = 0 cut at `maxm=10`, a
  solve that warns that it is not converged, the state had 3.8e-8 outside
  the sector and the energy moved by 3.0e-8, from -5.142070745 to
  -5.142070775. A converged solve that fits in its bond dimension does
  not move (the 80-site chain at `maxm=64`: the same energy to 1e-10).
- **The NRG hand-over of a `"python"` head no longer raises at random.**
  `nrgmps.head_tail_poles` on that chain raised "graded_basis: 2S^z of
  the left basis is not an integer" (off by 1.7e-5, 9.7e-8 and 5.6e-7 at
  the three couplings, against 1e-8) or "the start shell Hamiltonian is
  not block diagonal" (2.6e-2 off the blocks). The start shell is now
  block diagonal to 2e-15. The spectra of a head that passed before move
  by the same small amount as its state.
- **New warning.** A solved state that passes the sector check and still
  has more than 1e-6 of its weight outside the sector is returned as it
  is, with a `RuntimeWarning` that its bond bases could not be graded.

The sweeps, the penalty and the result of every other backend are
unchanged. The cost is one pass over the bonds, 0.03 s on a 40-site
chain at `maxm=64` against 9 s for the solve.

`nrgmps.head_state` now starts the `"python"` solve from the seed of
`ysr._seed_impurity_charge`, as v3 always did. A `"python"` head of three
spins on four Wilson sites raised "the solved state has weight 1.000e+00
outside one electron per penalized spin site": none of the 48 product
states of its in-sector start has one electron on each spin, and no term
of H changes the charge of a spin site. The heads of one spin, which
passed without the seed, now start from it too, so their energies and
spectra move within the convergence of the solve.

## The 2026-12-06 start state of a sector that does not fix every charge

The start state of a sector solve on v3 and `"python"` was a sum of
permutations of one product state, all with the same value of every
charge, also of the charges the sector does not fix. When H conserves such
a charge, the solve could not leave its value. On the 3-site native
Hubbard chain with U=2 and a field 0.4(N_up-N_dn), at Nf=3, one v3 draw in
three returned -1.42008937, the lowest state of another S^z, for the exact
-2.22008937, with a converged certificate and no warning. Each site of the
start now takes a random state among those with the same conserved charges,
so the start spans the charges the sector leaves free. Every sector solve
starts from another state and moves by its solver noise.

## The 2026-12-06 hole hunt (`docs/audit_2026_12_06_hole_hunt.md`)

- `get_kondo_cloud` on a chain in a Gaussian basis (`set_gaussian_basis`,
  `wilsonchain.anderson_chain(basis="gaussian")`) is the cloud of the
  original lead, equal to the site basis on ED, v3 and `"python"`; before,
  it was that of the rotated orbitals. `kondocloud.anderson_lead(6,
  ed=-0.5, U=1, Gamma=0.5, chain="interleaved")` in its U=0 basis: Sigma
  from [1, 0.0016, 0.0008, 3e-5, 2e-5, 0] to [1, 0.351, 0.358, 0.148,
  0.149, 0], xi_0.9 from 1 to 5. One `GaussianBasis` set on two chains no
  longer makes the first measure the second (<n_imp,up> 0.6848 to 0.5931).
- ED reads an explicit state as its ray: `vev(op, wf=x)`,
  `get_magnetization(wf=x)` and `gs_energy_fluctuation(wf=x)` on
  `mode="ED"` (and on the v3 chain below 3 sites that falls back to ED)
  return <x|op|x>/<x|x>, as v3 and `"python"` always did. On the 6-site
  XXZ chain with x = Sx_1|gs>: <Sz0> 0.011970 to 0.047880, <H> -0.293479
  to -1.173915. A zero state raises `ValueError` on every backend (0j on
  ED, NaN on v3, ZeroDivisionError on `"python"` before). This corrects
  the premise of "The 2026-11-21 explicit state of the ED vev": the DMRG
  backends were never unnormalized. ED `get_excited()` with no `n` returns
  2 levels as DMRG does (10 before); the ED overlap of two sectors of the
  same charges is exactly 0 (0.439 before); an ED state read on a chain in
  another sector raises.
- `get_charge_gap` solves the shifted sector when a sector is set (0.802445
  on ED, v3 and `"python"` for the 7-site spinless chain at Nf=3, which
  hung on ED and aborted on v3), and raises on a non-integer or
  out-of-range target and at a penalty of 4 times the scale of H.
- An H set as an MPO is judged by the coefficient scale its
  `StaticOperator` carries: S^2_total on 6 sites no longer warns (scale
  1e-15 to 108), and the tolerance of `toMPO(h + c)` tightens to that of h
  (9.99e-6 to 4.60e-8 at XX24 + 1e4), so a solve there that was silent can
  now warn.
- METTS refuses a collapse basis frozen in a Z_m that H keeps on any local
  dimension. Calls that raised nothing and returned a frozen average now
  raise: spin 1 with E(Sx^2-Sy^2) and ("Sz",) (<P> = +-1 for 0.2255, <H>
  2 to 3% off), spin-1 XXZ and the S=1/2-S=1 ferrimagnet with ("Sx",),
  bosons with a pair term with ("N",), spin 3/2 with S+^3 + S-^3 and
  ("Sz",) (<H> -6.16 to -7.41 for -7.12).
- `MPSSum.norm2/norm/expectation/matrix_element(ket=None)` on `"python"`
  and v3 outside a sector, when the cancellation estimate is above `tol`
  and the summed state needs a bond above maxm, move from 3e-2 to 2.3e-1
  off the exact value to within 1e-10 (the norm of the 10-spin case at
  seed 1: 1.8529 to 1.9698218775). `info["error"]` and
  `info["relative_error"]` grow by sqrt(L), so a call whose old estimate
  lay between tol/sqrt(L) and tol now falls back or warns. `"pairwise"` on
  `"python"` and `"densitymatrix"` on v3 raise `NotImplementedError` (they
  raised `ValueError`), and a typo on v2 and `julia_live` raises
  `ValueError`.
- `CVMimag` returns the house density for a pair that is not adjoint
  ((C0, Cdag2) of a 6-site fermion chain with complex hoppings: 0.4009 to
  7e-4 of the peak), complex for every pair, and its 20 inputs are solved
  to 1e-10 by the `CVM_explicit` sweeps: on v3 the 6-site Heisenberg chain
  at delta=0.05 moves from 0.376 to 0.035 to 0.066 of the peak off ED and
  its main peak from 0.923 to 1.000 of the exact height. A curve whose
  leave-one-out certificate is above 0.1 of the peak warns.
- `CVM_explicit` takes one solve per frequency where conjugation maps the
  problem onto itself, at most 1.1e-10 of the peak from the two-solve
  route, in half the time; `info["solves_per_frequency"]` goes from 2 to 1.
- New `ValueError`s: delta <= 0 on CVM, CVM_explicit, CVMimag and KPM (v3
  returned [0.1032, 0.1040] at delta=0, `"python"` an OverflowError),
  `cvm_maxm` or `inverse_nsweeps` below 1 (zeros returned as converged),
  an unknown `cvm_solver`.

## The 2026-12-06 ED construction speedups

- Every entry of an assembled ED operator (`multioperator.MO2matrix`) is
  the same number as before. On spin-1 and mixed-spin chains the entries
  are stored in another order, since the old route took it from a sparse
  product that reversed each row, so H@v moves by rounding there, at most
  1.3e-15. ED energies stay inside their run-to-run noise of 1e-15 to
  1e-14 (ARPACK starts from a random vector). On every other chain the
  matrix is stored exactly as before, and the spin and fermion operators
  of the ED chains are identical array for array.
- `get_kpm_emax` on ED asks for the top level only. emax moves by solver
  noise, about 1e-12 at 16 sites, the number of polynomials does not
  change (204, 240, 276 at 12, 14, 16 sites), and the KPM curve moves by
  at most 7e-14 for a peak of 0.30, its own run-to-run spread.
- The ED ground state is solved once, for one level: `gs_energy()` stores
  the state it solves, and `get_gs_array` asks the deflated solver for the
  lowest level only (it asked for 3 and kept 1). The energy is the same
  number; in a degenerate ground level the stored state is another member
  of the level, as any solve may give. A ground-state energy and one `vev`
  on 16 spins take 2.3 s against 16.4 s, together with the operator
  speedups above.
- A non-Hermitian ground state on `"python"` in a conserved sector is that
  of the sector (`gs_energy`, `nhdmrg`, `get_excited_states(n=1)`,
  `gs_energy_generalized`, and everything measured on it): the 6-site
  non-reciprocal chain at Nf=2 moves from -2.1714491-0.85097105j to
  -2.04840686, the PT XX chain at 2Sz=4 from -1.39612641-0.20120744j to
  -0.84955571, the generalized problem with A = 1 + 0.2 N_0 from
  -2.09714826-0.91078299j to -1.9589077-0.04836283j.
- A non-Hermitian `get_gs_degeneracy()` on DMRG counts the lowest levels:
  4 sites with H+3 from 1.01 to 2.0102, 6 sites from about 1.2 to 2.2021.
- The default non-Hermitian `gs_energy()` when both routes miss the
  certificate keeps the pair of smaller backward error: the 10-site
  Hatano-Nelson chain at t_r/t_l=0.05 moves from 0.38 to 0.71 off the exact
  E0 to 0.016 to 0.018 off, still warned. An uncertified `nhdmrg`,
  `nhdmrg_generalized` or route choice is a RuntimeWarning, not a print.
- `submode="EX"` on ED for a non-Hermitian H takes its left states by
  eigenvalue: on the 6-site PT chain nex=31 to 33 were wrong by up to
  5.4e-2 of a peak of 0.619 and are exact; cuts that raised (nex=28, the
  8-site ferromagnet at nex=1 and 2) return the result, and a cut inside
  an exactly degenerate level returns the least-norm projector. A left
  basis that cannot be formed raises ValueError naming `nex`, and an
  unknown mode of `get_gs_degeneracy` raises ValueError.

## The 2026-12-06 speedups and the leads of the hunt

- The `"python"` TASK basis of a real H is real again: the real-arithmetic
  solve hands over a real state, for which the export kept the complex MPO
  of H, so the tangent space was complex and the real form of the TASK
  matrices was lost. The spectra are the same to rounding.
- The ground state of a conserved sector on `"python"` is block-sparse
  (`pyitensor/qndmrg.py`), with no charge penalty in the solve. A
  converged energy does not change: the Heisenberg chain at Sz=0 gives
  -17.5414732998 at 40 sites and -26.4030151472 at 60 sites on both routes
  and on v3, the native Hubbard chain at 24 sites -13.4060699722 against
  -13.4060699703 on the dense route. An unconverged solve moves, since the
  start of a real H has real coefficients and the first sweep runs in a
  right-orthonormal gauge. The solve is 7 to 52 times faster. TASK on the
  promoted spin-1 parity state at `cutoff=0` is 1.4e-5 off ED where the
  dense route gave 2e-8, since the block state has none of the
  zero-weight bond directions of the dense solve. The route is off by
  default (`qndmrg.ENABLED = False`) until a start that misses a charge H
  conserves exactly is handled: on the 4-site Kondo chain of
  `ysr.kondo_chain` at Sz=0 it returned +1.1492010594 for -2.0054710722.
  So no default number moves from it.
- The `"python"` DMRG sweep (Davidson row stores, right environments kept
  between sweeps, a matvec that does not transpose the vector, the thin
  SVD split) moves results by rounding and by solver noise: ground states
  by 1e-13 to 1e-11, the 100-site Heisenberg chain at maxm 64 with seed 7
  by 1.8e-9 (master's own seeds spread 3.6e-10), excited levels by 2e-9
  (spread 2.6e-9). Time evolution is unchanged to the bit. On the
  truncation-limited 6-site chain at maxm=4 the last-sweep change is now
  1e-8 to 5e-6 over seeds 0 to 7 (it was 5.5e-7 to 5.9e-5), so a seed that
  warned can now pass the sweep check.
- `CVM_explicit` on `"python"` and v3 keeps the Krylov basis of its local
  solve (`info["matvecs"]` halves, the weight is the same to the bit),
  warm-starts from a certified neighbouring frequency (certified weights
  move by at most 3.1e-4 relative, uncertified ones not at all), and stops
  its local solve at 1e-6 `cvm_weight_tol` within [1e-10, 1e-8] (certified
  weights move by at most 3e-9; an uncertified v3 weight at omega 2.51 on
  20 sites moved by 1.5e-2, and its `inverse_nsweeps` warning no longer
  fires there, while its `cvm_maxm` warning still does).
- `"python"` Hermitian real-time evolution keeps its Krylov basis in rows
  and calls LAPACK stevd directly: <Sz_0(t)> moves by 2.3e-12, TD spectra
  by up to 5e-9 on a peak of 8.7e-2; on a scipy older than 1.18 the
  tridiagonal solve moves at rounding level.
- New errors, each before any solve: `get_dynamical_correlator` with
  delta <= 0 on every submode of DMRG and ED, also at T>0 (TD and TDZ
  divided by zero, ED KPM overflowed, and EX, ROOTN, SECTOR and the ED
  submodes ED, EX, ROOTN, CVM and INV returned a curve); an unknown
  `kpm_extrapolate_mode` (ValueError naming "plain", "1/n", "power");
  `applyoperator()` with an unknown keyword (TypeError); ED
  `get_excited`/`get_excited_states` with n above the dimension of the
  space or of the sector (ValueError; the answer was cut); `thermal_vev_ex`
  with a mode other than "ED". `vev(op, wf=<ED state>)` on a DMRG chain
  returns the ED value (it raised AttributeError), and `get_gs_degeneracy`
  and `get_gs_manifold` stop at the dimension of the space.
- With `kpm_extrapolate=True` the ED KPM curve is extrapolated as on DMRG
  (ED ignored the flag and returned the plain curve), and both routes check
  the mode and the statsmodels import before any solve.
- The cost fields of the `CVM_explicit` info (`matvecs`, `solves`,
  `solves_at_cap`, `seconds`) count a warm solve that was redone cold: on
  an 8-site Heisenberg chain at `cvm_maxm=8`, delta 0.2, the matvecs at
  omega=0.55 go from 268 to 536 on `"python"` and v3. The spectrum and
  the certificate do not change.
- New errors: `summps` with an unknown keyword (TypeError);
  `get_excited_states` on DMRG in a conserved sector with n above the
  dimension of the sector (ValueError); METTS with a basis name that some
  sites do not carry (ValueError before any evolution; v3 raised
  RuntimeError mid-sampling). The reuse of an unconverged NH-DMRG state
  warns (RuntimeWarning) instead of printing.
- The finite-T ED sums take n= as a cap again (above the space it is the
  whole sum), a zero state raises ValueError in `get_magnetization`,
  `get_density` and `get_correlator` (it returned NaN), and CBE on a real
  H no longer drops the imaginary part of its expansion directions.
- `submode="CVMimag"` also solves 20 points at Im z = 20 delta
  (`cvm.CHECK_HEIGHT`) and continues through both grids; the distance
  between that curve and the returned one is `info["bias"]`, warned above
  0.1 of the peak together with the leave-one-out spread. The returned
  curve does not change (bit for bit on `"python"`). Curves that were
  silent now warn: on an 8-site Heisenberg chain at delta=0.1, 7 of 8 runs
  0.21 to 0.28 off ED were silent and all warn now. The solves per call
  double and the call takes 1.9 to 3.2 times as long.
- METTS also refuses a collapse basis that commutes with a symmetry H
  keeps with a weight of its own on each site (a single-site Sz_0, a Z2 x
  Z2 of products of Sz): a spin coupled to a transverse-field Ising chain
  by Sz_0 Sz_1 returned <2Sz_0> = +-1 at stderr 0 for an exact 0 with
  `basis_ops=("Sz",)`, and the Ising chain with Sx Sx Sx triples returned
  <4Sz_1 Sz_2> = +-1 for -0.4621, with <H> off by 0.39 to 1.11.
- ED of a real Hamiltonian runs in real arithmetic: the deflated ARPACK
  solve (`algebra._deflated_lowest_hermitian`), the dense branch of
  `lowest_eigenvalues` and `get_diagonalized_hamiltonian`. The levels agree
  with the complex route to about 1e-13, the ground state of a real H has
  an exactly zero imaginary part, and inside a degenerate level the member
  returned may differ (ARPACK already picked it at random); sums over whole
  levels do not see it (5e-15). The thermal Lehmann sum takes its kernel in
  closed form (8e-15 relative), and an ED state times a MultiOperator is
  applied term by term outside a sector (1e-15). The common ED calls are
  1.4 to 3.5 times faster; the differences from master sit inside master's
  own run-to-run spread (up to 2.5e-14 on KPM).
- The Python layer around v3 makes no number move: the session receives the
  same calls with the same arguments (a digest of every call on nine
  scripts). Importing a chain no longer imports jax, numba,
  scipy.signal, scipy.interpolate or scipy.integrate (0.75 s to 0.2 s),
  and the Hermiticity proof of a 15000-term H takes 0.12 s against 0.32
  s. One behaviour changed: importing dmrgpy no longer switches an
  installed jax to 64 bit; `kernels.USE_JAX=True` or
  `backend.set_backend("jax")` does.
- The density-matrix apply and MPS sum of `"python"` run on plain arrays in
  a fixed layout, the KPM Chebyshev step skips the environment of the
  apply output and reads <a|a> off its center, `eigh_truncate` calls
  scipy's `evd` driver on the host, and an autocorrelator builds and
  applies its operator once. The states agree with the old kernels to
  1e-14; a KPM correlator moves by 2e-10 to 9e-10 of mu0 at 60 sites and
  maxm 128, and by 3.5e-5 to 1.5e-4 of mu0 at 30 sites and kpmmaxm 64,
  where a cut falls inside a degenerate Schmidt pair (two ground-state
  seeds of the old code differ by 1.3e-4 there). The other callers of the
  apply and the sum (`applyoperator`, CVM, NH-KPM, the MPO-Taylor
  evolution, GSE, NH-DMRG) move at the same rounding or truncation level.
  The KPM correlator is 1.37 times faster at 30 sites.
- Excited states on `"python"` stop their sweeps once a sweep no longer
  moves any local eigenvalue by more than 1e-12 of the bandwidth, for two
  pairs of sweeps (`EXCITED_STOP_TOL`), and a state still moving by more
  than 1e-9 at the end of the schedule sweeps on, at most `nsweeps` more.
  So `nsweeps` is the usual length of a solve, no longer its exact length;
  `EXCITED_STOP_TOL = None` gives the full schedule. The levels move by at
  most 5e-12 on 20- and 40-site chains, except the triplet of the 40-site
  Heisenberg chain at maxm 64, whose members truncation splits by 1.2e-8 to
  1.8e-8 in one run: a level moves by up to 8.3e-9 there. About 2 times
  faster.
- `CVMimag` reads the truncation certificate of its inputs, by the rule of
  `CVM_explicit`, and warns naming `cvm_maxm` above `cvm_weight_tol`: a
  10-site XXZ chain at `cvm_maxm=4` was 0.23 of the peak off ED and silent.
  An `es` of zero width raises before the ground state (it returned NaN
  with certificates of 0), a non-finite curve reads NaN in both
  certificates, and a `cvm_weight_tol` of 0 or below raises.
- Two-site TDVP of `"python"` reuses its environments between half-sweeps
  and steps (bit for bit), and a Hermitian step splits by the thin SVD
  with no Gram attempt: <Sz> moves by 1.4e-13 on a Neel quench at 30 sites,
  a TD spectrum by up to 1.6e-9; non-Hermitian sweeps are unchanged.
- The energy variance behind the warning "this excited state may not have
  converged" (`get_excited_states`, penalty and state-averaged, v2, v3 and
  `"python"`) is the exact <(H-<H>)^2> of each state. The session applied
  H to the state truncated to maxm, which cut the residual (H-E)|psi>, so
  the variance read 2e-3 to 4e-2 of the true one on 12 to 30 sites; the
  warning can now fire where it did not. Energies and states do not move,
  and `gs_energy_fluctuation`, which was exact, does not either.
- `get_gs_degeneracy` counts the levels within a window relative to the
  energy scale per site and to the accuracy of the levels (`tol=1e-3`,
  `nmax=32`; `delta=` raises TypeError): the XX chain gives 1 at 12 sites
  (1.2422 before) and 16 sites (1.9689), 2.7952 at 24 sites on DMRG becomes
  1, the 4-site non-reciprocal pair 2.0102 becomes 2.0000, the 6-site
  transverse Ising chain 2.0 becomes 1.0005 (its splitting is 1.7e-3).
- `kpmmaxm` follows maxm, with a floor of 50, and the accelerated KPM
  recursion warns naming `kpmmaxm` when the doubling identity of its
  moments fails above 1e-3 of mu_0. Spectra move only where maxm > 50: on
  the XX chain at 24 sites and maxm=128 the peak of <Sz_c Sz_c> at
  delta=0.1 goes from 0.212866 to 0.214129.
- `get_magnetization`, `get_onsite_pairing` and the density readers in a
  conserved sector return exact zeros for the components that change a
  conserved charge, instead of raising.
- The start of a sector solve on `"python"` draws half of its product
  states uniformly from the sector and keeps half as permutations of one
  plan: `get_excited(n=3)` of `ysr.kondo_chain(3, J=0.6)` at Nf=4, Sz=0 was
  [-1.66255, 1.774427, 2.487214] and is [-1.66255, -1.393188, -0.907766],
  equal to ED. Its seed comes from numpy's global stream at the first
  sector start of a chain. On v3 the seed base is new for every session
  and the product states have random coefficients; before, every v3
  session drew the same start. The v3 start still has no singly occupied
  site at even Nf, so a native Hubbard chain in a field (n=4, Nf=4,
  B=0.5) stays 0.02 to 0.46 above sector ED: open.
- METTS refuses more collapse bases (`docs/audit_2026_12_06c_hole_hunt.md`):
  a basis whose names do not mix the states of a site, on an H whose moves
  there depend on other sites, raises unless the guard shows every product
  state connected; before, ("Sz",) on the 6-site PXP chain at T=0.5 gave
  <H> = -0.305, -1.956, -1.903 by seed on `"python"` and 0.600, -0.795,
  -1.884 on v3 for an exact -1.6748. A basis connected only through
  conditional moves raises too, naming a basis that mixes the sites and
  `mode="ED"`; it ran with a warning before, and the East chain with
  ("Sz",) at T=0.5 kept <Sz_4> = -0.5 at stderr 0 over 60 samples for an
  exact -0.131. The guard now refuses 3.1% of the connected spin cases of
  its fuzz (0.8% before), and more on boson and clock sites with diagonal
  names only. The projector names of a Z3 or Z4
  clock chain raise (they gave <Prod Tau + h.c.> = 2 or -1 at stderr 0 for
  0.2910). No accepted number changes; a term on a large support no longer
  sends the guard to the random witness (0.08 s against 15.7 s at 20
  all-pairs spins).
- The excited-state check takes its reference variance as the ground-state
  variance floored at 1e-12 S^2, S the energy scale of H, instead of an
  absolute 1e-8, so its verdict no longer depends on the units of H; v3's
  `Chain::energy_fluctuation` computes the exact <HH> - 2E<H> + E^2 itself.
  On v3 XXZ in a field on 12 sites, penalty states that mixed two levels
  are now flagged at H scaled by 1e-3 and 1, where the old floor missed
  them. No variance value moves.
- The boson sites define the quadratures `X` = A + Adag and
  `P` = i(Adag - A) on v3, `"python"`, `julia_live` and ED (`bc.X`, `bc.P`).
  METTS with `basis_ops=("N","X")` runs on a boson chain with a pair term,
  which was refused for every basis: on the 3-site Bose-Hubbard chain with
  0.4(AA + Adag Adag) at T=0.5 it gives <H> between -3.771 and -3.749 over
  three seeds on `"python"` and v3, at error 0.010, for an exact -3.7575.
  No existing number moves.
- `get_excited_states` on DMRG also warns on any state, the ground state
  included, whose energy variance is above 1e-10 S^2, naming maxm and
  nsweeps; the warning also reaches `get_gap`, `get_gs_degeneracy`, the
  SECTOR correlators, fidelity and the effective Hamiltonian. No number
  changes. The default maxm=30 in 15 sweeps warns from about 24 sites on
  (Heisenberg, t-V, XXZ), where its energies are off by up to 1.5e-6 of S
  at 100 sites.
- The default `maxm` of a chain is 64 (it was 30), the author's pick of
  2026-12-06, since the excited-state bound showed the old default
  unconverged from about 24 sites on. Every default DMRG result moves by
  its truncation error, and a default solve costs about 2 to 4 times more.
  `kpmmaxm=None` is now `maxm` exactly, with no floor of 50: at the new
  default a KPM autocorrelator on 24 to 40 sites is 0.2 to 2.2% off the
  converged peak and warns above 0.5%; a script that sets `maxm` below 50
  gets fewer KPM bonds than before (2.5 to 18% off at `maxm=30` on 24 to
  40 sites, warned on v3 and `"python"`, silent on julia_live, v2, the
  non-Hermitian KPM, cross correlators and `kpm_energy_truncate`); set
  `kpmmaxm` to keep the old numbers.
- `get_gs_manifold(tol=)` is relative, with the window of
  `get_gs_degeneracy` (default 1e-3, `nmax=32`): on 6 sites with H scaled
  by 1e-3 it gave 27/12/20 states for the ferromagnet/XX/Ising chain and
  gives 7/1/2; `get_full_SS_correlator` follows it, and `get_fidelity`
  keeps `delta` as an energy.
- Hermitian TDVP steps on `"python"` take the in-place matvec: <Sz> of a
  Neel quench moves by 8e-15 at 30 sites, a TD spectrum by 3.3e-9 of its
  peak; 1.05x to 1.10x faster; the Lindbladian is unchanged bit for bit.
- The exact MPS sum of `"python"` with a cutoff or a maxdim
  (`sum_many(method="exact")`, `sum_mps_weighted(method="exact")`,
  `nhlevels._combine`) moves every input to center 1 before its sweep.
  The cancellation [b, a] with [1/eps, -1/eps] at eps=1e-6 on 8 sites is
  about 2e-8 off on every seed and both apply kernels, where it was 4e-9
  to 1.1e-4 depending on the gauge of b; at eps=1e-8 it is 1.7e-6 (5.9e-7
  before on the seeds that worked). Other swept exact sums move at
  rounding.

## The 2026-12-10 start of a v3 sector solve

A fresh ground-state solve in a conserved sector on `itensor_version=3`
starts from another state and runs another schedule, so every v3 sector
number moves by its solver noise, and some move by much more. Half of the
product states of the start are now drawn from all product states of the
sector, as on `"python"`, and there are up to 48 of them where there were
16. The solve runs at the full `maxm` from its first sweep, without the
bond-dimension ramp, as excited states always did.

- A native Hubbard chain at even Nf in a field: at n=4, Nf=4, B=0.5 and
  U=1, 2, 4 the v3 ground state was 0.021, 0.211 and 0.460 above sector
  ED, at 2Sz=0, with no warning; at U=3, B=0.7 it was -2.3474265216 for
  -3.1005432961. It is now at ED (U=2, 3, 4: within 4e-15 in 18 of 18
  draws each; U=1: at 2Sz=-2 and within 1e-8 at 30 sweeps, up to 1.4e-6
  off and warned at 12). `get_charge_gap` there gave 1.6293925329 for
  2.3825093073 and now gives the ED gap.
- At n=6, Nf=5, U=2, B=1 every draw sat 3.3e-4 above ED at 2Sz=-3 with no
  warning. Now most draws converge to 2Sz=-5, and 8 of 26 were still more
  than 2e-5 off after 20 sweeps, each with a convergence warning.
- A fresh v3 sector solve costs more: 39 to 41 s against 27 s for a
  Hubbard chain of 20 sites at Nf=20, `maxm=128`, `nsweeps=12`, on one
  core. A warm start and every solve outside a sector keep the ramp.

## The 2026-12-10 hole hunt, the Kondo fixes

- `ysr.get_stm_spectrum` on ED after `set_gs()` and then `restart()` or
  `set_hamiltonian()` averages over a degenerate ground level on its
  first call, as on every later call. On two spins on a metal
  (`spin_chain_on_metal(3, 2, site=[0, 2], Js=0.5, JK=2, Delta=0.3,
  Upen=6)`) that first call was 0.26 to 0.33 of the peak off the average.
- `get_kondo_screening` returns zero Schmidt coefficients and a zero `rho`,
  with a warning, when H conserves the charge of the impurity orbitals and
  the state holds a number of electrons there other than one. On
  `kondo_chain(4, S="1")` the Schmidt values were [0.593, 0.512, 0.464,
  0.413] on ED and [1.088, 0.300, 0, 0] on v3, normalized from a trace of
  rounding noise; on `anderson_chain(3, ed=-3, tD=0)` they were [0.93,
  0.37]. All are now zeros. `M_imp` and `M_n` do not change.
- `get_kondo_cloud` with the default `imp` on a chain whose impurity has
  several sites and one channel (`kondo_chain` with S > 1/2,
  `spin_chain_on_metal`) measures the summed impurity spin. On
  `kondo_chain(5, J=0.4, Lambda=2, S="1", B=0.05)` with `connected=True`,
  `mu` goes from 0.1009 to 0.1779, `Sigma(L-1)` from 0.119 to 0, `xi`
  from NaN to 5 and `nd` from 1 to 2. On `spin_chain_on_metal(2, 5,
  JK=0.4, Js=0.3, Lambda=2, B=0.05)` the connected `Sigma(L-1)` goes from
  0.94 to 0 and `xi` from NaN to 5. `imp=0` gives the old numbers, and
  with `connected=True` it now warns. A one-site impurity and the
  two-level `anderson_chain` do not change.
- `leading_log_dIdV(e_cut=)` and `get_kondo_spectrum(order="LL", e_cut=)`
  check the cut at second order in Jrho_s too, and `info` gains
  `cut_error_second_order`. `cut_error` is now the growth of the coupling
  times the larger of the first- and second-order errors. The returned
  dI/dV does not change. On an S=2 adatom (D Sz^2 + B Sz, cut at 2 meV,
  omega0 = 20 meV, Jrho_s = -0.05) `cut_error` goes from 0 to about 0.09
  for a true error of 0.072 of the peak, and the call now warns. Where
  the first order dominates, as on the 6-spin chain of the tests,
  `cut_error` does not move.

## The 2026-12-10 hole hunt (`docs/audit_2026_12_10_hole_hunt.md`)

- On `itensor_version=3` the energy variance of the states of
  `get_excited_states` (`excited_variances`, the excited-state warnings
  and the accuracy of the levels in `get_gs_degeneracy` and
  `get_gs_manifold`) is measured on H without its constant when H, a
  MultiOperator, has one. The session's <H H> - 2E<H> + E^2 has a
  roundoff of order eps E^2: on an 8-site Heisenberg chain with a
  constant C = 1e4 (C/S = 470) converged states read 1.3e-10 to 2e-10
  of S^2 and warned "not converged; raise maxm", and 8.4e-9 to 1.7e-8 at
  C = 1e5. They read 8e-18 S^2 or less now, the value at C = 0, with no
  warning. No energy changes, and nothing changes at C = 0. An H set as
  an MPO keeps the old number.
- On `itensor_version="python"` the Davidson stop of the DMRG local
  solves (ground state and penalized excited states) is relative to the
  scale of H without its constant. It was relative to max(|theta|,
  max|diag H_eff|), which both carry the constant C, so a large C
  loosened it: on an 8-site Heisenberg chain with C = 1e5 (C/S = 4700)
  the excited levels were 6e-9 to 1e-8 of S off ED, at any maxm and
  nsweeps, with warnings that named maxm; they are 2e-11 of S off now,
  and at C = 1e4 3.6e-13 against 1.8e-10. Only a solve with a constant
  in H moves; at C = 0 the energies and states are the same bit for bit.

- MPS arithmetic truncates at the chain's `maxm` and `cutoff` at the
  time of the call. `wf1 + wf2`, `toMPO(op)*wf`, the MPO sum
  `toMPO(a) + toMPO(b)`, the MPO product and `exponential()` on DMRG
  truncated at the values last sent to the session. On a fresh v3 chain
  that was 30, the session's own default, which is now 64 as the chain's.
  On the 12-site Heisenberg chain with a random state, <wf|H(H wf)>
  through `toMPO` was 1.8515 against the exact 1.9945 on a fresh v3
  chain (7.2% low), and after a call at `maxm=8` on a chain set back to
  64 it was 0.5546 on v3 (72% low) and 1.0585 against 2.0996 on
  `"python"` (50% low); now all three agree with the MPO bracket to
  1e-15. A loaded state of bond 64 summed with itself on a fresh v3 chain
  lost 1.2% of its norm squared; now 1e-15. After a `CVM` call with
  `cvm_maxm` below `maxm`, the session goes back to `maxm`.
  `cvm_correction_vector()` called directly without `b=` now solves at
  `cvm_maxm`, as its docstring says, where it ran at `maxm` after its own
  `B|GS>`; with the default `cvm_maxm=None` nothing changes.
  `random_mps()` draws a state of bond dimension `maxm` at the call; on a
  fresh v3 chain it was 30, and after a call at another `maxm` it was
  that value on both backends.
- `get_distribution` and `get_distribution_moments` on DMRG truncate the
  Chebyshev vectors at `kpmmaxm`, which follows `maxm` by default, and
  warn naming `kpmmaxm` when the doubling check or the first two moments
  show the truncation. At the default `kpmmaxm=None` the numbers do not
  change. With `kpmmaxm` set they do: on the 12-site critical Ising chain
  with X the total Sz, `maxm=8, kpmmaxm=64` gave the moments of `maxm=8`
  (0.10 of mu_0 off the exact ones, 7.6% of the peak) and now gives the
  exact ones to 3e-7. At `maxm=8` the same 7.6% now warns.
- Every KPM correlator on v3 and `"python"` also checks its first two
  moments against the exact ones and warns naming `kpmmaxm`. The numbers
  do not change. On 10-site XX and Heisenberg chains at `kpmmaxm` 2 and
  3, v3 returned a spectrum 1.5 to 1.95 of its peak off ED with no
  warning; it warns now.

- METTS (`metts_vev`, `metts_dynamical_correlator`) on v3 and `"python"`
  takes a global subspace expansion (Krylov order 3, cutoff 1e-8) before
  each of the first two imaginary-time steps of every sample, when a term of H acts
  on sites further apart than two neighbours (`mettsvev.expansion_order`).
  Each sample starts from a product state, and the two-site update of
  TDVP, or of the implicit route, cannot open a bond that only such a
  term crosses, so the samples stayed close to product states. Measured
  with the METTS Markov chain built exactly from the library's own
  evolution of every product state, at T=1 with the default basis, the
  bias of <H> against thermal ED went:
  - spin-1/2 star S0.S2 + S2.S3 + 0.8 Sx1 Sx2 + 0.4 sum Sx, 4 sites:
    +0.1152 (20.7%) to 0.0000 with TDVP, +0.1121 to +0.0015 on the
    implicit route;
  - the same star with spin 1: +0.5034 on v3 and +0.5053 on `"python"`
    (18.7%) to 0.0000 with TDVP,
    +0.4872 to -0.0002 on the implicit route;
  - Heisenberg ring with 0.4 sum Sx: +0.0129 (1.4%) at 4 sites and
    +0.0231 (1.8%) at 6 sites to 0.0000 with TDVP;
  - the spin-1 star with a Heisenberg link 0.8 S1.S2: +0.0496 to 0.0000
    (TDVP), +0.0165 to -0.0016 (implicit, -0.0015 its own error on the
    open chain).
  The METTS averages on such chains move by these biases, within their
  statistical error otherwise. A chain with only one-site and
  nearest-neighbour terms takes no expansion, and its numbers are those
  of before bit for bit at a fixed seed (the open chain keeps its error
  of 2e-5 with TDVP and 1.5e-4 on the implicit route at 4 sites).
  julia_live is unchanged and still biased.
  A sample at T=1 and the default maxm=64 costs more where the
  expansion is taken, part of it the TDVP of the more entangled state:
  on v3 0.20 to 0.27 s (20 sites) and 0.40 to 0.58 s (40) on the ring,
  0.23 to 0.26 s and 0.53 to 0.60 s on J1-J2; on `"python"` 0.54 to
  0.70 s and 1.10 to 1.46 s on the ring, 0.60 to 0.68 s and 1.32 to
  1.52 s on J1-J2, of which the second expansion is 0.04 to 0.17 s.
  Forced on the open chain it added 11 to 18%.

- The global subspace expansion (`tevol_method="TDVP_GSE"`, CLIK-MPS and
  the METTS expansion, on v3 and `"python"`) returns the state it was
  given, through exact isometries. Its new directions are eigenvectors
  of the companions' density matrix after the projection out of the
  state's own basis, truncated relative to the trace of that projected
  matrix. Near an eigenstate the matrix is rounding noise, so it kept
  directions of noise that were not orthogonal to the old basis: one
  expansion of a converged ground state changed it by up to 1-F = 0.12
  (8 sites of spin 1/2) and 0.1 (6 sites of spin 1), with A A^dagger up
  to 0.6 off the identity and bonds of 24 where the first bond holds 2.
  Now no eigenvalue at or below 100 eps of the norm of the unprojected
  matrix is kept, the new block is projected out twice, and an expansion
  with 1-F above 1e-12 or a tensor off an isometry is skipped with an
  `ExpansionWarning`. The cutoff itself is unchanged. Measured on the
  Heisenberg chain with 0.3 sum Sx + 0.1 sum (i+1) Sz, 30 steps of
  dt=0.05, max |<O(t)> - ED| of O = Sz_0 + Sx_(n-1) + Sz_(n/2), before
  and after, on one Triton node:
  - the ground state under its own H at the library defaults (only
    `tevol_method="TDVP_GSE"` set), 8 random starts in each of two runs:
    6 sites of spin 1 on v3 1e-7 to 1.2e-1 (4 or 5 of 8 above 1e-2) to
    1.0e-10 to 1.7e-10, on `"python"` 2.2e-8 to 1.6e-7 to 1.7e-11 to
    2.3e-11; 8 sites of spin 1/2 2.8e-6 to 9.9e-5 (v3) and 1.6e-6 to
    6.1e-5 (`"python"`) to 3.3e-10 and 1.8e-10, the level of plain TDVP
    (1.4e-10 and 1.8e-10);
  - the same at `tdvp_gse_cutoff` 1e-14 to 1e-8, and after a weak quench
    hx 0.3 to 0.301: up to 0.2 (v3) and 0.19 (`"python"`) to at most
    1.8e-9, the error of plain TDVP on the same chain;
  - a quench hx 0.3 to 1.0, where nothing is near an eigenstate: on
    6 sites of spin 1 at 1e-14 4.7e-2 (v3) and 4.0e-2 (`"python"`) to
    1.8e-10 and 3.4e-11; the other cells at maxm=64 were 1.4e-10 to
    5.5e-9 before and are 3.4e-11 to 1.8e-10 after, and those
    at maxm=6 stay at the error of the truncation (5.4e-4 to 2.3e-3);
  - in the sector Sz=0 on v3 (Heisenberg with a gradient field): from
    the ground state at the default cutoff 1.2e-5 and 1.8e-5 (8 sites of
    spin 1/2, 6 of spin 1) to 1.3e-13 and 2.0e-12, a quench of the
    gradient to 0.15 at 1e-14 1.9e-2 and 1.9e-1 to 1.9e-9 and 5.3e-10.
  A METTS sample of a Heisenberg ring of 6 sites of spin 1/2 or 5 of
  spin 1 with 0.4 sum Sx + 1e-4 Sz_0, started polarized along x (a
  collapse in the Sx basis), was 1-F = 0.14 to 1.0 off exp(-H/2T)|p> at
  T = 1 and 0.3 on both backends; it is 1.6e-9 at most now. With
  1e-2 Sz_0 on spin 1, v3 was 0.91 off at T = 1 and is 3.6e-10 now; at
  T = 0.3 that chain was 1.0 off on `"python"` and is 2.1e-3 off on
  both backends now, as v3 was before. That residual is not from the
  noise of the expansion and was not traced further. The METTS averages
  of such chains move by what the samples move. On the CLIK-MPS checks
  of the tests (3-site seeded Bose-Hubbard, 4-site driven XXZ) v3 does
  not move, and `"python"` moves at 4e-9 in lambda_1 of the
  Bose-Hubbard chain (|lambda_1 - ED| 4.40e-7 to 4.45e-7). The 5-site
  check of the CLIK-MPS paper (`docs/clik_mps_repro/night_2026_10_30/bh5.py
  64 20 0.5 0.2`, `"python"`) gives the same eight eigenvalues to five
  digits, lambda_1 = -0.84144+0.81401i, 7e-4 off ED as recorded. A healthy
  TDVP_GSE quench moves at the truncation level: a staggered-field
  quench of the 30-site Heisenberg chain at maxm=48 moves <Sz> after
  8 steps by 2.4e-10 on v3 and 2.5e-10 on `"python"`. One expansion of
  order 3 of its ground state takes 0.21 s against 0.175 s on v3 and
  0.477 s against 0.467 s on `"python"`; the quench of 8 steps 4.81 s
  against 4.49 s on v3, about the spread between runs, and
  4.15 s against 4.13 s on `"python"`.
- On `itensor_version="python"` a ground-state solve in a conserved
  sector (`gs_energy`, `gs_energy_generalized`) that ends a little
  outside its sector is projected into it and returned, where it raised
  "the converged state is not in the requested sector". The leak comes
  from the truncation of the dense split. It hit the seed solve of
  `nrgmps.head_state` at maxm 16 in 3 of 200 draws (<(Q-q)^2> 1.2e-6 to
  1.9e-6) and an 80-site Heisenberg chain at maxm 4 and one sweep in 2
  of 20 (1.1e-5 and 4.5e-5); none raises now, and the returned states
  are in the sector to 1e-14 to 3e-13, the rounding of the probe. A
  solve that passed before returns the same numbers, since the same
  projection already ran after the check. A leak above what the
  truncation of the last sweep explains warns, and a state with more
  than half of its weight outside the sector still raises.

- The circuit of a Gaussian basis (`get_gaussian_basis`, `natural_basis`,
  `anderson_chain(basis="gaussian")`) and of `get_gaussian_state` takes
  the empty mode when a block has an occupation at 0 and one at 1 to
  roundoff (`gaussianmpstk.circuit.pick_occupation`). This happens on
  every bipartite chain at half filling, the particle-hole symmetric
  Anderson and Wilson chains included. The old pick was the smaller of
  two roundoff errors, so it depended on the LAPACK build: V was 1.24 off
  between Triton and the workstation on the 8-site chain of
  `test_gaussian_basis_anderson.py`, and its natural basis at U=0 was not
  the basis on Triton. On the workstation V changes in 24 of the 56 bases
  that the Gaussian tests build, and the circuit of `get_gaussian_state`
  in 5 of 12. What changes on any solver is what is written in the new
  modes: V, the order of `GaussianBasis.occupations`, the coefficients of
  the rotated Hamiltonian and a correlation matrix measured on the rotated
  chain. Both circuits are exact and V is unitary, so on ED the spectrum
  and every quantity taken back to the original modes do not move. DMRG
  in the Gaussian basis moves at the truncation level: on
  the Anderson chain of
  `test_natural_basis_of_a_dmrg_state_drops_the_spin_mixing` (v3,
  maxm=16) the energy moves by 3.3e-6 (1.4e-8 between two runs) and that
  of its natural basis by 1.9e-6; on the deep Wilson chain of
  `test_deep_wilson_chain_screening_on_dmrg` at maxm=32 and 64 the change
  is inside the spread between runs. The measurements in the `gaussianbasis.py` docstring
  (`docs/gaussian_basis_comparison/README.md`) were taken with the old
  pick and were not redone.

## The 2026-12-10 thermal convolution of `nrgspectral.thermal_didv`

`thermal_didv` now broadens the poles once, on one grid of 64 points per T
shared by every bias, and sums the Fermi kernel of each bias over that
grid. Before, it broadened the poles again for every bias on a grid of 16
points per T around it. The result is the same integral with a finer
step. On the poles of a cluster impurity it moves dI/dV by 2e-8 to 1e-7 of
the maximum, for b from 0.6 to 0.05. `stm_spectrum` of a Kondo spin at
T > 0 (JK = 0.2, b = 0.4) moves by 3e-6 at T = 3.5e-4 and 9e-5 at
T = 3.5e-3, relative. A bias grid of 0.1 meV over 100 meV at 4.5 K went
from 71 s to 1.7 s per twist and operator.

`fermion_impurity_shell` with `window=None` now warns when the cut is set
by a ceiling or a floor of what was stored (a sector held only up to some
energy, or electron numbers outside the stored ones). The states it keeps
are unchanged.
`impurity_didv` returns `info["share"]`, the smallest share of the sum
rule of the operators held by the shell over the twists, and warns below
`SHARE_TOL` = 0.99. Its curves are unchanged.

## The 2026-12-11 storage of the NRG shells

`nrgspectral.spectral_poles` keeps of every shell but the last only what
the backward pass reads (`store="lean"`, the default; README section 6a of
`docs/new_methods/impurity_cluster_nrg/`). The Lehmann sum is the same,
with its terms summed in another order, so the poles of every route on top
of it (`chain_poles`, `stm_spectrum`, `impurity_poles`, `impurity_didv`,
the NRG tail of `nrgmps`) move at roundoff, at T = 0 and T > 0. On
clusters of four orbitals the weights moved by less than 6e-17 and the
broadened curves by 6e-16 of their peak, and on a cluster of six
orbitals at keep 1500 and 3000 by 1.1e-15 of the largest weight and of
the peak. The pole positions and the mesh are unchanged.
`store="full"` gives the old route.

## The 2026-12-11 fresh sector solve on `"python"` at full `maxm`

A fresh ground-state solve in a conserved sector on `itensor_version="python"`
now runs at the full `maxm` from its first sweep, without the bond-dimension
ramp, as on v3. A warm start and every solve outside a sector keep the ramp.
Every fresh `"python"` sector ground state moves by its solver noise, and
some move by much more. Measured on Triton against ED in the sector, on the
same draws of the start.

- `ysr.kondo_chain(5, J=0.6, Delta=0.1)` at Sz=0 (maxm 60, 15 sweeps):
  8 of 400 draws were +3.27 above ED with the impurity empty, converged and
  with no warning. All 400 are now at ED. The 392 others did not move
  (within 1e-12).
- The Kondo scan of 2026-12-06 (n 2 to 6, J 0.3/0.6/1.2, Delta 0/0.1,
  2Sz 0/1/2, maxm 60, 15 sweeps, ten draws a point): 11 of 900 missed ED
  by more than 1e-6 of the energy scale, none warned. Now 0 of 900. Of the
  889 others, 14 moved by more than 1e-10, at most by 4.8e-7. Ten of them
  are the slowly converging point n=4, J=0.3, Delta=0.1, 2Sz=2, where the
  sweep check warns on both schedules in most draws.
- The surrogate dimer of `test_ysr_parity.py` through
  `paritystate._solve_sector` (maxm 64, 20 sweeps, both sectors): 16 of
  400 solves stopped in a wrong S^z split (3.4e-3, 0.118 or 0.235 above
  ED), none warned. Now 3 of 400 (3.4e-3 above ED, draws that were right
  before), still with no warning.
- A fresh Heisenberg or Hubbard solve in a sector costs 1.7x to 1.9x more
  (Heisenberg at Sz=0, maxm 64, 15 sweeps: 2.5 s to 4.6 s at 20 sites,
  18.8 s to 32.6 s at 60, 33.7 s to 56.5 s at 100; Hubbard U=4 at half
  filling and Sz=0: 34.2 s to 58.7 s at 20 sites, 135.6 s to 253.7 s at
  60). Their energies move by the solver noise: -9.6e-11 at 60 Heisenberg
  sites and -2.3e-9 at 100, and on the Hubbard chain, where maxm 64 and 15
  sweeps are not converged, +1.6e-7 at 20 sites and +1.6e-6 at 60 (higher
  than with the ramp). At 60 sites the sweep check now warns (the last
  sweep moved the energy by 1.9e-6), where under the ramp it did not.

`paritystate._solve_sector` (`parity_ground_state`) now checks that a single
impurity spin holds one electron, as it did for several. A solve that ends
with the impurity empty or doubly occupied raises a RuntimeError there
instead of returning the energy of the wrong charge.

## The 2026-12-11 whole cluster in the start shell of the cluster NRG

`nrgspectral.impurity_poles` and `impurity_didv` keep the whole cluster
in the start shell by default (`keep0=None`, the author's pick of
2026-12-11). Before, the cluster was cut by `keep` like every later
shell, and a cluster state above that cut never hybridized. Every result
of a cluster with more states than `keep` moves: the curves are closer
to the converged ones, since only the later shells are cut now, and the
first shell is up to four times the cluster. `start_cut` reports nothing
dropped by default. `keep0="keep"` gives the old numbers. Results of
clusters that fit in `keep` do not move. `spectral_poles` and `iterate`,
the routes under the spin heads of `nrgmps`, keep their default.

## The 2026-12-11 SU(2) closure of the hand-over basis of the cluster NRG

`nrgclustermps` closes the hand-over basis of a head of spin S >= 1
under SU(2) by default (`su2="auto"`, the author's pick of 2026-12-11).
The head is solved at 2Sz = Nf mod 2, so a triplet is found as |1, 0>.
The joined and the enriched basis now also hold the left bases of the
other members of the multiplet, (S^+)^k|GS> and their flip images. The
same holds for every state of S >= 1 that joins the basis: the scan
states at T > 0 and a state passed in `states`. Every result of
`cluster_poles`, `cluster_didv`, `head_tail_poles` and `tail_poles` whose
head or joined state has S >= 1 moves, since its hand-over basis is
larger. Measured on the dimer of the tests on 4 Wilson sites (maxm 64,
hand-over at k0 = 1, both backends), where the lowest level of Nf = 6 is
a triplet:

- The joined basis of the doublet head with the Nf = 6 state, at T = 0:
  48 states before, 80 now. The 32 new states are the left bases of
  |1, 1> and |1, -1>, 16 each, and the basis is the one built by hand
  from the ground state of the sector (6, 2), label by label. The share
  of the sum rule of the tip in the tail went from 0.1448 to 0.3160, and
  the largest distance of the curve to the exact route from 0.856 to
  0.745 of its peak. Both bases are far too small for the curve; the
  numbers only say which way it moves.
- The joined basis at T = 0.03, with the scan states of Nf = 6 and 7:
  80 states before, 112 now. The share of the sum rule went from 0.5388
  to 0.5715. The curve did not move: its distance to the exact route is
  0.2662 before and 0.2660 now below half the hand-over scale, and
  0.5584 and 0.5585 over the whole range.
- The enriched basis at T = 0.03 keeps its 240 states, since it already
  holds the members. Its distance to the exact route is 8.26e-3 before
  and 8.27e-3 now.

A head and joined states of S <= 1/2 give the same basis bit for bit, at
any truncation, and the plain basis does not change. `su2=False` gives
the old numbers. Each result keeps `su2`: the measured <S^2>, S and
`mixing` of the head and of each joined state, `mixing` being the
distance of <S^2> to S(S+1) over 2S + 2, the weight of the next
multiplet. When members are built from a state with a mixing above 1e-3,
a RuntimeWarning says that they are approximate and names `maxm`.

## The 2026-12-11 real gauge of a truncated head on `"python"`

`nrgmps.Export` no longer refuses a `"python"` head state below its exact
bond dimension. The dense sector solve of `"python"` is complex, and
under truncation its sweeps do not pin the phases of the weakly weighted
directions of the state. `real_gauge` then stopped at its tolerance of
1e-4 with "the state is not real up to a phase", for some starts and not
for others: on a 6-site head at maxm 12 of 32 the residual was 6.9e-4,
1.3e-4 and 3e-9 for three starts, and 4.3e-6 and 1.7e-4 after 20 and 40
sweeps. v3 sweeps in reals and was never refused.

A residual above the tolerance is now accepted when the weight that the
real gauge removes from the state is within the truncation of its solve,
the largest discarded weight of the last sweep times the number of bonds
(`nrgmps.real_export`, `truncation_weight`). On that head the removed
weight is 2.75e-7 at most, the imaginary part of the state, against a
truncation of 1.4e-3; the real state is 2.4e-7 lower in energy and its
block charges are integers to 1e-14. The start that came out real and
the two that did not give the same hand-over (curve error 0.122 of the
peak on the plain basis for all three).

A state with a residual up to 1e-4 is exported as before, bit for bit.
A state that is not real for another reason is still refused: a complex
mixture of a degenerate level, or any state with no sweep record.
`Export` keeps `real_residual` and `real_dropped`. This covers every
route that hands a `"python"` head over: `nrgclustermps` and the
`submode="NRG"` head of `ysr.get_stm_spectrum`.

## The 2026-12-11 fused apply and block projection of TASK

The block Krylov solve of TASK (`pyitensor/task.py`, `block_krylov`)
applies H to a block of tangent vectors with the two environments summed
before they meet the MPO tensor, so each site contracts with W twice
instead of six times, and it projects a block of candidates against the
Krylov store with one matrix product per pass. The stopping rule, the
residuals, the variance and the warnings are unchanged. On a cluster
head of 17 sites at maxm 64 (tangent dimension 139263, 182 Krylov
vectors) the solve takes 44 to 46 s instead of 70 to 72 s, a factor 1.55
to 1.63. The converged Ritz values move by 4e-15 of the largest |Hq|,
the first six moments by 2e-14 and the broadened curve by 5e-12 of its
peak, so no published number moves above rounding. `FUSED_APPLY` and
`BLOCK_ORTHOGONALIZATION` in `task.py` keep the old routes for a
comparison.

## The 2026-12-11 several starts of the charge scan of the cluster head

`nrgclustermps.charge_scan`, and with it `cluster_poles` and
`cluster_didv`, solves every sector of the scan `starts` times, each from
a new random start (`starts=2` by default): once at the scan bond
dimension, as before, and once at the `maxm` of the head. The head is the
sector whose lowest solve at `maxm` is the lowest. Before, the scan at
`scan_maxm` chose the sector from one solve each, and only that sector
was solved at `maxm`.

The head of a cluster can change sector, and with it the whole curve.
The reason is that a sector solve of such a head can stop in an excited
state of its sector. On the cluster M2 of
`docs/new_methods/impurity_cluster_nrg/` (four Hubbard orbitals on 14
Wilson sites, maxm 64, 30 sweeps, Triton job 22230298) the scan gave
(16, 0) at -1.8839674, (17, 1) at -1.8801279 and (18, 0) at -1.8832578
on `"python"` and picked Nf = 16. The sector (17, 1) has -1.8874025 at
maxm 64. The scan solve of (17, 1) had stopped 7e-3 above its lowest
state, where the two other sectors are 3.4e-3 and 4.1e-3 above it. v3
gave both results in two repeats of one process, since its starts
follow a counter of the process and not the seed of numpy.

What changes for a caller:

- A head whose scan solve stopped high in the true lowest sector now gets
  that sector when its solve at `maxm` finds the lower state.
- A solve at `maxm` that ends above the scan of its sector is solved
  again, up to two more times, in every sector. Before, this was
  silent, also for the head. If it stays for the lowest sector, the
  state of the scan is returned with a warning.
- The warning on the order of the sectors reads the spread of the solves
  of a sector over their starts and names `starts`.
- Every solve is kept in `head_scan["solves"]`, with `lowest`, `spread`
  and `solved` next to the old keys. The returned `energies` are still
  those of the scan.
- At T > 0 the cost does not change: the states of the other sectors at
  `maxm`, which the hand-over basis needs there, are the second starts.
  At T = 0 a call costs two more sector solves at `maxm`.
- `starts=1` gives the old route, with the check of the head against its
  scan added.

The state that stops high is held by the truncation of the scan. On M2,
over 8 new starts of the sector (17, 1) at maxm 32, 3 stopped there on
v3 and 1 on `"python"`. It has <S^2> = 1.71, between the 3/4 of the
doublet and the 15/4 of the quartet, which is at -1.87946, so it is a
state of mixed spin. It lies one particle-hole pair of the free levels
of the Wilson sites of the head (7.4e-3) above the lowest state. At maxm
64 none of 8 starts stopped there on either backend, and a sweep at maxm
64 from such a state comes down to -1.8874026. So the solve at `maxm`
is the one that decides, and two starts are enough on this cluster.

What stays open: when every solve of a sector stops high, at the scan
and at `maxm`, nothing shows it, and a sector whose solves all agree is
taken as solved. <S^2> of a scan state is not used as a sign of a miss.
The scan states of the sectors (16, 0) and (18, 0) have <S^2> = 0.98 at
maxm 32 with the right energy, and 0.002 at maxm 64, so it would flag
two sectors of three on M2.

## The 2026-12-11 spin state of the head's charge at T > 0

At T > 0 `states="auto"` of `nrgclustermps` (and so `cluster_poles` and
`cluster_didv`) joins to the hand-over basis, besides the ground states
of the other sectors of the charge scan, the lowest state of the head's
own charge at 2Sz + 2 (`spin_states`, solved at the maxm of the head),
with the members of its multiplet from the SU(2) closure. The sectors of
the scan are (Nf, Nf mod 2) only, so before, the basis held no excited
multiplet of the same charge and a larger spin, and the tail missed the
thermal weight of such a level: on a dimer of two singly occupied
orbitals with J = 4t^2/U = 0.01 on 4 Wilson sites (a singlet head with
its triplet 9.6e-3 above), the joined curve of the bath orbital was
0.104 to 0.146 of the peak off the exact route at T = 0.0025 to 0.04,
and is 0.026 to 0.043 with it. When that level is far above T nothing
moves beyond 1e-4 of the peak (a doublet head with its quartet 0.064
above). Every T > 0 result of the route moves, by the weight of that
level, and costs one more sector solve per twist; T = 0 is unchanged.

## The 2026-12-12 charge scan that goes on past its edge

`nrgclustermps.charge_scan` no longer stops at a lowest sector on the
edge of its first span (Nf = n0 - 1 or n0 + 1): it scans the next charge
beyond that edge, with its starts, and compares again, up to
`SCAN_EXTEND` = 3 more sectors, and warns only when the lowest sector is
still at the edge. Before, it warned and returned the edge sector, which
is the wrong head when a sector further out is lower: on the bath of a
center orbital of a doped 10-orbital cluster the head was at the edge in
3 of 8 twists. On the test dimer with mu = 1.5 the head was Nf = 7 and is
Nf = 8 now. At T > 0 the states that join the hand-over basis are the
two charges next to the head, Nf - 1 and Nf + 1 (`scan_states`), which
is the author's pick of the three sectors of the scan when the head is
at n0. A head at the edge of the first span used to join Nf + 1 and
Nf + 2 and miss Nf - 1; on the test dimer (head Nf = 5) the bases at
T = 0.03 hold 48, 64 and 196 states (plain, joined, enriched) instead of
48, 80 and 240. Every result whose head was at the edge of the first
span moves: at T = 0 when a sector further out was lower, at T > 0 also
through the states joined.

## The 2026-12-12 order of the cluster orbitals on the head

`nrgclustermps.cluster_head_chain` (and so `cluster_poles` and
`cluster_didv`) still puts the orbital of largest |v_i| on the last
cluster site, next to the Wilson chain, and now orders the others by
their index or its reverse, whichever puts the orbitals that share a term
with the bath orbital nearer to it (`graph_order`); before it was always
the order of the index (now `order="index"`). A chain coupled at its
first orbital is then reversed, so its hoppings no longer cross the
whole cluster. Measured over three random starts per order at maxm 128:
on a doped 10-orbital chain with the bath on its end orbital the
truncation error of the head is 2.7e-6 to 3.3e-6 against 5.4e-5 to
7.8e-5, and the energy -1.53670 to -1.53671 against -1.53545 to -1.53634;
on 20 orbitals -3.29678 to -3.29763 against -3.28496 to -3.29107, lower
than the index order at maxm 256 (-3.28915). With the bath on an
interior orbital the two orders agree within the spread of the starts.
Every result of a cluster whose bath orbital is near its first orbital
moves, by the truncation of the head.

## The 2026-12-12 Krylov stop of TASK and the scan check of the cluster head

Four changes to the route of `nrgclustermps` (`head_tail_poles`,
`cluster_poles`, `cluster_didv`).

TASK on the head now stops on the curve it feeds. Before, it always built
`nkry` = 90 blocks per spin and nothing checked its Krylov convergence:
`task_missing` does not depend on nkry (below 1.2e-15 from nkry 10 to 90
while the curve moved by 3e-2), so its warning, which named nkry, could
not be set off by a small Krylov space. Now each spin run is checked
every 5 blocks on its poles weighted by the share the join gives TASK and
broadened at T and b = 0.5, and it stops when that curve changes by less than
`task_tol` = 3e-3 of its peak at two checks in a row and every pole with
weight in the window has a Ritz residual below b|w|. The tolerance
follows the error bars of the route, not rounding: `basis_change` is
bounded at 0.05 of the peak and was measured at 0.07 at maxm 256 on 20
orbitals, and 3e-3 is an order of magnitude below that. nkry stays the
cap; a run that reaches it is returned and warns naming nkry, and
`info["task_krylov"]` holds the certificate. The warning on
`task_missing` names maxm now. The MPO of H is compressed to its exact
rank for TASK (`compress_h=True`). `nrgmps.task_poles`, and with it the
spin route of `head_task_poles`, now always asks `block_krylov` for the
residuals and counts 8 bytes per number for a real run when it sizes its
chunks, which changes the order of the sums: its poles move by rounding
only (3e-15).

The block Hamiltonian of a union basis is built from its blocks j >= i
(`symmetric=True`). On the enriched union of a dimer on 6 Wilson sites
the two forms differ by 8e-12 to 2.4e-11 of the largest entry on both
backends, and their eigenvalues by less than 1e-9 of it: the rounding of
the Gram cut, whose inverse square roots reach 1/ENRICH_TOL. The curve
of a tail on such a union was not measured (the enriched tail of the
test head ran past the ten minutes of a local run); the plain and joined
bases ignore the keyword.

The charge scan solves the two lowest sectors once more at maxm when
their gap there is below the energy a sector gained from its scan to
maxm (`head_scan["recheck"]`). On the scripted case of the review, a
sector whose scan and first solve at maxm both stopped 5e-3 above its
lowest state while the truncation gained 1.5e-2, the head was the wrong
sector with no warning, and is the right one now with a warning on the
spread that names `starts`. It costs two more sector solves when it
fires; on the real test heads (a dimer on 4 Wilson sites) it does not.

What moves, measured on one solved head each, a dimer and a trimer on 6
Wilson sites at maxm 32, k0 = 1, on `"python"`: both spins of every tip
stop at 25 blocks. On the dimer the joined curve of the new code is
2.4e-6 of its peak from that of the code before (14.4 s to 4.6 s), and
at 90 blocks with no stop the compressed H alone moves it by 1.2e-9. On
the trimer the stop moves the curve by 2.5e-5 of its peak against 90
blocks with no stop, at T = 0 and T = 1e-3 (36 s to 17 s, both with the
compressed H). On v3 the stop also ends at 25 blocks on the dimer, with
the TASK curve 2.5e-6 from that of 90 blocks.

The certificates `cost` gain `scan` (the wall time of the charge scan,
in `cluster_poles`, None from `head_tail_poles`), every sector solve keeps
its sweep record (`head_sweeps`, `head_scan["solves"]`), and the result
of `cluster_poles` carries `head_scan` without its chains. These move no
number.

## The 2026-12-13 hole hunt of the cluster NRG with an MPS head

The record is `docs/audit_2026_12_13_hole_hunt.md`. What moves:

On the spin route of `nrgmps` (`head_tail_poles`, `get_stm_spectrum`,
`stm_spectrum`), `symmetric="auto"` takes the joined basis at any field,
not only at B = 0. On three spins with the metal under the middle spin,
a field of 1e-9 had put the tail 61% max and -19% mean off the exact
route, and it is now 6% and -0.4%, as at B = 0; at B = 1e-3 it moves from
7% and -0.4% to 7% and -0.3%. A head of spin S >= 1 (`su2="auto"`) also
hands over the bond basis of the other members of its multiplet: on a
triplet of three spins at maxm 64 the tail moves from 57% to 45% off the
exact route and the split of the triplet in the last shell from 1.8e-2
to 8.8e-3 omega_N (at maxm 128 the route is 16% off, split 1.7e-5).
Doublet heads are unchanged.

On the exact route of `nrgspectral`, a cluster with a Zeeman field is no
longer averaged over the spin flip by `fermion_impurity_shell`: the
average had given the zero-field curve (to 1e-14 of the peak on a trimer
at B = 0.05, against 0.29 of the peak for the field), and it is now
switched off with a warning. The binning of the NRG poles and the curves
of several tips (`nrgspectral.curves`) give the same numbers to rounding.

`charge_scan` reports the spread of a sector as None, not 0.0, when no two
of its solves share a bond dimension, and warns, naming starts, when the
head rests on one solve at maxm, which every default call with a scan
below maxm does. On the substrate route, `ysrtk.zaverage.broaden_poles`
at gap 0 gives the grid point w = 0 the mean of the limits from both
sides (it gave 0), `ysr.tip_convolution` gives w = 0 half weight (a flat
sample gave rho_tip(V + dw/2): 8.75 at V = +0.30 next to a tip gap of
0.303, now the midpoint 4.37 on both signs of V; replaced on 2026-12-23
by an exact integral over the edge of the tip gap), and `subgap_energies`
refuses a chain of several spins. On infinite chains, `vev` and
`correlator` solve again when `maxm` or another setting of the solve
changed since the stored one (the critical TFIM at r = 12 gave the
maxm = 2 value 0.0955 after `maxm = 16`, against 0.1012), and the grouped
VUMPS correlator of "python" gives the same numbers without its rank-4
tensors.

Every correlation entropy in the Nambu basis (`get_correlation_entropy`
and its density with `basis="Nambu"`) is half of what it was: the two-term
sum counted each pair (nu, 1 - nu) twice, so it was exactly twice the
electron-basis entropy on a state that conserves N. The steady state of a
`Lindblad_Chain` is the member of the zero set that carries a trace when
the mode of largest real part does not (it gave inf, or 2.57 - 1.33i for
<S^z> on DMRG with a degenerate zero set), with a warning when it is not
unique.

What raises now: `get_distribution` on ED for a state of another sector,
and on both routes for a keyword it does not read (wf0= among them);
`submode="maxent"` for a non-Hermitian H, and for delta= or kernel= (it
takes n=, the number of moments, default 6); a site code the C++ site
set cannot build (the label "S=3"). The "python" MPO builder, the
native spinful density profiles and the entropy at every bond on
"python" are faster with the same numbers.

The spin-resolved spectral functions of submode SECTOR take mu and the
gap from the lowest N + 1 and N - 1 energies over every spin sector (a
field had been cancelled), and both halves read one reference state (a
degenerate reference had broken the sum rule). Two-site TDVP from a
product start under terms that skip a site takes a subspace expansion
first (it had frozen, 0.40 off on an interleaved Hubbard chain). The
right-hand side of the CVM conjugate gradient is cut at cvm_maxm.
Implicit purification expands first when a term skips a site (8.4e-4 at
T = 1 on a ring). maxent with odd n uses n moments. excitation_gap() is
refined between grid points.
On ED, `ysr.get_stm_spectrum` reads a ground level of one member as
that level (it was read through an absolute window of 1e-5, 0.33 of the
peak off on the singlet side of a YSR transition). The coupling of a
boson bath is t_imp = wc sqrt(2 alpha/(1+s)): every `spin_boson_chain`
and `oscillator_chain` with wc != 1 changes (the oscillator
susceptibility was 33% low at wc = 2); wc = 1 is unchanged.
`get_charge_gap` without a sector, at a ground level that holds N and
N + 1, takes an integer reference N and gives 0 for the step inside the
level (it had been refused or biased); it warns when the reference is
ambiguous. The IETS readers `get_spinflip` and
`get_orbital_cotunneling` on ED subtract the average of the operator
over the same states the correlator sums over, so the elastic line is
gone exactly at a degenerate ground level (3.9% off before); their
default submode follows mode and DMRG asks for one by name.
`Fermionic_Chain.get_gr` returns the retarded Green's function
G^R_ij(w), with w measured from E0: the exact Lehmann sum on ED and the
direct resolvent on "python" and v3 (it had returned the KPM density of
`cdc`, 1.05 off G^R). v2, julia_live, a sector and a non-Hermitian H
raise NotImplementedError.

The hand-over basis of a head with 2Sz = 0 is closed under the flip of
all spins R = exp(-i pi S^y_tot), as it was already for 2Sz != 0
(`basis="joined"` of the cluster route, `symmetric="auto"` of
`nrgmps.head_tail_poles`). A truncated head with 2Sz = 0 is not an
eigenstate of R, so two starts of one sector gave |GS> and R|GS> at one
energy, and the plain basis of each handed over the up or the down
spectrum. On the dimer of `tests/test_nrgclustermps_api.py` (T = 0, keep
200 or 400), against the exact-shell route below w_join/2, in units of
the peak:

| maxm | plain basis (the two outcomes) | joined basis |
|---|---|---|
| 24 | 0.469 or 0.749 | 0.267 (chi 24 to 39) |
| 32 | 0.259 or 0.329 | 0.156 (chi 32 to 44) |
| 64 | 0.053 | 0.053 on v3, 0.041 to 0.054 on "python" (chi 64 to 81) |

The tail weight rises by about 0.05 at maxm 32, and a curve of one start
moves by up to 0.22 of the peak. On "python" the closed basis holds 39 to
44 states at maxm 32 and 67 to 81 at maxm 64 (v3: 44 and 64), so its
curve moves with the start by up to 8.9e-2 of the peak at maxm 32 (3.6e-2
with the plain basis); on the trimer of `test_nrgclustermps_backends.py`
(maxm 48) "python" holds 54 states against 46 on v3, and the two curves
differ by 3.3e-2 of the peak (3.2e-3 before), "python" 0.40 and v3 0.42
of the peak off the exact route. A head with members of SU(2) or with
joined states at T > 0 already took the union with flip images and is
unchanged.

At T > 0 the state of the head's charge that joins the basis is the
lowest of (Nf, 2S + 2), S measured on the head, not (Nf, 2Sz + 2). The
two differ for a head of S >= 1 solved at 2Sz = Nf mod 2, where 2Sz + 2
was the head's own member. On the triplet dimer of the SU(2) tests at
T = 0.1 the curve did not move (0.0000 of the peak); a head with a
higher multiplet of its charge close above it can move.

The default order of the cluster on the head (`graph_order`) is read from
the simplified operator, so a term of zero coefficient no longer sets it
(on the test dimer written with a Jp and a JH term of zero coefficient,
[3, 2, 0, 1] becomes [0, 2, 3, 1]). The H set on the chain is unchanged;
the truncation and the start noise of the head move with the order.

TASK on a "python" head runs on the real gauge of the state when it drops
at most 1e-12 of the weight: the curve moved by 3.1e-7 of its peak on a
trimer head (2.68 times faster). v3 heads are unchanged to the bit. The
apply of TASK runs on matmul of laid-out operands: equal to rounding
(1e-15), 1.15 to 1.23 times faster at chi 256.

The same closure reaches the spin heads of `nrgmps.head_tail_poles`
(`symmetric="auto"`): on the one-spin heads of
`tests/test_sector_graded_bonds.py` at maxm 64 the hand-over holds 64 to
73 states in place of 64, the curve moves by 8e-5 of the peak and the
missing weight falls from 2.8e-2 to 1.7e-2 of the sum rule. The blocks of
the union between two flip images are taken from the others
(`UNION_FLIP_SHORTCUT`), and so are those of the joined basis of
`nrgmps` (`JOINED_FLIP_SHORTCUT`), both equal to rounding.

What raises or warns now and did not: a cluster with a Zeeman field (a
term that breaks R, above 1e-6 of the largest coefficient); a bad b, es,
join, window, task, states, keep, nkry or task_tol, and an unknown
keyword, before the head chain is built instead of after the charge
scan; a certificate that is inf or NaN (b=nan, a tip of zero peak) fails
with a warning and converged False, where it passed; `didv_from_twists`
refuses a T other than that of its results, a repeated z and results of
another model (to 1e-12 relative), and warns on a comb that is not
complete. The scale of the field check leaves out the constant of H, so a
constant no longer lets a field through.

## The 2026-12-14 full diagonalization by symmetry blocks

The ED routes that need every eigenstate diagonalize $H$ block by block
when it splits into connected components in the product basis, which a
conserved $S_z$, electron number or parity gives (`edtk/eigenblocks.py`).
The T>0 dynamical correlator with `submode="ED"`, `get_diagonalized_hamiltonian`,
and the ED Kondo spectrum of orders 2 and 3 agree with the dense route
to roundoff: below 1e-10 of the peak on the test models, 5.2e-14 on a
10-spin Kondo chain. Inside a level degenerate across two blocks the
eigenvectors are now pure block states; every one of these routes sums
over whole levels. The leading-log flow (`order="LL"`) is not a sum over
levels, and at B=0 it moves at its rtol, 3.3e-11 of the peak on 5 spins
and 1.4e-11 on a Hubbard trimer.

What raised and runs now: the T>0 correlator and the ED Kondo spectrum
above 2000 states, when the largest block holds at most 2000. A 12-spin
chain in a field along z takes about 4 s for the correlator and 530 s for
the Kondo spectrum. `get_diagonalized_hamiltonian` keeps its limit of 2000
on the whole space.

`ysrtk.bcsperturbative.substrate_relaxation_rates` is zero inside a
degenerate level (levels closer than 1e-9 of the spectral width), where it
used to zero only the diagonal. A transition inside a level changes no
energy and depended on the basis eigh chose there: on 5 spins at B=0 a
rate summed over a pair of levels moved by 5.3e-3 of the largest one
between two eigensolvers. The rates between different levels are
unchanged. The author's pick of 2026-12-14.


## The 2026-12-14 direct build of ED operators in a conserved sector

With a conserved sector, the ED backend builds the matrix of a
MultiOperator on the sector's basis states directly
(`edtk/sectorbuild.py`), instead of building it on the full Hilbert space
and slicing it. The entries are the same numbers summed in another order,
so matrices agree to rounding: exactly on the fermion, boson and mixed
chains of `tests/test_ed_sector_direct_build.py`, and to 3e-16 of the
largest entry on the spin chains. The sector basis and its order are unchanged. The ED
Hamiltonian in a sector comes out as csr on every class; on the fermion
chains it was csc. `MBFermion` keeps `Cdag` and `N` as csc, where they
were csr, and its identity is csc, so a full-space H on the fermion
chains comes out csc and moves by rounding only.

At the largest sizes the ED caps allow, on one core: a 10-site Hubbard
chain at Nf = 10, Sz = 0 (dimension 63504 of 2^20) builds H in 0.31 s
in place of 4.6 s, with a peak memory of 1.58 GB in place of 2.29 GB; an
18-site Heisenberg chain at Sz = 0 builds H in 0.54 s in place of 1.28 s.

What raises changed in one case. The refusal of an operator that changes
a fixed charge now reads only the entries that connect the sector to the
rest, in both directions, summed over all terms. An operator that changes
a charge only between two states outside the sector is zero in it, and is
no longer refused. Everything that leaves the sector or enters it is
refused as before, `C` in Nf = 0 and S+ in the fully polarized sector
included. The threshold of that refusal, 1e-10, is relative to the
largest entry of a single term before the sum over terms, the size the
rounding of a cancellation is relative to, with no floor: an operator
with coefficients of 1e8 that is zero in the polarized sector is no longer
refused for its dust, and a charge-changing operator of size 1e-11 is
refused, where both routes accepted it before.


## The 2026-12-14 ED sectors without the full Hilbert space

With a conserved sector, the ED backend no longer builds anything of the
size of the full Hilbert space. The states of the sector are listed site
by site from the local charges, and every operator is applied to them by
arithmetic on the local digits of the product basis
(`edtk/sectorbuild.py`). The single-site matrices on the full space are
built only when they are read, which a chain in a sector never does.

The numbers are the same up to rounding. The single-site operators of
every ED class are identical, bit for bit, to the old ones, and the sector
matrices agree with the full-space matrices sliced by the charges to
1e-12 of their largest entry on every model of
`tests/test_ed_sector_direct_build.py`. The sector basis and its order are
unchanged.

What raised and runs now: the caps of the ED classes are on what is built,
the sector when one is set and the full space otherwise (300000 states for
spins, 2^20 for the fermion chains and the mixed chain, 10000 for bosons).
A chain of 30 sites in a sector of two fermions or of one magnon solves in
0.2 s with a peak memory of 10 MB, and agrees with the free-fermion and
one-magnon energies to 1e-15. A chain above the cap and without a sector
raises when it first builds on the full space, not when it is created. A
chain of 2^62 basis states or more raises even in a sector, since a 64-bit
index cannot list its states.

What went: `MBFermion.add_hopping`, `add_pairing` and `add_hubbard`, and
the full-space Hamiltonian they fed; an ED fermion Hamiltonian is a
MultiOperator. `pychain/` keeps only the ED spin chain and the local spin
matrices, and `pychainwrapper.py` its three live functions.

## The 2026-12-15 onsite pairing of the native spinful chain

`Spinful_Fermionic_Chain_Native.get_onsite_pairing()` returned half of
$\langle c_{i\uparrow}c_{i\downarrow}\rangle$, because it measured the
operator `Delta`, which the class defines as
$\tfrac12c_{i\uparrow}c_{i\downarrow}$.
`Spinful_Fermionic_Chain.get_onsite_pairing()` returned
$\langle c_{i\uparrow}c_{i\downarrow}\rangle$, as the user guide states.
Both classes now return $\langle c_{i\uparrow}c_{i\downarrow}\rangle$, so a
result of the native class from before this date doubles. The operator
`Delta` itself is unchanged. The check against ED of
$c_{i\uparrow}c_{i\downarrow}$ on both classes is
`tests/test_pairing_and_two_particle_dm.py`.

## The 2026-12-15 sum of two MPS on `julia_live`

Every sum of two MPS on `itensor_version="julia_live"` (`summps` in
`mpsjulialive/mpsalgebra.jl`: the KPM and non-Hermitian KPM recursions,
`MPS.__add__`, CLIK) used ITensorMPS's density-matrix `add`. That routine
builds its density matrix from the two terms and truncates relative to
their weight, not to the weight of the sum: $s+(-a)$ for $s=a+10^{-7}b$,
formed exactly, came back orthogonal to $b$ at the cutoff $10^{-12}$. The
sum is now the direct sum compressed by SVD at `maxm` and the cutoff, as
on v3 and `"python"` and as `bicgstab.jl` already did, and the same case
returns $b$ to $10^{-8}$.

For $\langle S^z_c S^z_c\rangle$ on a Heisenberg chain at $S_z=0$,
`maxm=64` and $\delta=0.1$, against v3 at `maxm=160`: at 24 sites the
`julia_live` curve was $1.1\times10^{-2}$ of the peak off and is now
$2.7\times10^{-3}$ (v3: $2.1\times10^{-3}$); at 40 sites it was
$9.0\times10^{-2}$ off and is now $2.4\times10^{-2}$ (v3:
$2.4\times10^{-2}$), at the same cost (50 s against 52 s at 24 sites, with
Julia compiled).
Every `julia_live` result built on an MPS sum at a truncated bond dimension
moves at the truncation level.

The KPM routes of `julia_live` now carry the two truncation checks of v3
and `"python"`: the doubling gap of the accelerated recursion, and the
first two moments against those of the vectors applied with nothing
truncated. They warn naming `kpmmaxm`; the 40-site case above warns, as it
does on v3. `get_distribution` on `julia_live` now truncates its Chebyshev
vectors at `kpmmaxm` (default `maxm`) and the chain's cutoff, as the other
backends do.

## The 2026-12-15 KPM in a conserved sector

`submode="KPM"` in a conserved sector now takes a pair that changes the
charge, $(c_i,c_j^\dagger)$ at fixed $N_f$, $(S^-_i,S^+_j)$ or
$(S^x_i,S^x_j)$ at fixed $S_z$, on v3, `"python"`, `julia_live` and
`mode="ED"`. It raised a `ValueError` on every route before, so no number
moved for it. Each channel runs in the sector it reaches, with the
Chebyshev window of that sector, measured from the energy of the state of
the chain's sector. On 8 sites the four routes agree to $10^{-11}$ of the
peak, and the ED moments equal those of a dense diagonalization to
$10^{-14}$ (`tests/test_kpm_sector_charged.py`).

On `"python"` every Chebyshev vector of a KPM recursion in a sector is now
projected into its sector. Truncation put weight into other sectors, and
when $H$ has a chemical potential or a field that weight lies outside the
Chebyshev window and grows: on a 10-site t-V chain at $N_f=5$ with
$\mu N$ added, the weight outside the sector went from $10^{-12}$ to 16
within 30 steps and the run raised "KPM moments diverging", where v3 and
ED give the curve of $\mu=0$ shifted. Every `"python"` KPM curve in a
sector moves at the truncation level: $6\times10^{-5}$ of the peak for
$\langle S^z_{20}S^z_{20}\rangle$ on a 40-site Heisenberg chain at
$S_z=0$ and `maxm=64`, which costs 1.19 times more
(`tests/test_python_sector_kpm_leak.py`).

## The 2026-12-16 KPM of `julia_live` on a GPU

`mpsjulialive.device.set_backend("cuda")` runs the KPM recursion of
`julia_live` on an NVIDIA card. No number moves: on 8 sites the moments on
the card equal those of the CPU to rounding (to the cutoff since the last
section of this page), and a recursion in a conserved sector stays on the CPU with a `DeviceFallbackWarning`
(`tests/test_julia_live_gpu.py`).

One exception type changes, on the CPU too. When a Chebyshev moment of a
`julia_live` recursion exceeds its bound ("KPM moments diverging"), or the
recursion of `kpm.jl` or its copy to the card fails in Julia in any other
way, the call now raises
`RuntimeError`, as v3, `"python"` and ED do. It raised
`juliacall.JuliaError` before (`tests/test_audit_2026_09_24b_kpm.py`).

## The 2026-12-16 band edges of `julia_live`

The KPM window of `julia_live` keeps its band edges on the chain, solved
once per Hamiltonian and sector, as `"python"` does. Before, each call
solved them again from a random start, so two calls on the same state
differed: on a 30-site Heisenberg chain at $S_z=0$ the upper edge came
out 7.2249, 7.2184 and 7.2265 on three calls, and the curve of
$\langle S^z_{15}S^z_{15}\rangle$ moved by up to $1.6\times10^{-3}$ of the
peak. A second call now returns the curve of the first. The penalty
weight of the `julia_live` excited states takes the same cached edge
(`tests/test_julia_live_band_edge.py`).

## The 2026-12-16 KPM recursion on a device, one truncation per step

With the KPM recursion on a GPU, or under JAX (`set_backend("jax")` on
`"python"`, the new switch `backend.set_kpm_backend("jax")`, which moves
only this recursion, or `mpsjulialive.device.set_backend("cuda")` on
`"julia_live"`),
each Chebyshev step now truncates $2HT_k-T_{k-1}$ once, where it truncated
the product and then the sum. The moments on a device move at the level of
the truncation: on a 30-site Heisenberg chain the curve of
$\langle S^z_{15}S^z_{15}\rangle$ is as far from the converged one as
before, $1.4\times10^{-4}$ of the peak at `kpmmaxm=128` on both routes.
Where `kpmmaxm` cuts no bond the moments agree with the CPU ones to the
cutoff, $3\times10^{-10}$ in the worst case we ran, and no longer to
rounding.

`"julia_live"` takes the same recursion on the CPU too, when the chain has
no conserved sector, so its KPM curves on the CPU move at the same level.
The `"python"` recursion under NumPy and the `"julia_live"` one in a
conserved sector do not change (`tests/test_kpm_device_recursion.py`).

## The 2026-12-17 sums by a random sketch

On `"python"` and v3 the truncation of a sum of MPO-MPS products is now a
random sketch ([arXiv:2504.06475](https://arxiv.org/abs/2504.06475)), where
it was a density matrix. The results move at the level of the truncation,
and where no bond is cut they agree to rounding. It holds for the KPM and
the non-Hermitian KPM recursions, the BiCGSTAB inverse, an MPO applied to a
state from an MPO bond dimension of 3, a product of two MPOs when the
product of their bond dimensions is at least 100, and a sum of states, from
two on v3 and from three on `"python"`. So KPM curves, `submode="CVM"`,
`applyinverse`, `H*wf`, `sum_mps_weighted`, the thermal states and the
subspace expansion all move. The error against ED or against a converged
curve is the one of before, up to a factor of 1.0 to 2 in the KPM curves we
measured.

`chain.compress_method = "deterministic"` takes the old truncation, for a
comparison. In a conserved sector v3 always does, and `"python"` does
except in the KPM recursion. KPM with `kpm_energy_truncate` does too. v2 and
`"julia_live"` do not change, and `compress_method="sketch"` raises
`NotImplementedError` there.

The inverse changes its failure too. Where BiCGSTAB does not converge, the
sketch usually stalls, so a solve that raised ("worse than x=0") can now
return with the warning of the residual. On a 14-site chain with the
frequency inside the band and `eta=0.2` neither route converges, and
`inverse_solver="sweep"` is the one that does
(`tests/test_sketched_sum.py`, `tests/test_bicgstab_residual_check.py`).

The residual that `applyinverse` reports and checks is measured with the
sketch too, and is low by less than 1% of itself. Where `maxm` limits the
solve, the residual of the BiCGSTAB answer can be up to 2 times larger than
before (2.4e-2 against 1.1e-2 at 100 sites and `maxm=32`).

## The 2026-12-17 linear solves of ED above 8192 states

`applyinverse` with `mode="ED"` solved every sparse system by an LU
factorization. With long-range terms the LU fills in, and on 16 spinless
fermions with all-to-all hopping (65536 states) one solve took about 40
minutes. Above `algebra.DIRECT_MAX_DIM` = 8192 states it is now restarted
GMRES to a relative residual of 1e-13, which takes 4 to 15 s there. The
answers agree with the LU to 1e-12. Next to a level GMRES is the slower
one: at a shift of 1e-6 and 16384 states it ran its 200 restarts in 160 s,
against 35 s for the LU, and still ended at a residual of 2e-12. When
GMRES ends above 1e-10 the answer is returned with a `RuntimeWarning` that
gives the residual. Below 8192 states nothing changes
(`tests/test_ed_inverse_iterative.py`).

## The 2026-12-17 Lanczos basis of ROOTN by one sketched sum

`submode="ROOTN"` on `"python"` and v3 now sums the reorthogonalization of
each Lanczos step as one sketched sum, twice, where it truncated pairwise
once per term, and builds the Lanczos basis of its first root step once
per correlator. Its curves move at the level of the truncation: on 14
sites with couplings of range 4 at `maxm=40` they differ from those of
the density matrices by up to 0.9% and stay within 1.2% of ED, as
before. `compress_method="deterministic"` and a conserved sector keep the
old route; v2 and
`julia_live` do not change, except that the first root step is shared,
which leaves their numbers as they were.

## The 2026-12-17 exact residuals of CLIK-MPS by one sketched sum

`get_krylov_spectrum(exact_residuals=True)` on `"python"` and v3 now reads
the residual of each Ritz vector off one sketched sum of its terms, capped
at 4 times `maxm`, where it read it off the matrix of G^dag G in the
Krylov basis. The new values are a lower bound, 0.05% low at 16 spins on
an all-to-all XXZ chain, and they have no floor near 1e-8 of the scale of
G. On v3 the old values were off, since the product G^dag G is truncated
there: the smallest residual was 7% to 12% low at 10 spins, 40% high at
12 and 6% low at 16 (`maxm=32`). On v3 the new route costs about 4 times
more at 16 spins. `compress_method="deterministic"`, a conserved sector,
v2 and `julia_live` keep the old route, with its error, and the default
`exact_residuals=False` does not change.

## The 2026-12-17 half head of `basis_change` from the full head

`basis_change` of the cluster NRG with an MPS head (`cluster_poles`,
`head_tail_poles` with `info=True`) compares the curve of each tip with
the same route on the head at maxm/2. That half head was a second cold
solve of the sector, from a random start. It now starts from the full
head: the state of the full head in its sector, cut to maxm/2 by an SVD
sweep and swept 8 times at maxm/2 in its sector
(min(nsweeps, max(8, nsweeps/3))). Every `basis_change` moves, and so
can `converged`. The result itself, the other certificates and the full
head do not change.

The noise of the cold start was 3 to 6 times the truncation that
`basis_change` measures, so `basis_change` moved between repeats of one
twist. On the 10-orbital Hubbard head at maxm 128 (z = 0, T = 4e-4, v3),
three calls on one full head gave 0.0822, 0.0759 and 0.0714 with cold
half heads, and 0.0820 three times, equal to 4e-11, with warm ones. The
half stage of that twist went from 151 to 160 s to 62 s on one core,
and a twist with the TASK deferred from 477 s to 392 s.
On the truncated dimer of the tests it was 0.763 in four calls, the
same to the bit, against a spread of 5.9e-5 with cold halves
("python").

The warm half is not always the lowest state at maxm/2. On the trimer
of the tests on v3 a cold solve finds a state 1.04e-4 lower in 2 of 10
starts, 7% of the distance of the warm half to the full state. On the
10-orbital head the warm half was below the three cold ones in the twist
above, and in another solve of the same sector two of three cold halves
were lower, by 3.6e-8 and 1.6e-7, 2.5% of that distance. So
`basis_change` is now reproducible on one full head, but it reads one
basin of the half head; on the trimer it was 0.0235 with the warm half
and 0.0230 with the lower state (`tests/test_nrgclustermps_warm_half.py`).
A new twist still solves a new full head, with its own start.

## The 2026-12-17 carry of the NRG shells at T = 0

At T = 0 the exact-shell NRG of `nrgspectral.spectral_poles` (storage
"lean", the default, and "disk") and of `nrgsu2.spectral_poles` no longer
forms the discarded-discarded block of an operator it carries to a shell
that is cut, since no pole reads it there. The other blocks come from
products of other shapes, so the poles move by rounding: by at most
4.4e-16 of the largest weight on the models of the tests, with 20 to 90%
of the weights the same to the bit. Every T = 0 result on these routes
moves in the same way: `impurity_poles`, `impurity_didv`, `chain_poles`
and the NRG tails of `nrgmps` and `nrgclustermps`. A raw pole whose
weight was exactly zero can now be a rounding remnant of about 1e-19 of
the largest weight, or the other way round, so a list of raw poles can
gain or lose such a pole. T > 0, `store="full"`, `shells=` and the device
route do not change (`tests/test_impurity_cluster_nrg.py`,
`tests/test_nrgsu2.py`).

## The 2026-12-17 block-sparse ground state of a sector on `"python"`

The ground state of a conserved sector on `"python"` now runs on charge
blocks (`pyitensor/qndmrg.py`) by default, wherever the Hamiltonian
conserves no charge beyond those the sector fixes
(`qndmrg.ENABLED = "auto"`). Before, every sector ground state took the
dense route with the charge penalty. A chain whose H keeps such a charge
stays on the dense route, bit for bit: the impurity occupation of every
Kondo chain of `ysr` and of every surrogate chain, and the S^z of a
Hubbard chain whose sector fixes Nf only. On the surrogate dimer of
`test_ysr_parity.py` the energies were the same to the bit as with the
old default on 44 of 44 starts.

Where the block route runs, every sector ground state moves, and with it
everything built on it: `submode="SECTOR"`, KPM in a sector, the sector
solves of `nrgmps` and of the cluster NRG with an MPS head. A converged
energy moves by solver noise and truncation. The start is another state
(bond dimension min(maxm, 64) of `sector.sector_mps`, real for a real H),
there is no penalty and no leak to project away, and the split keeps a
group of degenerate Schmidt weights whole, as v3 does. On the 10-orbital
Hubbard head of the cluster NRG (24 sites, U = 0.6, t = 0.3, maxm 128,
sector (24, 0)) two draws gave -6.8127282413, 3e-11 apart, and v3
-6.8127282400 and -6.8127282388. The curve of one twist (z = 0,
T = 4e-4, keep 1200) differs from v3 by 0.008 to 0.018 of its peak
at most, where two v3 runs differ by 0.010 and two `"python"` runs by
0.012. The height of the peak does not move with the draw in the same
way: it is 1.3562 and 1.3571 on `"python"` and 1.3452 and 1.3450 on v3,
a systematic offset of 0.8%, well inside the `basis_change` of 0.08 of
both backends. It belongs to the backend and not to the block route: the
dense route of `"python"` gave 1.3641 on one draw, so the block route
moves the curve toward v3 (0.005 of the peak from the dense curve). The
joined basis of the hand-over has 775 to 779 states on the block route,
783 on the dense one and 741 to 748 on v3, also with the plain cut. A TASK at `cutoff=0` on a state of the block route misses the
zero-weight bond directions of a dense solve (1.4e-5 off ED against 2e-8
on the promoted spin-1 parity state, which now takes the dense route). The twist took 214 to 218 s against 575 to
578 s on v3 and 2818 s on the dense route (one core), the 11 sector
solves 72 s against 350 s and 2674 s. Four
tests whose subject is the dense route or its state now pin it
(`ENABLED = False`): the leak and the penalty of the sector solve
(`tests/test_audit_2026_12_10_sector_leak.py`), the complex gauge that
TASK takes real (`tests/test_audit_2026_12_13_task.py`; the block route
hands over a real state), and the agreement of the fused and unfused
TASK routes on an exhausted head (`tests/test_task_fused_block.py`),
which on the block head was 1.1e-10 to 5.7e-10 of the peak in about 1 of
40 draws, against at most 6e-12 on the dense head. Pinned by
`tests/test_sector_block_guard.py` against ED in the sector.

## The 2026-12-17 first sweep of a fresh `"python"` solve

On `"python"` the local solves of the first sweep of a fresh plain ground
state are Lanczos of 10 steps (`dmrg.FRESH_SWEEP_LANCZOS`), not the
preconditioned Davidson solve, and `dmrg()`, `dmrg_excited()` and
`dmrg_generalized()` bring the start to its center on site 1 before the
first sweep. Before, some fresh starts of a chain with frozen spins (the
chains of `ysr` with a charge penalty on the spin sites) ended with a spin
site empty or doubly occupied, Upen or more above the ground state, with
converged sweeps and no warning: 1 in 1500 starts of
`ysr.anderson_spin_chain(3, 3, site=1)` at the default bond ramp, 8 in
300 with the ramp started at maxdim 2, 4.89 above ED. None of 1500 and
600 does so now. Every fresh plain `"python"` ground state moves within
its solver accuracy (by 9e-13 on a 100-site Heisenberg chain at maxm 128,
6e-10 on a 40-site Hubbard chain at maxm 64), and solves of few sweeps
end closer to the ground state (three sweeps of an 8-site spin chain on
a metal at maxm 32: 8e-8 to 2e-7 above ED, against 2e-6 to 2e-5). The
excited states, `gs_energy_generalized` outside a sector, the upper band
edge of the KPM window (`_maximum_energy`, in a sector too, since it
passes no penalty) and a warm start that the caller built with its center
elsewhere than site 1 (a state from `applyoperator` given to
`set_initial_wf_guess` or `wf0=`) move through the start gauge, at their
solver accuracy. A warm start from a solved state, which has its center
on site 1 already, and the ground-state and excited-state solves of a
conserved sector do not change.

After a plain DMRG solve, on every session backend, a state with weight
above 1e-6 outside one electron per frozen spin site
(sum_p <(N_p - 1)^2> over `fc.penalized`, where no term of H moves
charge) is now solved again from a fresh start with a
`groundstate.FrozenChargeWarning`; a state that misses again is returned
with the warning, and `gs_certificate["frozen_charge"]` holds the weight.
The `ysr` builders `kondo_chain`, `island_chain` and
`spin_chain_on_metal` now set `fc.penalized`, which `anderson_spin_chain`
already had (`tests/test_frozen_spin_charge.py`).

## The 2026-12-18 route on spin multiplets of the cluster NRG

`nrgspectral.impurity_poles` and `nrgspectral.impurity_didv` now run the
NRG on spin multiplets (`nrgsu2`) by default, `su2="auto"`, when the
start shell carries the total S^+, has one bath, has the spin symmetry
and no keyword asks for what that route does not serve. The shell of
`nrgspectral.dense_cluster_blocks` and `fermion_impurity_shell` carries
the total S^+ since this change, so every one-bath call at zero field
built by them takes the new route. A shell without S^+ (energies built
elsewhere and given without `Sp=`), a cluster in a field, two baths, and
the keywords `device`, `store="full"` or `"disk"`, `shells` and
`flip=False` keep the abelian route bit for bit; `su2=False` gives it
back everywhere.

Where the route changes, the curves move by rounding. The abelian cut
keeps whole multiplets, so both routes keep the same states on every
shell. On the six-orbital hub cluster (4096 states, keep 3000, nz = 8,
40 Wilson sites at Lambda = 2) the dI/dV moves by 5.7e-14 of its peak at
T = 0 and by 3.7e-14 at T = 4e-4, against a keep error of 0.036 of the
peak there (keep 3000 against 12000, average of the twists), and the
comb and the share agree to 2e-15. On a dimer, a trimer, a hub and an
Anderson cluster of four orbitals it moves by 5e-15 to 2.4e-14 of the
peak. The raw poles are not the same list: a pole of the route on
multiplets carries the weight of the 2S+1 members of a pair of
multiplets. The spectrum of the last shell and its labels keep the
layout of the abelian route: one state per member, the labels (Q, 2Sz)
in the same order, and the energies of each label in ascending order,
equal to rounding (`nrgsu2.member_spectrum`). Other fields of the
result move: `flip` is None, `store` is "lean", and `su2`,
`nkept_multiplets` and `checks` are new (`su2` is also on the abelian
result, False). `info["su2"]` of
`impurity_didv` says which route ran. The call is 4.7 to 5.0 times
faster there, with 2.8 times less memory. `nrgsu2.spectral_poles`
also takes `stop_tol` now, with the stop of the abelian route
(`tests/test_nrgsu2.py`).

## The 2026-12-18 block charges of a surrogate sector solve

`surrogate.sector_energies` and `paritystate.parity_ground_state` (and so
`get_stm_spectrum(parity=True)` and `parity="auto"` on a surrogate chain)
now choose the conserved charges of each block [spin i, bath i] of a
surrogate chain of several spins with no hopping between the baths
(t_b = 0) before the DMRG sector solve. With J12 = 0 each block keeps its
2Sz_i, and the solve is pinned to the split of least energy of the blocks
alone; with J12 each block keeps its fermion parity, and every parity
assignment is solved, the lowest kept. A chain with a hopping between the
baths, a single spin, ED and the Kondo chains of `ysr` do not move.

Before, the hopping stage of the warm solve put every block at
2Sz_i = 0, which is the ground state on the screened side only. On the
uncoupled dimer of `test_ysr_parity.py` (L = 3, Delta = 0.1, maxm 64,
20 sweeps, d22, the same draws before and after):

- J = 0.6 and 0.65, the free-spin side: sector 2Sz = 0 was 2.6e-2 and
  5.3e-3 above ED in 18 and 19 of 20 draws on `"python"` and 10 of 10
  each on v3, with no warning, and the parity of the ground state came
  out odd for even. Now 0 of 100 solves miss at each J on `"python"`
  (worst 4.9e-15) and 0 of 30 on v3.
- J = 0.671, the screened side: 3 of 400 solves on `"python"` were
  3.4e-3 above ED, silently. Now 0 of 400 (worst 2e-15), and 0 of 30 on
  v3. J = 0.7: 0 of 100 on `"python"`, 0 of 30 on v3.
- J = 0.6 with J12 = 1e-3: sector 2Sz = 0 was 2.7e-2 above ED in 10 of
  10 draws on `"python"`, silently. Now 0 of 40 solves at J = 0.6 and at
  0.671 (worst 1e-10), and 0 of 16 on v3, which ends up to 4.9e-6 above
  ED (in 2 of the 3 draws read one by one, with a warning that the
  sweeps did not converge).

Solves that were right before move by rounding. With J12 = 0 the cost is
that of the single warm solve plus an ED of each block (1.7 s per sector
on `"python"`, 2.2 s against 2.3 s on v3). With J12 a sector costs
2^(N-1) warm solves (two on a dimer, 5.9 s against 2.8 s on
`"python"`).
Pinned by `tests/test_ysr_parity.py::test_dimer_on_the_free_spin_side`.

## The 2026-12-18 frozen spins of a surrogate chain

`ysrtk.surrogate.surrogate_kondo_chain` now lists its spins in
`fc.penalized`, as the chains of `ysr` do, so the frozen-charge check of
a plain solve (`groundstate.check_frozen_charge`) reads them. A plain
solve that ends with a spin empty or doubly occupied now warns
(`FrozenChargeWarning`) and is solved again from a fresh start. Before,
it was returned silently: a "python" solve of
`surrogate_kondo_chain(1, J=0.5, Delta=0.1, L=3)` from a start with the
spin emptied stayed 2.68 above ED, and a fresh solve of three spins with
the old Davidson first sweep ended 3.62 above ED in 1 of 200 draws. At
the default settings no fresh solve missed (0 of 200 on three spins, 0 of
400 on the dimer), and a solve that holds one electron on each spin does
not move: the same energies to the bit on "python" over 40 draws, within
1.9e-15 on v3. The sector tools of the surrogate chain skip the check and
do not move (hole hunt of 2026-12-18, lens `python-solve`; pinned by
`tests/test_frozen_spin_charge.py::test_a_frozen_spin_left_empty_is_solved_again[surrogate]`).

## The 2026-12-18 hole hunt over the cluster NRG

`nrgsu2.multiplets` refuses a start shell that records a field
(`info["B"]` other than exactly 0, None included), so under the default
`su2="auto"` of `nrgspectral.impurity_poles` and `impurity_didv` such a
shell takes the abelian route. Before (only between 865c8081 and this
fix, the same night), a field below 1e-8 of the spread of the cluster
passed the spectral check, and the route on multiplets ran the
zero-field problem. One Anderson orbital, U = 1, B = 2e-9 with
`flip=False`, T = 0, Lambda 4, n 40, keep 200: n_up = 0.500 before, now
0 at Gamma = 0 (exact) and 0.010003 at Gamma = 0.01 (0.010022 at keep
800 and 1600). A ferromagnetic dimer whose field the builder detected
(B = 6.5e-9): 0.500 before, now 0.003291 at Gamma = 0.02. A shell
built with `flip=False` at zero field also goes back to the abelian
route, where it gives what it gave before 865c8081 (0.016870 at Gamma =
0.01, wrong by symmetry: build a zero-field shell with flip=True).
Shells at zero field built with flip=True do not move (pinned by
`tests/test_nrgsu2.py::test_a_field_the_shell_records_keeps_the_abelian_route`).

`channel_critical_coupling` now also refuses a bracket whose ends are not
each nearer the Fermi liquid of their own channel. On a short chain (a
spin 1/2 on two channels, interleaved, Lambda 8, keep 300, n = 16) the
bracket [1.008, 1.092] J1c(16) returned 1.0126 J1c(16), a coupling whose
entropy on n = 40 is 0.097 at T = 3e-7 where J1c(16) gives 0.292; it
raises now. A bracket that holds the critical point gives the same
coupling as before (pinned by
`tests/test_nrg_interleaved.py::test_a_bracket_without_the_critical_point_is_refused_on_a_short_chain`).

The same hunt, lens of the MPS head. The inline TASK cache of a cluster
head (`nrgclustermps.tip_task_poles`) keys the backend and the
precision of the run: a `head_tail_poles` call in double after one with
`set_task_precision("single")` on the same head now runs TASK again and
returns the double poles, where it returned the single ones (8.4e-4 of
the peak off on a 7-site dimer head at maxm 96 with a constant of -3e4
in H, 6.3e-8 without). The check of single-precision products is now
`info["task_precision"]` (per tip operator, None for a run in double)
with its bound in `info["bounds"]`, and a check above its bound makes
`converged` False with a warning of `head_tail_poles`; before, only
`task_poles` warned and `converged` stayed True. `nrgmps.head_task_poles`
returns the check as `precision`. `finish_task` refuses a pending object
whose `TAIL_TASK_BAND` or `nrgmps.SINGLE_SHARE` differs from the
finish's. No number of a call in double moves (pinned by
`tests/test_nrgclustermps_deferred_task.py::test_a_call_in_double_after_one_in_single_runs_task_again`).

The same hunt, lens post-frame. `surrogate.sector_energies`,
`paritystate.parity_ground_state` and every route through them
(`get_stm_spectrum(parity=True)`, `zaverage.stm_poles(parity=True)`) on
a surrogate chain of several spins with a hopping t_b between the baths
now solve every assignment of block parities of a sector when the single
warm solve ends with a block parity definite to 1e-8, and keep the
lowest. On the free-spin dimer (J = 0.6, L = 3, Delta = 0.1, maxm 64,
20 sweeps) at t_b = 1e-7, sector 2Sz = 0 moves from 2.62e-2 above ED to
ED, E_even - E_odd from +1.3092e-2 to the exact -1.3092e-2 and
Sz_ground from 1 to 0; at J = 0.65 the sector moves by 5.27e-3. Where
the single solve feels the hopping (t_b = 1e-3 and above at the default
cutoff on that dimer) nothing moves, and where the gate fires on a
right state the energy moves at the accuracy of the solve. Pinned by
`tests/test_ysr_parity.py::test_dimer_on_the_free_spin_side[weak-hopping-python]`.

The same hunt, finding 10. `tip_task_poles`, `head_tail_poles` and
`finish_task` on a head with no record of `charge_scan` (a head of
`sector_state`) now warn when the lowest Ritz energy of TASK is below
-1e-7 of the head energy, a state of charge Nf -+ 1 below the head;
the TASK dict carries it as `lowest_ritz`. A head of `sector_state(fc,
9)` on the 7-site dimer of the tests, 1.16e-3 above Nf = 8, passed
silently. No number moves (pinned by
`tests/test_nrgclustermps_sector.py::test_task_finds_a_lower_charge_below_a_head_chosen_by_hand`).

## The 2026-12-18 two baths on spin multiplets

`nrgspectral.impurity_poles` and `nrgspectral.impurity_didv` with two
baths (Gamma a pair, `start.F2`) now take the route on spin multiplets
under the default `su2="auto"`, on `step="pair"` and on
`step="interleaved"`, where they took the abelian route with a warning.
`sharedbath.shared_bath_poles` and `shared_bath_didv` take "auto" too,
where they passed `su2=False` for two channels. A shell whose second
annihilator is no spin-1/2 tensor operator keeps the abelian route,
bit for bit and without a warning; `su2=False` gives the old route
everywhere. One bath does not move: 100 arrays of poles (dimer and
trimer, T = 0 and 0.03, raw and binned, both routes, an Anderson level
with the stop at the fixed point) are the same bit for bit before and
after.

The curves move by rounding, since the abelian cut keeps whole
multiplets and both routes keep the same states on every shell. On the
dimer and trimer clusters of `tests/test_nrgsu2_two_bath.py` (6 pairs at
Lambda = 2, keep 300 and 400) they move by 4e-15 to 2.2e-14 of the peak
at T = 0 and T > 0 on both steps, and the totals by 4e-15. On the
shared-bath free dimer (20 pairs at Lambda = 4, constant F of 3D at
k_F R = 1.5, keep 1600, pair, T = 0, one twist) they move by 4.9e-14 of
the peak, and the call takes 21.9 s and 0.87 GB against 112.1 s and
2.57 GB. The fields of the result change as for one bath: `flip` is
None, `store` is "lean", `su2` is True, and `nkept_multiplets` and
`checks` are there (`checks["f2"]` is new). The raw poles are not the
same list (a pole carries the weight of 2S+1 members).

## The 2026-12-18 warning of a cold sector solve of a surrogate chain

A DMRG ground-state solve in a sector made by `set_conserved_sector` and
`gs_energy` on a surrogate chain of several spins with no term between
its blocks [spin i, bath i] (t_b = 0, J12 = 0) now warns when its energy
is above the exact lowest energy of the sector by more than 1e-6 of the
energy scale of H. That energy is the least sum of the block energies by
ED plus the constant of H. No number moves: the energy and the state are
returned as before. On the dimer of `test_ysr_parity.py` at J = 0.671
(maxm 64, 20 sweeps, d22) the right solves sat at most 7.7e-6 above ED
and the misses at least 2.3e-4, against a threshold of 5.3e-5. The
warning fired on the 34 misses of 200 draws on `"python"` and on the 26
of 60 new draws on v3, and on none of the right solves.
Chains with J12 or a hopping between the baths, blocks above
`BLOCK_ED_DIM` states and the routes of `surrogate` and `paritystate` are
not checked and do not move. Pinned by
`tests/test_ysr_parity.py::test_a_cold_sector_solve_in_a_wrong_split_warns`.

## The 2026-12-18b hole hunt of the random sketch

The record is `docs/audit_2026_12_18b_hole_hunt.md`.

After a KPM with `kpm_energy_truncate=True`, a "python" session no
longer keeps the flag (finding 3). Every later operation of that
session takes the `"auto"` route again: `<gs|H H|gs>` on the chain of
the record, 22.862041711132 before, now 22.862041683432, ten times
faster. A later KPM of a charged pair in a sector is now the KPM of a
fresh chain, with its doubling check and its warning: a 10-site t-V
chain at Nf = 5, (C4, Cdag4), `kpmmaxm` 5, 8 and 12, was 0.56, 2.7e-2 and
2.1e-3 of the peak off ED and silent; it is now 0.46, 2.6e-2 and 1.8e-3,
warned where a fresh chain warns (pinned by
`tests/test_audit_2026_12_18b_session.py::test_a_sector_kpm_after_an_energy_truncated_one_is_the_fresh_one`).
A session that never ran an energy-truncated KPM does not move.

`Thermal_Spin_Chain.get_gs()` purifies again after `compress_method`
changes on the same object (finding 6). Before, the stored state came
back: 8-site J1-J2 chain at T = 0.5, `maxm=12`, v3, `"auto"` then
`"deterministic"`, -2.04916344 before, now -2.05109855, the energy of a
fresh `"deterministic"` purification (pinned by
`tests/test_audit_2026_12_18b_session.py::test_a_new_compress_method_purifies_again`).

A two-site start from B|GS> takes a global subspace expansion (Krylov
order 3, cutoff 1e-8) when a term of H reaches beyond its neighbour and
a bond of the start is below the full one, on "python" and v3 (findings
1 and 2). It reaches `CVM_explicit`, `CVMimag`, `get_gr()`,
`applyinverse` by the sweep, TD and TDZ with `"TDVP"`, `"AUTO"` and
`"TDVP_CBE"`, and `evolve_and_measure` with `"TDVP_CBE"`. On
`Spinful_Fermionic_Chain` the end orbitals were trapped with the
particle in place, silently. Hubbard chain at U = 2, `maxm=64`, k = 0,
error relative to the ED peak: `CVM_explicit` 0.54 (4 sites) and 0.785
(6 sites), now 1e-11 and 5e-10; `get_gr` 0.59, now 1e-11; the sweep
`applyinverse` 0.76 and 1.24, now 4e-11; `CVMimag` 0.78, now 0.10 with
its own warning; TD 0.785, now 1.7e-7 ("python") and 3.1e-7 (v3); TD
with `"TDVP_CBE"` now 1.1e-6 and 4.2e-6; TDZ 0.790, now 2.6e-5;
`evolve_and_measure` with `"TDVP_CBE"` on "python" 0.198, now 5.2e-8.
On a chain whose H skips a site the middle orbitals move too, toward
ED, at 1e-7 and below. First-neighbour chains do not move on "python",
and on v3 by less than its own run-to-run spread. Pinned by
`tests/test_audit_2026_12_18b_start.py`.

The v3 global subspace expansion keeps its Krylov directions where a
bond is below the whole local space (the follow-up of finding 2). It
used to cut the expanded bonds back to `maxm` by two SVD sweeps, which
replaced the new directions by arbitrary ones. Now each bond
is capped at `maxm` inside the expansion, as on "python". On the
Hubbard chain of finding 2, end orbital, v3: 8 sites at `maxm=64`, y[5]
of TD 0.1806, now 0.173454 ("python" 0.173453, `CVM_explicit`
0.173367); TDZ 0.173333 and TD with `"TDVP_CBE"` 0.173472; 6 sites at
`maxm=32`, TD 2.2e-2, now 2.2e-4 of the peak off ED, and TDZ 1.8e-2 to
2.4e-2 (0.84 in one start), now 2.7e-3, the values of "python";
`evolve_and_measure` of <n_0(t)> from Cdag_0|GS> at 8 sites, with
`"TDVP"` and `"TDVP_CBE"`, was frozen at its start (0.201 off ED), now
3.7e-6 and 3.4e-6. A `TDVP_GSE` quench of a 10-site XXZ chain at
`maxm` 8, 16 and 64 does not move at the printed digits. Pinned by
`tests/test_audit_2026_12_18b_start.py`, the two tests at `maxm`.

The NH-DMRG certificate that is stored and warned on is the exact
residual of the pair, on v3 and "python" (finding 4). It read 2.5 to 21
times low where `maxm` limits the pair: 12-site Heisenberg chain with
0.3i Sz_0, `maxm=12`, 7.5e-5 and silent before, 1.10e-3 now, with a
warning naming `maxm`. When both routes of the imaginary-time
`gs_energy()` miss, the pair of smaller exact backward error is kept:
on 10 sites at `maxm=12` the energy was -4.2214240 and is now
-4.2214217, both warned. `tol=None` is now max(1e-4, 5 sqrt(cutoff)),
which moves nothing below a cutoff of 4e-10. Pinned by
`tests/test_audit_2026_12_18b_nhcert.py`.

A public call that runs a sequence of sketched operations carries one
generator, seeded with 0 at its start, on "python" and v3 (finding 5).
A single operation and a whole script still repeat bit for bit. The
Taylor anneal of `Thermal_Spin_Chain` on 10 spins (J1-J2-J3 Heisenberg
1, 0.5, 0.25, T = 0.05), energy minus ED at `maxm=24`: 7.69e-4 before,
5.10e-4 now on "python" (1.60 to 1.06 times the deterministic route),
7.67e-4 to 5.18e-4 on v3 (1.45 to 0.98 times). ROOTN moves by about
1e-3 of the peak (10 spins, `maxm=16`, w = 1.0: 0.210196 to 0.210002 on
"python"), and the MPO real-time route of "python" inside its
truncation error (`maxm=8`, TD, w = 0.4: 0.095436 to 0.093101). Pinned
by `tests/test_audit_2026_12_18b_sketch.py`.

On v3 every MPO product takes the sketch (`SKETCH_PRODUCT_BOND` 100 to
1, finding 7). Results move at rounding: TDZ with `tevol_method="MPO"` on
20 sites by 6e-11 to 9e-11 of the peak, `exponential()` by 2e-11.

The residuals of CLIK-MPS (`exact_residuals=True`) start their sketch at
the cap on both backends, the author's pick. At 16 spins on v3
(all-to-all XXZ, `maxm=32`) they move by at most 7e-5 of their value
(the smallest 2.451028e-3 to 2.451015e-3), with the Krylov eigenvalues
unchanged; at 12 spins by 4e-11.

## The 2026-12-18 left state of a complex-symmetric H, and the local GMRES of the v3 implicit step

When H^T = H is proven (`canonical.is_complex_symmetric`), the
imaginary-time route of a non-Hermitian `gs_energy()` takes conj(psir)
as the left state, which is then exactly the left eigenvector, and does
not evolve one under H^dagger (`nhlevels._left_state`). Where the pair
converges nothing moves beyond rounding: on the PT chain
(XX + 0.3i (-1)^i Sz_i) and on Heisenberg + 0.3i Sz_0, 12 and 20 sites,
v3 and "python", `maxm=32`, the energy moves by 1e-9 or less and the exact
certificate is the same. The solve is 1.7 to 1.9 times faster (v3,
Heisenberg + 0.3i Sz_0, 20 sites: 144.6 s, now 81.4 s). Where `maxm` limits
the pair the left state is now the better one: PT chain, 20 sites,
`maxm=32`, the exact certificate was 1.22e-3 (v3) and 2.55e-3 ("python"),
now 9.8e-4 and 1.64e-3. Both still miss the tolerance and go on to NH-DMRG
as before. A chain with H^T != H (the non-reciprocal fermions) does not
move. Pinned by
`tests/test_multioperator_canonical.py::test_complex_symmetry_proof_agrees_with_the_dense_transpose`
and `tests/test_nh_levels.py`.

The v3 implicit step (`Chain::implicit_factor`, behind `implicit_step`,
`implicit_step_with`, `evolve_imaginary_time` and the imaginary-time
route of a non-Hermitian `gs_energy()`) solves its local systems with
`gmres_local`, the port of `pyitensor/implicit.py`'s GMRES, in place of
ITensor's `gmres()`. That one takes the Arnoldi coefficient as <w|v_k>
where Gram-Schmidt needs <v_k|w> (`iterativesolvers.h`), so on a complex
local problem its Krylov basis was not orthogonal. It needed 15 to 17%
more products, and its worst local residual at the cap was 4e-6 to 1e-5
against 3e-7 to 5e-6. The states move inside the local tolerance:
one imaginary-time evolution of 136 steps at 12 sites gives the same Ritz
level as "python" to 1e-8 (Heisenberg + 0.3i Sz_0: -5.10410757; the
non-reciprocal fermions: -7.80905876), and it takes 19.5 s in place of
22.5 s on the PT chain and 14.2 s in place of 17.2 s on the non-reciprocal
fermions. Pinned by `tests/test_imaginary_time_implicit.py`.

The imaginary-time route of a non-Hermitian `gs_energy()` and
`get_nh_levels()` solve the local systems of each implicit step to a
relative 1e-6 (`nhlevels.LOCAL_TOL`), in place of 1e-10. One evolution is
1.3 to 2.2 times faster (30 runs: PT chain, Heisenberg + 0.3i Sz_0 and the
non-reciprocal fermions, 12 and 24 sites, v3 and "python", `maxm=32`). The
level moves by 6e-7 or less, and the exact residual of the Ritz pair stays
the same to 1% in 29 runs. On the PT chain at 24 sites, where `maxm=32`
does not converge the pair (relative residual 1.1e-3), the level moves by up
to 1.6e-6. A tied member of the 12-site PT chain that had not converged went
from a residual of 8e-5 to 1.0e-4. `evolve_imaginary_time` keeps its own
tolerance.

## The 2026-12-19 energy of the imaginary-time route from the exact sandwich

The imaginary-time route of a non-Hermitian `gs_energy()` (v3 and
"python", `nhlevels.ground_pair`) now stores the energy of its pair as
the exact sandwich <psil|H|psir>/<psil|psir>, with H as an MPO and
nothing truncated. Before it was <psil|H psir>, where H psir is an MPS
product truncated at maxm, which is off at first order in the
truncation. The pair, its certificate and the choice of the route do
not change, only the number read off the pair. The error of the stored
energy against ED, at 10 sites, two starts per backend: Hatano-Nelson
chain at t_r/t_l = 0.2, `maxm=32`, 6.6e-5 before and 1.0e-8 now;
non-reciprocal t-V chain (1.2/0.8), `maxm=16`, 3.5e-6 before and 1e-10
to 7e-10 now; random complex couplings, `maxm=16`, about 1.5e-8 before
and 6e-12 to 2e-11 now. On the PT chain the error went from 5.7e-6 to
5.5e-8. The sandwich was never worse in these runs. It costs one
contraction, 1 to 4 ms against 3 to 7 s for the pair. A failed
imaginary-time route now warns (`UserWarning`) naming the switch to
NH-DMRG, where it printed under `verbose` before.

## The 2026-12-19 check of the energy-filtered KPM

No number changes. A KPM call with `kpm_energy_truncate=True` (v3 and
"python") now checks its moments and warns naming `kpm_scale` when the
window is too small for the correlator, where it used to return a wrong
curve with no warning (`docs/known_issue_kpm_energy_truncation_window.md`).
The warning is a `RuntimeWarning`, and the numbers are kept as
`chain.kpm_window_certificate`. As first committed it fired on the
weight the filter removes from B|GS>, the change of its first moment or
the share of either vector it removes above 1e-3, or on the doubling gap
of the accelerated recursion above 3e-2. With those values the 6-site
Heisenberg chain, `<Sz_0 Sz_0>` at `delta=0.1`, was silent at the default
`kpm_scale=0.7`, where the curve was within 0.7% of ED on its own window,
and warned at 0.6 and below, where it was 9% to 51% off; at `delta=0.05`
it warned at 0.7 in 26 of 30 starts on v3 and 2 of 30 on "python", with
the curve 0.9% to 1.3% off. The tolerances that hold now, 3e-4 and
1.5e-2, and what they warn on are at the end of the next section. The filtered route also runs the check of
its first two moments against the exact ones, which warns naming
`kpmmaxm`, as on every other KPM route. On v3 the gap needs the extension
rebuilt (`python install.py --extension-only`). The numbers of the check after the filter of
`t_0` and `t_1`, the same day, are in the next section.

## The 2026-12-19 filter of t_0 and t_1 in the energy-filtered KPM

The curve of `kpm_energy_truncate=True` moves, on v3 and "python". The
route filtered the Chebyshev vectors from `t_2` on, so `mu_0` and `mu_1`
kept the weight outside the window while every later moment had lost it,
and the doubling formula carried that difference into every moment. It
now filters `t_0 = B|GS>`, `t_1` and the bra of a cross pair too, before
they give a moment or feed the recursion
(`docs/known_issue_kpm_energy_truncation_window.md`). With an exact
filter the curve is now ED on its window: on a 4-site Heisenberg chain
with a decoupled spin in a field of 20, `<Sz_0 Sz_0>` at `delta=0.1`,
where the window at `kpm_scale` 0.08 and 0.065 leaves 1.1% of the weight
out, the curve was 6.7% to 11% of the peak off ED on its window
(accelerated recursion) and 2.3% to 3.6% (full recursion), and it is
within 1e-12 now. At 0.05 the same call raised, since the filter wiped
out a later vector, and it now returns ED on the window with a warning.

How far the curve moves, as the largest difference of the curves before
and after relative to the peak, on the accelerated recursion at
`delta=0.1`, one start per backend:

- 6-site Heisenberg chain, `<Sz_0 Sz_0>`: 2e-3 at `kpm_scale=0.7`,
  inside the spread over starts (the error to ED is 0.4% to 0.75% over 20
  starts on v3), 2e-3 to 2e-2 at 0.65, 3e-2 at 0.6, and 6e-2 to 0.18 of
  the peak from 0.58 to 0.45.
- 10-site J1-J2 chain at J2=0.3, `<Sz_4 Sz_4>`: 1e-4 to 3e-4 at 0.7,
  1e-3 to 3e-3 at 0.6, 6e-3 at 0.5, 1.4e-2 to 2.4e-2 at 0.45, 4e-2 to
  7e-2 at 0.4, and 0.2 to 1.35 of the peak at 0.35 and 0.3, where the
  line at the window edges, up to 1.5 of the peak, drops to 0.17 to 0.3.
- 10-site spinless chain with first- and second-neighbour hopping and V,
  `<C_4 Cdag_4>`: 5e-5 at 0.7, 2e-4 to 7e-4 at 0.6, 1e-3 to 3e-3 at 0.5
  and 0.45, 5e-3 to 1.4e-2 at 0.4 and 0.35, 7e-2 at 0.3 and 0.11 at 0.25.
- 14 sites at 0.45, `<Sz_7 Sz_7>`, where 3e-6 to 4e-6 of the weight lies
  outside the window, single runs that moved both ways: at `maxm=32` the
  J1-J2 chain went from 0.6% and 0.4% off ("python" and v3) to 0.4%, and
  the Heisenberg chain from 1.7% and 3.6% to 1.5% and 2.6%; at `maxm=64`
  the J1-J2 chain went from 0.4% and 2.4% to 1.1% and 5.2%, and the
  Heisenberg chain from 1.7% and 5.2% to 1.9% and 3.4%.

Inside the band where the local filter removes weight in the window, the
curve does not always come closer to ED: of 25 single runs more than 1% off
before, 15 came closer and 10 moved away. Over 10 starts on v3 the
t-t'-V chain at 0.3 was 2.3% to 5.2% off and is 5.2% to 8.5% off now, the
J1-J2 chain at 0.45 1.2% to 2.1% and now 1.9% to 2.4%, and the 6-site
chain at 0.5 20% to 22% and now 23.5%; all of them warn, before and
after. The 6-site chain at
0.45 on the full recursion on v3 raises now. `kpmmaxm=8` on the J1-J2
chain at 0.7 does not move (13% and 11% off, the first warned).

The check reads the route's own filtered `mu_0` and `mu_1` now
(`weight_removed` and `first_moment_change` of
`chain.kpm_window_certificate`), and the doubling gap is zero for an exact
filter (1e-14 on the decoupled chain, 2.7e-2 to 6.5e-2 before). The
J1-J2 chain at 0.5 warned from then on, at 0.6% to 1.0% off, through the
change of `mu_1` (1.4e-3 to 1.8e-3); it was silent. With the tolerances of
that commit, 1e-3 on the first-moment readings and 3e-2 on the gap, the
6-site chain at the default `kpm_scale=0.7` was silent at `delta` 0.1
and 0.2, and at `delta=0.05` warned in 38 of 40 starts on v3 and 0 of 20
on "python", with the curve 1.0% to 1.2% off. The tolerances changed
again the same day (below).

The same day the author picked new tolerances for the two readings,
in two steps: `KPM_WINDOW_GAP_TOL` 1.5e-2 (was 3e-2) and
`KPM_WINDOW_WEIGHT_TOL` 3e-4 (was 1e-3), then 1e-4, after repeated runs
of the 14-site J1-J2 chain at `kpm_scale=0.45`, `maxm=32` on v3 were 0.5%
to 2.9% off and silent at 3e-4. No curve changes; more calls warn. With
1.5e-2 and 1e-4, over 611 runs and starts on 6 to 14 sites, the largest
silent error is 1.7%, and the only silent curves above 2% are on the full
recursion where `kpmmaxm` cuts the later vectors (11%), where 3.5% was
silent at the first values. The 6-site chain at 0.75 (2.9% off), the
14-site chains at 0.45 and the 14-site J1-J2 runs at 2.9% now warn, and so
do some curves 0.1% to 1% off (the t-t'-V chain at 0.4 and 0.45, the
J1-J2 chain at 0.5 and 0.6, the 6-site chain at 0.8, 10 of the 290 runs
within 1% newly at the step from 3e-4 to 1e-4). At the default `kpm_scale=0.7` the 6-site chain warns in every
start at `delta=0.05` on both backends and in a few starts on v3 at
`delta=0.1` (at least 2 of 80), and stays silent at `delta=0.2`. In the
same change the warning names `kpmmaxm` first when the gap fires alone,
the certificate is set to None at the start of every correlator and
distribution call of the chain, DMRG and ED, and the readings apply t_1
by density matrices, as the route does, where a sketched t_1 moved
`first_moment_change` by up to 2.1e-5 on v3 at 14 sites.

## The 2026-12-19 states of another backend, chain or storage

A state may now meet a chain other than the one that made it, and it is
converted where it enters (`mpsinterop.py`, `docs/development.md` 4.18),
exactly except that a dense state enters a sector by its projection,
compressed at the chain's cutoff (a ground state of 100 sites at maxm 64
with 3e-8 outside lowered its energy by 1.3e-6 of -44 doing so). No
number computed from a state on its own chain changes. What
raised now returns, and one call that ran now raises:

| Call | Was | Now |
|---|---|---|
| a v3 state on a `"python"` chain, or the reverse (`dot`, `vev(wf=)`, `+`, `set_gs`, ...) | `TypeError` or `AttributeError` | the state is converted, the numbers of ED to 1e-8 |
| a sum of states of two chains with the same sites | `ValueError` | the sum |
| the overlap of a state of a conserved sector with a dense state on v3 | segmentation fault, the process killed | the overlap |
| a state of a copy of the chain, of another chain, or of the same sector set again, in `vev(wf=)`, `A*wf`, `set_gs`, `evolve_and_measure(wf=)` | `ValueError` "belongs to a different site set" | converted |
| a state of another sector in those calls | `ValueError` "belongs to a different site set" | `ValueError` naming its weight outside the chain's sector |
| a dense state on a chain with a sector (`set_gs`, `vev(wf=)`, `A*wf`) | `ValueError` | taken into the sector, projected, when its weight outside is below 1e-6 of the norm squared, `ValueError` naming the weight above it; `import_mps(wf, project=True)` projects |
| `load_state` on a chain with a sector | `ValueError` "dense sites only" | the dense state, which `set_gs` takes into the sector |
| a state of a chain with other sites of the same dimension (a spin-1/2 chain and a spinless fermion chain) on v3, `dot` | a number | `ValueError` |
| `setup_python()`, `setup_cpp(3)`, `setup_julia()` after a solve | the ground state dropped, the next read solved again from a random start | the next read solves again, from the state of the old backend |

After a backend switch `gs_energy()` is still a solve of the new backend,
now warm: within 1e-13 of a cold solve on the chains measured, and
converged from the first sweep. A v2 state still stays in its own
session, with a `NotImplementedError` naming the array bridge, and a
switch from v2 drops the state with a `RuntimeWarning`.

## The 2026-12-19 split evolution as the default of submode="TD"

`submode="TD"` on v3 and `"python"` now computes its time series from two
states evolved to half of the time each, B|GS> one way and A^dagger|GS>
the other, and takes their overlap (`split=None`, the default, the
author's pick; `timedependent.split_series`, `docs/development.md`
4.8a-ter). Before, one state was evolved to the full time. It applies to
a Hermitian H with terms and to `tevol_method` "TDVP", "AUTO", "TDVP_CBE"
and "TDVP_GSE"; with "TEBD" or "MPO", on v2 and on `julia_live` the old
route runs, as before. `split=False` gives the old numbers. AUTO on a
nearest-neighbour chain was TEBD and is now two-site TDVP.

Where the bond dimension is not truncated the curve moves by rounding of
the time step: 7e-9 and 1.3e-8 of the peak (v3, `"python"`) on the 8-site
J1-J2 chain at maxm 64 (J2 = 0.3, Sz_c Sz_c, delta = 0.1), 1.3e-10 and
3e-11 on the 4-orbital Hubbard chain at U = 2 (C_c Cdag_c). Where it is
truncated the curve moves by the difference of the two truncations, on 12
sites: 6.7e-3 (maxm 16) and 6.6e-4 (maxm 32) of the peak on J1-J2, 1.3e-2
and 1.4e-4 on the interleaved Hubbard chain of 6 orbitals, and 4.4e-4
for the non-adjoint pair Sz_c Sz_{c+1} of the nearest-neighbour
Heisenberg chain at maxm 32, the same on both backends. Against ED the new curve was closer in most cells of the
measurement and further in some, most on the Hubbard chain at small maxm
(0.61 against 0.41 of the peak at maxm 8 on 6 orbitals, 0.65 against
0.53 at maxm 16 on 12), where `split=False` is the better choice. A pair
of a real H takes about half the time.

## The 2026-12-19 KPM kernel on mode="ED"

No number changes. `get_dynamical_correlator(mode="ED", submode="KPM")`
now takes `kernel=`, `hodc_order=` and `hodc_eta=`, as the DMRG route does,
where it raised a `TypeError` (`edtk/dynamics.py::dynamical_correlator_kpm`,
`algebra/kpm.py::dm_vivj_energy`). The width of the `"hodc"` kernel is
rescaled as on DMRG, so the two solvers give the same curve: on a 6-site
Heisenberg chain they agree to the level of the default Jackson kernel,
and with `hodc_order=1` and `kpm_n_scale=2` the ED curve is the exact
Lorentzian to 2e-4 of the peak on 8 sites (`tests/test_kpm_ed_kernel.py`).

## The 2026-12-19 zp mesh for a general density of states

No number changes. `wilsonchain.star_levels` and `wilson_chain` take
`mesh="zp"` with a `dos`, where they raised `NotImplementedError`, and
`sharedbath` takes a nonlocal ratio that depends on w on that mesh, where
it raised `ValueError`; `dos=None` on either mesh and `mesh="mean"` give
the same arrays as before. One case now raises where it was silent: a
`dos` whose integral over an interval of the mesh is negative raises
`ValueError` on both meshes. Before, that interval was dropped without a
word and the check after the loop could never fire
(`wilsonchain.py`, `tests/test_wilsonchain_zp_dos.py`).

## The 2026-12-19 STM spectrum with a gap by NRG (Route A)

`ysr.get_stm_spectrum(fc, es, submode="NRG")` on a chain with a gap now
returns, where it raised `ValueError` ("a normal metal only"). It takes
Route A of `docs/nrg_pairing_plan.md` (`nrgpairing.chain_stm_spectrum`)
when the builder of the chain records a flat band with the pairing on
every Wilson site and spins coupled by exchange: `kondo_chain` with a
spin 1/2, and `spin_chain_on_metal` with one spin on one lead. The curve
is in the units of the other routes of `get_stm_spectrum`, the chain's
own normalization, and the twists start from the z of the chain. Every
other chain with a gap still raises, now with a message that says what
its record lacks (a spin above 1/2, several leads, a band given by hand,
an island, a surrogate bath), and so does `head="dmrg"` with a gap. The
DMRG head of `nrgmps.get_stm_spectrum` still raises with a gap.

Two results move by rounding. `nrgpairing.pairing_poles` and
`pairing_spectrum` take `su2="auto"` by default and run on spin
multiplets at zero field: against the abelian labels the resolvents
moved by 1.6e-13 of their largest value, the three part weights by
9e-15 of the sum rule and the binned curves by 5e-13 of their peak
(`tests/test_nrg_pairing_su2.py`); `su2=False` gives the old numbers.
`nrgspectral.impurity_poles` with `env_eps=` on a shell with the spin
symmetry now runs on multiplets instead of falling back to the abelian
route with a warning, with the same poles to rounding.

## The 2026-12-20 review of Route A: the record of the chain, the lines and the keep check

Four calls that returned a number now raise. The NRG routes that rebuild
the model from what the builder of the chain recorded refuse a chain
whose Hamiltonian is no longer the one the builder set
(`ysr.check_built_hamiltonian`): `get_stm_spectrum(submode="NRG")` with
a gap, the same call with `head="exact"` at Delta = 0, and the twists of
`nz > 1` (`nrgmps.twin_chain`). Before, after `set_hamiltonian(h + X)`
with X a potential of 0.2 on the first Wilson site, a field of 0.05
along x on the spin, a chemical potential of -0.1 on the chain or the
pairing added twice, the NRG returned the curve of the recorded model to
the bit, while ED moved by 0.5 to 1.4 of its peak; a chain with a record
copied by hand passed too. The same Hamiltonian set again as a new object
passes, by its zero difference in canonical form. `kondo_chain` refuses
a complex Delta, which built a pairing term that is not Hermitian, and
Route A ran at its real part. `pairing_poles` and `cluster_pairing_poles`
refuse `adaptive=`, `dz=`, `seed=` and `wilson_dz=`.

One call that raised now returns: `spin_chain_on_metal` with one spin on
one lead in the order "comb" or "sides" takes Route A, with the spins by
label, as in the linear order.

Three results change. At T = 0 the public call draws the subgap lines by
default, as Lorentzians of half width 0.02 (max(es) - min(es)), the
default of the ED route of `get_stm_spectrum`, which now also takes
`delta=` there; before, the curve was 0 inside the gap while the lines
carried 8% of the sum rule. A run with no coupling to the bath in its
arguments (JK = 0 and no Ising part, tD = 0 for a cluster) has E_sub None
and no warning of the edge, so `converged` is True; before, it warned
that no state of the other parity is bound. And `keep_check=True` is the
default of `pairing_spectrum` and of the public route: the run at keep/2
costs about a third more and warns, naming keep, when E_sub_mean moves
by more than `KEEP_SUB_TOL` = 1e-4 Delta. On five truncated runs the
change at keep/2 was 1.6 to 57 times the error against keep 2000, and at
keep 1000 it was at most 1.9e-6 Delta on nine models; the four runs the
review of phase 2 found silent (errors 2.6e-4 to 6.7e-2 Delta) now warn.
The curve itself does not move.

## The 2026-12-20 STM spectrum with a gap by NRG on any band (Route B)

Two calls that raised now return. `ysr.get_stm_spectrum(fc, es,
submode="NRG")` on `spin_chain_on_metal` with one spin on one lead given
by hand (`wilson=(eps, t)`) with a gap raised ("a band given by hand");
it now runs Route B of `docs/nrg_pairing_plan.md`, the physical chain
with the labels (Q mod 2, 2Sz), once on the sites of the chain, whatever
its eps_n, and agrees with ED of a short chain to 4e-14 of the peak. The
twists do not apply there: `nz` is None by default, 4 on a recorded band
as before and 1 on a lead given by hand, where a larger `nz` raises.
`nrgpairing.pairing_spectrum(wilson=(eps, t))` with |eps_n|/|t_n| above
`EPS_ROUNDING` raised in `rotated_chain` under `route="auto"`; it now
takes Route B with a warning, and `route="A"` still raises. No result of
Route A or of the normal NRG moves: without a pairing `nrgsu2` and
`nrgspectral` give the same arrays to the bit.

## The 2026-12-20 adaptive broadening on spin multiplets

`nrgspectral.impurity_poles` and `impurity_didv` with `adaptive=True` on
a shell with the spin symmetry now run on multiplets at `su2="auto"`,
with one, two or three baths, as they do without adaptive. Before, they
warned and took the abelian route. The poles and their sensitivities are
those of the abelian route to rounding: 9e-15 to 3.8e-13 of the
resolvents of W and of W r on the test clusters, keep 120 to 1000, so the
curves move only by rounding, and the warning is gone. `su2=True` with
`adaptive=True` no longer raises. Without `adaptive` no array moves: the
fixed routes, abelian and on multiplets, Route A and Route B, give the
same arrays to the bit.

## The 2026-12-20 adaptive broadening on the TASK side

Calls that raised now return. `nrgmps.get_stm_spectrum(head="dmrg",
adaptive=True)`, which `ysr.get_stm_spectrum(submode="NRG")` reaches by
default, raised `ValueError`; and `nrgclustermps.tail_poles`,
`head_tail_poles`, `cluster_poles` and `cluster_didv` raised `TypeError`
on `adaptive=True`. They now give every pole of the tail and of TASK its
own width: the tail carries its slopes from the block matrix of dH/dx at
the hand-over, which gives the exact route to 1.6e-12 on a complete
basis, and a TASK pole takes the slope of its Ritz state when its
residual is below five of its widths (`zaverage.GATE_WIDTHS`), and the
fixed width otherwise. On three spins on a metal the head and the tail
are 0.018 to 0.020 of the peak off the exact route with adaptive
broadening, against 0.008 with the fixed kernel. The Krylov stop of an
adaptive call on the cluster route reads the change of the adaptive
curve, so it takes more blocks than the fixed one, up to nkry, and warns
naming nkry where the fixed one was silent. `zaverage.stm_poles(slopes=True)` and
`zaverage_stm_spectrum(adaptive=True)` are new. `dz=` and `seed=` given
by hand to the cluster route are still refused, since the route builds
them. Without `adaptive` no array moves: the spin route, the cluster
route, its deferred TASK and the key of a TASK result give the same
arrays to the bit (4348 arrays against master).

## The 2026-12-20 edge of adaptive TASK broadening

Adaptive results of the TASK side move; nothing moves without
`adaptive`. A TASK pole at or above the largest hopping of the Wilson
chain of the head (`zaverage.EDGE_HOPPINGS` = 1 of it; of the whole
chain in `zaverage_stm_spectrum`) now keeps the fixed width b, so the
lines above the band edge of a head are no longer drawn narrow, and up
to 2 to 3 times too tall. The Krylov stop of an adaptive call now
broadens with the omega0 of the result, where it took the smallest TASK
pole, so it stops at other blocks: on the test dimer of the cluster
route at nkry 90 all four twists stop at 35 to 50 blocks, 1.2e-5 to
8.1e-5 of the peak off 120 blocks at every energy, where before two
stopped 0.18 and 0.11 off and two ran to the cap. The windows of the
pinned lines below the edge do not move (the same to four digits on the
Zeeman step and on the head of three spins). The key of a TASK result with
slopes holds omega0 now, so a deferred TASK saved before this change is
refused by `finish_task`.

## The 2026-12-20 adaptive broadening by default

`nrgspectral.impurity_didv`, `nrgspectral.stm_spectrum`,
`sharedbath.shared_bath_didv` and `ysr.get_stm_spectrum(submode="NRG")`
take `adaptive="auto"` by default: every pole of the curve gets its own
width for nz >= 2 wherever the route carries the slopes
(`nrgspectral.adaptive_route`). One twist keeps the fixed kernel, and
so do a gapped bath and the pairing of Route B, where adaptive
broadening is not defined, all with no warning; `shells`, `device` and a
chain given by hand without `wilson_dz` keep it with a warning that
names `adaptive`. An odd nz takes adaptive broadening with no comb and a
warning that asks for an even nz. `info["adaptive"]` of the three
nrgspectral functions says which kernel ran (the ysr route returns no
info). The default nz is now 16 for `impurity_didv` and
`shared_bath_didv` (it was 8) and 8 for `stm_spectrum` (it was 4), since
the comb of a narrow line stayed above `COMB_TOL` at the old nz. So
every default call of these three moves. `ysr.get_stm_spectrum(submode=
"NRG")` keeps nz = 1, where nothing moves, and moves with nz >= 2.
`adaptive=False` with the old nz gives the old curves bit for bit.
`nrgclustermps.cluster_didv` keeps `adaptive=False`, and on the DMRG
head (`head="dmrg"`) of `ysr.get_stm_spectrum(submode="NRG")` and
`nrgmps.get_stm_spectrum` "auto" takes the fixed kernel: their adaptive
curves rest on the gate and the edge rule of TASK, measured on one chain
and one head, and wait for a measurement at production sizes, which is
open (`adaptive=True` asks for them).

The moves, measured at the default keep as the largest change over the
peak of the old curve (phase 5 of `docs/adaptive_broadening_plan.md`):

| model | change | the new curve against the reference |
| --- | --- | --- |
| resonant level at -50 Gamma | 2.7 | rms 0.73 → 0.22, peak 0.20 → 0.76 of the exact one |
| the same at T = Gamma/2 | 2.1 | rms 0.65 → 0.13 |
| resonant level at -10 Gamma | 0.62 | rms 0.29 → 0.14 |
| resonant level at -3 Gamma | 0.12 | rms 0.067 → 0.059 |
| resonant level at the Fermi level | 0.018 | rms 0.017 → 0.014 |
| Kondo peak of an Anderson orbital, B = 0 | 0.016 | the same within keep, 0.036 and 0.037 |
| the orbital in a field of 10 and 100 T_K | 0.05 | rms 0.029 → 0.026 and 0.068 → 0.048 |
| the orbital with an exchange to a second spin | 0.07 | rms 0.094 → 0.056 |
| `stm_spectrum`, Kondo spin in a field of 10 T_K | 0.08 | rms 0.080 → 0.041 |
| the same at 100 T_K | 0.33 | rms 0.160 → 0.058, peak at 1.14 B → 1.01 B |
| `stm_spectrum`, two spins | 0.23 | rms 0.279 → 0.161 |

The rows at -10, -3 Gamma, the Fermi level, 10 T_K and the Kondo spin at
10 T_K were read at the old nz with the adaptive kernel; twice the nz
moves an adaptive curve by at most 0.1 of its peak. A default call of
`impurity_didv` at keep 2000 costs 2.9 to 3.9 times the old one at T = 0
(nz doubled, the slopes and the cells) and 1.50 to 2.13 times the peak
memory; one of `stm_spectrum` at keep 400 costs 8 to 9 times (13.3 and
18.4 s against 1.5 and 2.4 s) and 3.7 to 4.3 times the memory. At
T = Gamma/2 (keep 2000, 1160 biases) it took 292.6 s against 31.2 s,
of which 44% was the comb at 2b, which convolved every twist with the
tip a second time. The comb at T > 0 is now taken on the curves without
the tip, which bounds the comb of dI/dV since -f' only averages, and
the run at keep/2 of `keep_check` takes no certificates: the same call
now takes 169.6 s against 31.1 s (5.5 times), and 277.8 s with
`keep_check`. The comb number at T > 0 moves with it, a certificate and
no curve: 0.030 on that level, against 0.020 with the tip.

Two more things move with it. `thermal_didv` with `sens` convolves with
the tip only the poles narrowed below max(THERMAL_FAR b, NARROW_FLOOR) T
above THERMAL_FAR T and reads the others as they are, which moves an
adaptive curve at T > 0 by up to 1.9e-3 of its peak on one twist (that
of a pole read as it is is at most 2.5e-3 of its own peak) and makes it
2 to 6 times faster. And `narrowest` reads the poles narrowed below b/2
only, with a width of at least 3.53 T at T > 0, so it no longer warns on
every coarse grid; it warns where a narrowed line falls between two
points of es, which a default call on a log grid of 60 points from 1e-8
to the band edge does for the lines near the band edge.

## The 2026-12-20 kernel of adaptive broadening on numba

The kernel with one width per pole (`ysrtk/zaverage.py`, the curves of
every NRG route with adaptive broadening) is summed by a numba loop at
2^16 entries or more, with the operations of the NumPy route in the same
order. On a processor without AVX-512 nothing moves (the default calls of
`impurity_didv` at T = 0 and T > 0 are the same to the bit). Where NumPy
takes its AVX-512 exp and log, a curve moves by rounding, 1.4e-16 to
1.7e-15 of its peak on six synthetic cases on a Xeon Gold 6148.

## The 2026-12-20 operators that keep the fermion parity in the exact NRG

`nrgspectral.spectral_poles` and `nrgsu2.spectral_poles` (and every
route on top of them: `impurity_poles`, `chain_poles`) now give an
operator that keeps the fermion parity the weights of the commutator,
(p_b - p_a) |<a|O|b>|^2, with its two halves in `parts`, where it had the
weights of the anticommutator, (p_a + p_b) |<a|O|b>|^2. An operator is
of that kind when the charge of its shift is even, so a spin (S^z, S^+)
or a density or pair operator put by hand on a `StartShell`. No builder
of the repository made such an operator before (all of them have charge
shifts of one, and their poles are the same to the bit on 27 calls), so
only a hand-built shell moves: its `by_operator`, `omega` and `weight`
are now chi''(w)/pi, while `total` still counts both halves and keeps
the sum rule of the anticommutator.

## The 2026-12-20 charge, orbital and cross spectra of the exact NRG

New calls, which change no number of the calls that existed: the poles
of the spin and tip routes are the same to the bit on 336 arrays (spin
and tip shells, chain and dimer, abelian and multiplets, raw and binned,
T = 0 and T > 0). What can move is a shell built by hand:

- On spin multiplets (`nrgsu2.multiplets`) an operator that keeps the
  fermion parity and changes 2Sz by 0 is a spin scalar (rank 0) when
  its blocks rebuild as one, and the q = 0 component of rank 1
  otherwise. Before, every such operator was taken as rank 1, so a
  scalar (a density, a pair, tau) failed the rebuild and `su2="auto"`
  took the abelian route; it now takes the route on multiplets, with
  the same poles to rounding (5e-14 of the resolvent on the tests).
- The Curie weight of the pm component of a pseudospin (`_curie`, the
  static susceptibility and the T > 0 curve of kind "chi") subtracts
  |<O>|^2 of the raising operator. It is zero for S^+ and eta^+, which
  change the labels, so nothing of the spin route moves; a hand-built
  operator that keeps the labels and has a mean moves.

New refusals: `fermion_impurity_shell` refuses an entry of spins= (or
charges=, orbitals=) that does not hold both components of its
pseudospin, where a spin without "S+" used to give a zero spectrum of
S^+; `stm_spectrum` refuses operators="spins" as it refuses "spin";
`structure_factor` refuses a spin with no position. The warning of a
free moment no longer names an empty spin.

## The 2026-12-23 excitations and windows of infinite chains

`vev` of an odd number of fermionic operators is 0 on an infinite chain. In
the topological phase of the Kitaev chain it was 0.496 for C, since the solver
ends in a superposition of the two parities. `overlap` of two states that
differ only by the fermion parity is 1 there, where it was between 0 and 0.23
(`tests/test_audit_2026_12_23_parity18.py`).

The excitations of a fermionic infinite chain that change the fermion
parity now carry the Jordan-Wigner string, in `excitation_energies`,
`excitation_gap`, `spectral_weights` and `dynamical_structure_factor`,
on `"python"` and v3. Without the string the band of a chain with an odd
number of fermions per cell came at k + pi, and the gap of a paired
chain was that of two walls:

- SSH chain at half filling (t1 = 1, t2 = 0.3): from 0.700 to 1.300 at
  k = 0, and from 1.300 to 0.700 at k = pi.
- Filled band (t = 1, mu = 3): from 1 to 5 at k = 0, and from 5 to 1 at
  k = pi.
- Kitaev chain (t = Delta = 1): the gap goes from 4 to 2 at mu = 0, and
  from 3.112 to 1.5 at mu = 0.5, the values of Bogoliubov-de Gennes. In
  the trivial phase (mu = 3) the gap stays at 1.0 and its branch moves
  by pi in k.

Spin chains, and cells with an even number of fermions, move by
rounding. A chain whose H has densities only, with no hopping and no
pairing, keeps one set of levels without a string. The pinning tests are
in `tests/test_audit_2026_12_23_infexc.py`, for instance
`test_ssh_levels_are_the_band_at_their_own_momentum` and
`test_kitaev_topological_band_is_the_quasiparticle`.

A fermionic state is first cut to the bond directions that its solver
resolves. On v3 a full band solved at `maxm=3` gave a spurious level
2.0003 at k = 0, where the exact one is 5, and it gives 5 now
(`test_bond_dimension_above_what_the_state_needs`). A state whose
fermion parity can only be read loosely gives a RuntimeWarning.

`spectral_weights` returns the branches of the parity sector that the
operator reaches. An operator that keeps the parity (`N`, `Sz`) no
longer lists the odd levels, whose weight is zero. A fermionic operator
(`C`, `Cdag`) raised ValueError and is now answered: the weights are
those of A(k, w), and the total is 1 - n(k) for `Cdag` and n(-k) for
`C`. It still raises on a chain with no fermionic site. On v3 these
readers now take the Python kernels on the ground state of v3, which
moves a spin chain by rounding.

`td_dynamical_correlator` of a fermionic operator at t > 0 had an error
linear in t on both backends, 3.4e-2 at t = 0.4 on a dimerized chain,
for any window. It is 3e-8 now (`maxm=20`, `n_window=6`). A topological
state, whose bonds do not have a fermion parity, is still refused with a
RuntimeError. For spins S(x, t > 0) moves too, since the window now
carries the Schmidt matrix of its right edge: from 3.3e-3 to 3.8e-8 off
on `"python"` for a dimerized XX chain (`n_window=4`, t = 1.5), and from
2.0e-3 to 1.0e-8 off when `maxdim=12` cuts a bond dimension of 24. The
same change on v3 agrees with the exact curve to 1e-6 in the tests. The
values at t = 0 do not move. `window_total_energy` is now the Rayleigh
quotient of the evolved state (`tests/test_audit_2026_12_23_window.py`).

Smaller changes of the infinite chains:

- The excitations of a fermionic chain whose ground state did not converge
  are read on fewer bond directions. A hole of energy 5 came out at 3.07 to
  4.93 in about 1 percent of the starts of a full band at `maxm=3`.
- `local_excitation_gap(window>0)` on `"python"` gave -15.11 when the
  energy of the block was positive (a transverse-field Ising chain with
  a constant of 4 per site), and gives 2.0728 now, the value without the
  constant.
- `gs_energy()` with `gs_method="idmrg"` on `"python"` returned None at
  `maxiter=2` and 3, and now returns the energy per site, about -2.12685
  on a transverse-field Ising chain at twice its critical field, where
  the exact value is -2.1270888.
- The noise phase of iDMRG with a complex wavefunction had one factor of
  the split conjugated, on both backends. Only the path to convergence
  changes, so the final energy can differ slightly. A real wavefunction
  is not touched, but on v3 a real H can also give a complex one.
- `kpm_finite` raises a ValueError that names `n_window` when the window
  is too short for DMRG (below 3 sites on v3, 1 site on `"python"`). It
  raised an AttributeError before.
- The grouped VUMPS, the static observables of iDMRG on v3 and the v3
  window contract site by site, and move by rounding only
  (`tests/test_audit_2026_12_23_infperf.py`).

VUMPS on `"python"` and v3 solves its inner problems only as far as the
state of that iteration needs, and it ends a bond dimension when two
converged starts agree. The converged energies are the same, and the
solves are faster on every chain that was timed. A state that did not
converge can move, by the spread between its random starts.
`vumps_nrestarts` is now the largest number of starts at the final bond
dimension, where it was the exact number (its default is still 4).

The flag `converged` of v3 was wrong for unit cells of three or more
sites. One gauge check of the sequential solver used the bond matrix of
the wrong bond, so the mismatch stayed at 1.3 to 1.4, the solve ran all
its 200 iterations, and the chain was reported as not converged. The
energy was right to 3e-11. The solve now stops when it is converged and
says so
(`tests/test_audit_2026_12_23_vumps.py::test_sequential_solver_gives_the_free_fermion_energy`).
The effective Hamiltonian of the excitations is built in stacks of
vectors, and the levels move by rounding (1.6e-13).

`gs_method="idmrg"` refuses a cell of more than 2 sites
(NotImplementedError) and `maxiter` below 2 (ValueError) before the
solve starts. On v3 both ended the whole process with no Python
exception, also when the first call was `vev`
(`tests/test_audit_2026_12_23_cpp10.py::test_idmrg_refuses_what_it_cannot_solve`).
No number moves.

`td_dynamical_correlator(connected=True)` on a one-site cell reads the
background at each of the two sites of the cell that iDMRG uses. It took
the value of the first site for every x, on `"python"` and v3. A Neel
state then kept a static error of 0.48 at every odd x. This is a false
peak at k = pi and zero frequency, 1.357 for 0.0003 on an Ising-like
chain. A state with the same average on every site does not move
(`tests/test_audit_2026_12_23_inf11.py::test_connected_window_correlator_of_a_neel_state`).
`vev` and `correlator` read only the first site of that cell. They keep
their numbers, and give a RuntimeWarning when the two sites differ by more
than 1e-2 (`::test_a_neel_state_on_a_one_site_cell_warns`).

`apply_operator` with `gs_method="vumps"` gave wrong states in two cases.
The first one is a two-site cell on v3, with an operator that changes the
norm. Its `.eta` was the square of the norm per cell, and the correlators
of the returned chain lost one factor of `eta` for every cell boundary
that they cross. A `vev` and a unitary operator were right
(`tests/test_audit_2026_12_23_inf12.py::test_norm_of_an_entangling_operator_on_a_two_site_cell`).
The second one is a state solved at a `maxm` above the bond dimension that
it needs, as a product state or a chain of dimers, on both backends. Bond
directions without weight entered the transfer matrix, and `.eta`, `vev`,
`correlator` and `overlap` of the returned chain could be wrong. On a
product state at `maxm=3` the ratio of `.eta` to the exact one was 2.32.
These directions are now cut first, also for `overlap` and `summps`
(`::test_apply_operator_to_a_product_state_at_a_larger_bond`). The ground
state that the chain holds does not change.

VUMPS on `"python"` solves cells of three or more sites, and couplings
beyond the next cell, when their bonds carry different numbers of terms.
It raised a RuntimeError at the first bond dimension
(`::test_free_fermions_with_bonds_of_different_range`). A bond dimension
below `maxm` that fails no longer ends the run on `"python"`, since it
only gives a start.

VUMPS on `"python"` solves a real H in real numbers from `maxm=32` on,
after the real and the complex solve agreed at the small bond dimensions.
The state is not the old one bit for bit. On the Heisenberg chain with two
sites per cell at `maxm=32` the energy moved by at most 1.2e-12 in two
draws, and by 7e-7 in a third one that did not converge.

## The 2026-12-23 real-time, TDZ and imaginary-time results

The default step of `submode="TD"` and `"TDZ"` follows the energy of the
lines. `dt=None` is now the default, on DMRG and on ED, and it takes the
largest of 0.1, 0.05, 0.025, ... with dt times the reach not above one.
The reach is the energy scale of the lines of the pair
(`timedependent.excitation_reach`). A reach up to 10 keeps dt = 0.1, so
these spectra do not move. Above it the old step folded the lines to
wrong frequencies: on 6 sites the error goes from 4.85e-3 to 4.9e-4 of
the peak at J = 10, and from 0.92 to 1.2e-3 at J = 30. A step given by
hand is kept, with a RuntimeWarning when dt times the reach is above
1.5. A call that gives `nt` alone keeps the number of steps, so its
total time gets shorter with the step. On a truncated state the smaller
step costs no accuracy: 12 sites at `maxm=12` are 5.2e-2 off with every
step.

TDZ picks its contour angle. `alpha0=None` is the default, and it is the
smaller of 0.1 and a cap that comes from the reach and from the total
time. At the fixed angle a smaller delta lost the lines at high energy.
On 6 sites the errors at delta = 0.1, 0.05 and 0.025 go from 2.9e-3,
1.4e-2 and 1.0e-1 of the peak to 2.7e-3, 2.6e-3 and 2.2e-3, close to
those of TD without prediction. An `alpha0` given by hand is used as it
is. TDZ warns, naming `alpha0`, when the last order of its expansion moves the
curve by more than 3e-2 of its peak.

`factor>1` in TD, in TDZ and in the real-time S(k, w) of an infinite
chain shifted the lines: a line at w = 10 came 0.046 too low at
`factor=10`. The error of an ED TD spectrum was 3.6e-2 of the peak at
`factor=2` and 5.6e-2 at `factor=10`, and is 2.4e-3 at every factor
(`tests/test_audit_2026_12_23_spectral2.py::test_oversampling_keeps_the_line_in_place`).

On `"python"` the two-site TDVP of a Hermitian H passes a bond at the
end of the chain that has its full dimension by QR alone, since the two
exponentials there cancel. The step is the same one (the test bounds the
difference by 1e-7 of the state), so a spectrum moves only by the
rounding and the truncation of the later steps.

`kpm_extrapolate=True` keeps the computed moments, and only the
predicted ones are clipped. The moments were clipped in absolute units,
so a pair with <B^2> above 1 lost weight: the staggered spin of an
8-site chain has <B^2> = 6.153681 and its curve integrated to 1.137. The
curve now holds the weight and scales with the operators
(`tests/test_audit_2026_12_23_evolve.py::test_extrapolated_kpm_keeps_the_weight`).
A pair with complex moments raises NotImplementedError. The KPM inside a
conserved sector follows the same rule. For a pair that changes the
charge it clipped in absolute units, so with the operators multiplied by
1e-3 the complex moments were not seen, and the call returned a curve
0.10 of the peak off. It is refused now at every scale
(`tests/test_audit_2026_12_23_hunt5a.py::test_extrapolation_in_a_sector_does_not_read_the_norm`).

`evolve_imaginary_time(shift="ground")` follows the lowest level that
its start holds. Before, a start with no weight on the ground state was
driven to the top of its sector at long times. An 8-site Heisenberg
chain at Sz = +1 gave `<H>` = -2.813605 at tau = 100 and -0.485187 at
tau = 1000, where the level is -2.982240, and 6 fermionic sites with
N = 2 gave -2.978634 and +1.97, where the level is -3.048917. Both now
end in the level. Two limits stay. With `nsteps=16` at tau = 100 the
rounding lets the ground state of another sector grow with no warning,
and `<H>` ends up to 2e-4 below the level. With `nsteps` of 2, 4 and 8 it
is right there. A start that reaches the ground state only through
several small admixtures can stop at an upper level.

A start without the ground state now keeps it out for the whole run. It
came back when the state passed to another level at a late time. Three
spins, a dimer in its triplet and a free spin that turns in its field,
ended at `<H>` = -3.1 at tau = 115.2 on v3 and `"python"`, with no
warning, where the exact value is 0.9
(`tests/test_audit_2026_12_23_hunt5b.py::test_a_late_turn_does_not_bring_back_the_ground_state`).
`mode="ED"` had the same defect by rounding. A tilted ferromagnet is an
eigenstate of the 6-site Heisenberg chain at 1.25, and gave -2.493577 at
tau = 100. It stays at 1.25 now. Above 2000 states in one symmetry block
the ED run cannot take the levels apart, and it warns.

`exponential()` and `evolve_WF` on v2, v3 and `"python"` take steps of
order 8, with a number of steps set by the bandwidth of H. The old short
steps moved the state by less than the cutoff, and the truncation then
removed the move. Two trimers with a link of 0.005 transferred no spin
at all in T = 2, where the exact value is 1.695304e-5. An 8-site Neel
state at `cutoff=1e-8` did not move in T = 0.5, where the staggered
moment changes by -0.8136644. At the default cutoff the old error was
6e-5 to 1e-4. Both now follow the dense evolution
(`test_exponential_keeps_a_weak_bond`,
`test_exponential_at_a_loose_cutoff`). An `nt0=` that is too small for
the bandwidth is raised with a RuntimeWarning, `nt=` multiplies the
number of steps, and `evolve_WF` takes its times in any order.
`julia_live` keeps its second-order steps. The bound on the bandwidth
now counts the size of the local operators. Without it `nt0=` could be
too small for large spins: four spins 5/2 with an Ising coupling had an
error of 0.43 in the overlap at `nt0=6` and of 4.3e4 at `nt0=3`, with no
warning
(`tests/test_audit_2026_12_23_hunt5b.py::test_exponential_with_few_steps_on_large_spins`).
Spins 1/2 do not move.

The default time step of `get_krylov_spectrum` on DMRG is a first guess
from the terms that move the state, and the call checks it on the levels
that it finds
(`tests/test_audit_2026_12_23_hunt5a.py::test_krylov_levels_follow_the_units_of_h`,
`tests/test_audit_2026_12_23_lindblad10.py::test_magnons_far_above_the_ground_state_are_warned`).
It makes at most one more run, at a step that suits the levels. A
`StepWarning` says when the step of the result does not suit them, or when
several levels lie close to each other and far above the lowest one, where
no step separates them. In a strong field the first magnon was wrong with
no message. On 6 spins 1/2 with J = 1 and a field of 10 along z it was
0.13 J off on `"python"` and 0.025 J off on v3 at dt = 0.5. It is now
7.9e-3 and 4.0e-4 J off, with the warning. At a field of 20 it goes from
0.53 and 0.45 J to 5.7e-2 and 1.6e-2 J, with the warning. For the field
along x it stays worse. It goes from 0.10 to 0.063 J on `"python"` and
from 0.097 to 0.039 J on v3 at a field of 10, and from 0.33 to 0.26 J and
from 0.23 to 0.22 J at 20, all with the warning. At a field of 5 along z
it is 7e-5 J off on `"python"` and 8e-6 J on v3, with no warning. A given
`dt` is kept and can warn. The checks are in `chain.krylov_certificate`,
and `mode="ED"` does not change.

The default time step of the Lindblad spectrum
(`Lindblad_Chain.get_spectrum`) on DMRG follows the terms that relax the
populations
(`tests/test_audit_2026_12_23_hunt5a.py::test_lindblad_spectrum_follows_the_units`).
A dephasing jump, a field along z and an Ising coupling count with a tenth
of their size. They shortened the step before, and the evolution did not
reach the steady state. On a 4-site XX chain with a dephasing of 10 the
error of `<Sz>` goes from 0.21 to 3.6e-6, and on 4 spins in fields of 20
from 0.66 to 1.7e-3
(`tests/test_audit_2026_12_23_lindblad10.py::test_a_strong_dephasing_does_not_shorten_the_step`,
`::test_strong_fields_do_not_shorten_the_step`).

The steady state is now certified by the ratio of |lambda_0|, which is
zero in the exact spectrum, and the slowest decay rate. Above 1e-3 the
default step is made longer once, and a `SteadyStateWarning` is given
when the ratio stays above. On 4-site XX chains with a ZZ coupling V, a
drive at the ends and dephasing, the error of `<Sz>` goes from 3.1e-3 to
1.2e-4 at V = 4, and from 0.24, with no message, to 2.6e-3 at V = 10,
where the call warns that the norm grows. The results at V = 0.5 do not
move. A given `dt` is kept and can warn. The ratio is in `lc.certificate`
(`::test_a_steady_state_that_is_not_reached_is_warned`).

TEBD on v3 does not depend on a constant in H. The gate was a power
series of the whole bond matrix, the constant included, and it failed
with no message when the constant times the step was large. At dt = 0.1
a constant of 600 moved `<Sz>` by 1.3e-4, and constants of 800, 1000 and
2000 by 0.32, 0.18 and 0.21. At dt = 0.01 a constant of 1e4 moved it by
4.1e-3. The difference is now at most 4.6e-15. `tevol_method="AUTO"` had
the same error wherever it takes TEBD
(`tests/test_audit_2026_12_23_cpp10.py::test_tebd_does_not_see_a_constant_of_h`).

`tevol_method="AUTO"` on v3 in a conserved sector takes TDVP. It raised a
ValueError when H had terms on neighbouring sites only
(`::test_auto_integrator_in_a_sector`).

Real time under a non-Hermitian H on v3 takes Arnoldi steps, as
`"python"` does. The Lanczos steps did not converge when the loss was
strong. On 8 sites with a loss of 10 and 15 the error was 0.991 and 0.996,
and is 1.26e-4 and 1.63e-4 now, equal to that of `"python"`. At a loss of
2 it stays 3.51e-5. The biorthogonal evolution on v3 takes the same steps,
and at losses of 1, 2 and 4 its error does not change. A conserved sector and
`tevol_method="TDVP_GSE"` take them too
(`::test_strong_loss_in_real_time`,
`tests/test_audit_2026_12_23_sectors14.py::test_strong_loss_in_real_time`,
`::test_biorthogonal_evolution_with_loss`).

`evolve_imaginary_time` and `evolve_imaginary_time_and_measure` expand
their start when a term of H skips a site and a bond of the start is not
full, on v3, `"python"` and `julia_live`. From a product state the
evolution stayed in a wrong subspace with no warning. On a Hubbard chain
of three orbitals, where the hopping skips a site, `<H>` was -4.64 where
the exact value is -44.59. The six random chains that failed agree with ED
now
(`tests/test_audit_2026_12_23_evol12.py::test_imaginary_time_of_a_hubbard_chain_from_a_product_state`).
A given `gse_order` keeps its meaning. Chains with couplings between
neighbors only, and starts with full bonds, do not move.

`evolve_and_measure` from such a start, with TDVP on v3 and `"python"`,
repeats this expansion while a bond that a long term crosses has few
states. It stopped after two steps before, and a particle could then stop
a few sites away from its start
(`::test_real_time_carries_a_particle_along_the_chain`).

`evolve_and_measure_biorthogonal` takes the same expansion for its two
states. On five spins 1/2 with long-range couplings v3 gave 0.0059 for a
`<Sz_1 Sz_3 Sz_4>` of 0.0039. In a check with six random chains the error
goes from between 2.9e-4 and 1.1e-3 to at most 4.2e-9, on both backends
(`::test_biorthogonal_evolution_with_long_range_couplings`).

On `"python"` both evolutions also move when H holds a large constant. With
a constant of 1e4 next to a hopping of 1 the particle stayed on its site,
0.43 off. On v3 the default evolution was right, and `tevol_method="TDVP_CBE"` had
the same defect. With `backend.set_pad_bonds` a particle stopped after
some sites, 0.74 off at the end of a chain
(`tests/test_audit_2026_12_23_last13.py::test_a_constant_does_not_freeze_an_evolution`,
`::test_a_particle_travels_along_padded_bonds`).

`tevol_method="MPO"` keeps the norm better at a small `maxm`, on v3 and
`"python"`. The sums that build the operator of the step were cut at
`maxm`, and they are now cut at the larger of `maxm` and `mpomaxm`. In
the random chains run again the squared norm drifted by up to 6e-2 in 30
steps, and drifts by at most 8e-4 now, mostly by 1e-5 to 1e-4. Any sum of
two MPOs whose bond is above `maxm` moves too. v2 and `julia_live` still
have the old cut. With a Hermitian H,
`evolve_and_measure` and the TD correlator give a RuntimeWarning when the
squared norm changes by more than 1e-3 over the run
(`::test_taylor_steps_that_lose_the_norm_are_reported`).

`tevol_method="TDVP_GSE"` moves a product state next to a large constant in
H. One particle on 7 sites was 0.17 off in the occupation at a constant of
100 and 0.36 to 0.54 off from 1000, silently. It is 1e-5 off now, as without
the constant (`tests/test_audit_2026_12_23_constant16.py::test_expanded_evolution_next_to_a_constant`).

## The 2026-12-23 correction vector and the resolvent spectra

`submode="CVM"` on v3 and `"python"` takes `cvm_solver="direct"` by
default, the sweeps that `submode="CVM_explicit"` uses, instead of the
conjugate gradient. At the full bond dimension the two agree (1.6e-9 and
1.9e-8 of the peak on 10 sites). At a truncated one the old numbers were
wrong: on 12 sites at `maxm=30` and delta = 0.1 the conjugate gradient
ended up to 1.1 of the peak off, with its warning, and the direct solve
is 9.4e-6 off
(`tests/test_audit_2026_12_23_resolvent.py::test_cvm_default_is_accurate_at_a_truncated_bond`).
The accuracy is now set by `cvm_maxm`, `cvm_weight_tol` and
`inverse_nsweeps`, and `cvm_tol`, `cvm_nit`, `cvm_patience` and
`cvm_blowup` act only on `cvm_solver="cg"`, which gives the old route. A
chain in a conserved sector, and an operator already compiled with
`toMPO()`, take the conjugate gradient with one warning. v2 and
`julia_live` stay on it. On `"python"` the conjugate gradient of a real
problem runs in real numbers: this moves the curve by 3.2e-13 of the
peak at the full bond, and in the fifth digit at a truncated one
(0.081297 to 0.081290 on 16 sites at `maxm=30`).

`submode="ROOTN"` grows its Krylov space until the result is converged.
`nkry=None` is the default. It starts at 20 and grows by 1.5 until the
resolvent moves by less than 1e-2, up to 150 on ED and 60 on the MPS
backends, and warns naming `nkry` when it stops before that. The old
fixed 20 was silent. Its error on ED was 3.7% at delta = 0.05 and 9.2%
at 0.02 on 10 sites, and 11.7% and 26% on 12 sites. On v3 it was 0.040
of the peak at w = 1.5 (10 sites, delta = 0.05). Every default ED value
moves by the error that 20 vectors left, since the value of the larger
space is returned. On the MPS backends a frequency that was converged at
20 keeps its value. A given `nkry` keeps its value too, and is now
checked and warned. Two backends can stop at a different `nkry`. Where
the second Krylov pass is the conjugate of the first, only one is made,
which moves nothing on v3 and 4.5e-10 on `"python"`.

`submode="TASK"` of a real H, through `get_dynamical_correlator` and
`get_poles`, now runs in real numbers also on `"python"` and
`julia_live`, on a state taken real (v3 exports a real state already).
Converged poles move by rounding (5e-14 of the peak at `nkry=200`).
Poles that the Lanczos did not converge can move more (up to 1.7e-5 at
`nkry=50`). H is also applied in one fused contraction, which moved two
curves of v3 by 6.7e-9 and 1.1e-8 of the peak. The key `"scale"` of
`get_poles` is now the scale of the two operators, for instance from
1.33492 to 6 for the pair (2 Sz_0, 3 Sz_1), and a correlator that
vanishes no longer warns about its sum rule.

An empty sector contributes zero. `get_spin_spectral_function`,
`get_spectral_function(shift=None)` and the pair (Sx, Sx) with
`submode="SECTOR"` raised a ValueError when one of their channels led
out of the space, as for the polarized state of a chain in a field or
for an empty band. They now sum the channels that exist. When no channel
exists the call raises `sectordc.EmptyTargetSector`, which is a
ValueError. On an empty or a full band `shift="mu"` raises, and names
`shift=None`. `submode="EX"` computes its matrix elements with the
reference state in one sweep, and moves by 2.6e-15.

On ED `submode="ROOTN"` runs all the frequencies in one Krylov space.
The curve moves by rounding (3.7e-9 of the peak at most).

ED correlators in a conserved sector read the charge of an operator off
the operators of the chain. On an interleaved spinful chain and on a
mixed chain with `Sz` conserved, the operators `Cup` and `Sx` were given
a wrong charge. On 4 sites with 3 electrons at 2Sz = 1, the pair (Cup_2,
Cdagup_2) gave a curve that was exactly zero, where it integrates to
0.5752, one minus the occupation. With 2 electrons at 2Sz = 0 the same
call raised a ValueError on an empty sector, and so did the pair (Sx_1,
Sx_2). They agree with the native spinful chain now
(`tests/test_audit_2026_12_23_hunt5a.py::test_interleaved_and_native_spinful_chains_agree`).

`submode="SECTOR"` raises NotImplementedError after
`gs_energy_generalized`, unless the state is the ground state of its
sector. It solves the ground state of H by itself, which is not the
state that the generalized solve leaves, and the curve was 0.963 of the
peak off on 4 sites with A = 1 + 0.8 Sz_0
(`test_sector_correlator_after_a_generalized_solve`).

`captured` of `submode="SECTOR"` is the share of the inelastic weight.
The curve does not move. When the operator keeps the charges, the elastic
line and the other states of a degenerate ground level are left out of
the share. The elastic line of a density is most of <B^dag B>, so the old
share was close to one also when no excitation was found. For the charge
response of a Hubbard chain with 6 sites, U = 12 and `nex=20` it was
0.966 with no warning, and it is 0.0000 with the warning now
(`tests/test_audit_2026_12_23_cert10.py::test_missing_charge_spectrum_of_a_mott_chain_warns`).
`info` keeps the old number as `captured_total`, and gains
`inelastic_total` and `elastic`. The warning below 0.9 reads the new
share, so it can appear on a call that gave none before.
`get_spin_spectral_function(connected=True)` leaves out the same elastic
poles
(`::test_connected_structure_factor_is_the_inelastic_sum`).

The conjugate gradient of `submode="CVM"` warns once for every curve that
does not converge, and names the worst frequency. It warned once for each
chain and tolerance, so a second curve of the same chain at `cvm_maxm=6`
was 0.73 of the peak off with no message. `submode="CVMimag"` warns once
per call in the same way
(`::test_every_unconverged_cvm_curve_warns`). No number moves.

`cvm_solver="variational"` stops its sweeps when the weight W is
converged, on v3, `"python"` and `julia_live`. `cvm_nsweeps`, 6 by
default, is now the largest number of sweeps. The sweeps stop when W moved
in the last one by at most 1e-6 of itself, or by a tenth of the truncation
loss of an average half sweep, and every local solve converged. This rule
was tried on v3 with 14 sites at `cvm_maxm=32`, before it was built in. Two
sweeps were enough at each frequency, and the curve moved by at most
1.4e-7 of its peak, where the truncation error is 6.6e-4. The change can
be larger at a small `cvm_maxm`
(`tests/test_audit_2026_12_23_cpp10.py::test_correction_vector_stop_is_the_full_schedule`).

The same solver warns when `cvm_nsweeps` ends the sweeps while W still
moves by more than a tenth of `cvm_weight_tol`. `info` gives this change
as `last_change`, and on v3 and `"python"` `converged` is False there. No
weight moves. In one random chain the weight at the default
6 sweeps was 7.9% too low, and the call was silent
(`tests/test_audit_2026_12_23_task12.py::test_variational_sweeps_that_end_while_moving_warn`).

`submode="TASK"` is right for a state set with `set_gs()` that is not an
eigenstate of H, on every backend that has it. The state was taken as an
eigenstate, and the curve was 0.14 to 3.8 of the peak off at
`pad_bonds="full"`, with no warning. The state itself now enters the
Krylov space, and the curve follows the dense sum
(`::test_task_on_a_state_that_is_not_an_eigenstate`). In
`taskdmrg.get_poles(delta=)` its elastic weight is 0 and the poles hold
all of <AB>. The new entry `eigenstate` says which case was taken. Without
`delta` the state is still taken as an eigenstate, with a warning, and
`get_kondo_spectrum` with TASK warns in the same way. A chain in its own
ground state does not move.

The KPM of a real H in a conserved sector runs in real numbers on
`"python"` and moves by 1.4e-11 of the peak. The energy filter of the
KPM reuses the environments of the pass before, and moves the curve by
1.1e-7 of the peak.

The resolvent on `"python"` (`CVM`, `CVM_explicit`, `get_gr`) was 0.70 off
in relative error next to a constant of 1e4 in H, silently, and is 1e-9 off
at 1e5 now (`tests/test_audit_2026_12_23_constant16.py::test_resolvent_next_to_a_constant`).

## The 2026-12-23 NRG spectra and STM curves

The spin-flip average of the exact NRG is taken only where the flip is a
symmetry of the cluster together with its bath orbitals. Before, only
the energies of the cluster were compared, and a staggered field passes
that comparison. `fermion_impurity_shell` now warns there, sets
`flip=False` and keeps `B=None`. It does the same when 2Sz and -2Sz do
not hold the same number of states. `channel_poles` and the routes on
spin clusters make the same check. In a staggered field the resolvent of
the untruncated chain was 0.96 to 0.99 off, and is now that of ED to
3e-14. The occupation <n_b,up> goes from 0.74432 to 0.74368 (exact
0.74373), a <Sz_1> from 0.181953 to 0.381803, the value of ED, and a
transverse spin curve moves by 8.6e-2 of its peak. A cluster where the
flip is a symmetry does not move
(`tests/test_audit_2026_12_23_nrgflip.py`).

A weakly coupled bath no longer ends the chain. At T > 0 the NRG stops
at the shell whose hopping is below T/100, and the small hopping to a
bath that couples weakly was taken for that shell. Now the later
hoppings have to be below it too. The dI/dV at zero bias of an Anderson
impurity with U = 0.5 and Gamma = (0.05, 1e-8) at T = 0.02 was 0.0267,
where the same impurity without the second bath gives 2.6325. A free
level gave 0.0135, where the chain without that stop gives 7.5914, and
two baths that share a channel gave 0.3097 for 1.8139
(`test_a_weakly_coupled_bath_does_not_end_the_chain`).

`chain_poles` and `stm_spectrum` take `su2="auto"` by default, so at
B = 0 they run on spin multiplets. The curves agree with the old ones to
3e-11 of the peak. The result then has `su2` True and `flip` None. The
keywords `device=`, `shells=`, `flip=False` and a `store=` other than
`"lean"` warn and take the abelian route, and `su2=False` takes it silently.

`ysr.tip_convolution` integrates the edge of the superconducting tip
exactly. (It replaces the half weight of an entry above.) A sample grid
of `dw` = delta/2 left the curve 20% of the peak off. Without a
broadening of the tip the error is now
5e-3 to 6e-3 at delta/2, 5e-4 to 6e-4 at delta/4 and at most 5e-5 at
delta/8, and still 0.11 to 0.15 at `dw` = delta. A flat sample at
V = 0.30 next to a tip gap of 0.303 goes from 4.37 to 3.487, the
exact mean over one step of the grid. A bias grid that falls half a step off the edge
gave up to 4e6 times the peak, and is right now. Next to a
hard gap of the sample a straight line replaces the spline between the
points where the spline goes below zero.

Changes of thermal curves and of currents:

- `thermal_didv` gives a pole that is narrower than its grid (T/64) in
  closed form. The grid missed such a pole or counted it several times,
  and `impurity_didv` at `omega0` = T/1000 was 0.11 of the peak off. The
  default `omega0` = T/4 does not move.
- `nrgpairing.pairing_spectrum` at T > 0 on a bias grid that lies wholly
  inside the gap raised an IndexError and now returns the curve.
- The errors `current_sum` and `keep_change` of a junction are 0 when
  the current is rounding (below 1e-12 of the largest hopping). They
  were 0.66 to 1, with a warning and `converged=False`, at phase 0, at
  phase pi and with one lead only. No current moves.
- `josephson_current` of a particle-hole symmetric cluster, and
  `kondo_nrg` at B = 0, take real or multiplet passes and move by
  rounding (1e-16 and 3e-14).

`wilsonchain.wilson_chain` and `wilson_chain_dz` raise a ValueError when
the chain is longer than the number of levels of its star. This happens
for a density of states with a gap at the Fermi level: 8 levels were
made into 13 sites, and the ground energy was 1.08 off.
`get_stm_spectrum` with `submode="NRG"` and a DMRG head, and
`nrgmps.head_tail_poles`, raise a ValueError when H was changed after
the chain was built, for instance by a field added by hand. The tail
does not know that term, and the curves were 4 to 6 times off.

The cluster NRG says when its joined poles miss weight. When their sum
rule is off by more than 0.05 the route warns and `converged` is False.
No curve moves by this. A level at 0.004 with U = 0.6 at T = 4e-3 has a
sum of 0.80, and was called converged. The warning also comes at T = 0
when `maxm` truncates the head, for instance 0.18 off at `maxm=32` on a
dimer. The grid of the default certificate now reaches above the band,
so the errors that it reports change: on a dimer at U = 2 `basis_change`
goes from 0.036 to 0.020, since the peak it is measured with goes from
0.27 to 0.49, and `handover` and `tail_against_task` move with it.
`head_tail_poles(task=False)` with the default join raised a TypeError
and now returns the tail. The seed hopping of the sector solves is 0.1
of the band scale, the same as before at D = 1. The STM curve of a
`kondo_chain` with a gap computes equal correlators once, and agrees
with the separate runs to 1e-10 to 1e-14 for spin 1/2, and to 1e-5 for
spin 1 on v3.

`get_kondo_spectrum(mode="DMRG", submode="TASK")` at T = 0 and eV = 0
moves for a doublet whose state is truncated. The splitting that the
truncation leaves was read as a field, and the step at zero bias closed.
Nine spins 1/2 at `maxm=10` gave 0.386, where ED gives 1.1586, and are
now 5.5e-6 off ED. With an anisotropy of 0.8 the value was 0.416 and
0.377 for 1.1676. The energies that count as zero now follow from the
energy variance of the state, and the call warns at biases where it
cannot tell a degenerate ground state from a split one. The other biases
do not move (`tests/test_audit_2026_12_23_kondotk.py`). The sums over
equal biases, the leading-log flow and the screening profile move by
rounding (2.5e-11 at most).

A level at exactly zero energy was lost by the sparse search of the
lowest states, in the Krylov route of the ED Kondo spectrum, in
`get_esr_spectrum`, and in the edges of the ED spectrum that `get_dos`
and the operator distributions take. One example gave 0.960254 as the
lowest level instead of 0. Otherwise `get_esr_spectrum` moves by up to
1.1e-9 of the peak in its DC part and 3.5e-8 in its homodyne part, from
a faster solve of the rate equation.

The two-time term of `get_kondo_spectrum(mode="DMRG")` was frozen when H
has terms that skip a site. A magnon that hops only to the second
neighbor did not move in the evolution. The start is now expanded, as TD
and TDZ do, and the rows agree with the exact ones to 1e-15 on v3 and
`"python"`
(`tests/test_audit_2026_12_23_kondo9.py::test_a_magnon_that_hops_over_a_site`).
Interleaved spinful chains, and any chain with couplings beyond first
neighbors, can move by this. When one of the two time steps is a
multiple of the other, the whole term comes from one evolution for each
spin component. This is the same number at the full bond dimension
(9.8e-15), and it moves by the truncation error of the evolution below
it.

The other changes of the Kondo curves are rounding:

- The third order of `mode="ED"` sums over levels instead of states
  (4e-15 of the peak). At T = 0 a bias exactly on the difference of two
  levels, one of them degenerate, does not depend on the rounding of the
  energies any more.
- `order="LL"` at T > 0 and B = 0 propagates one state per spin
  multiplet (4.8e-12 of the peak). The number `info["coupling"]` can get
  smaller, since it is measured on the states that are propagated, and
  `info["n_columns"]` says how many they are.
- `get_esr_spectrum` solves the steady state by iteration from 128
  states up (1e-14 of the peak).
- The two-time term of `mode="DMRG"` forms each overlap once. For a real H
  and a real ground state it takes the states of negative time as the
  conjugates of those of positive time. Its time kernel is averaged once
  for all the biases (1.4e-12 of the peak, on spin and Hubbard chains at
  `maxm=6` too).
- `mode="ED", submode="KRYLOV"` builds one Krylov space per sector of the
  total S^z when H conserves it. On 12 spins the curve moves by at most
  8.0e-9 of the peak, at `nkry=100`.
- The third order of `mode="ED"` at B = 0 sums over one state per spin
  multiplet (2.7e-15 of the peak).

The certificates `basis_change`, `handover_change` and `tail_against_task`
of the cluster NRG with an MPS head are read at T = 0 above the scale of
the last shell, as the curve is. A pole of the finite chain close to zero
was taken for the peak before. On a symmetric level with n = 28 at
`maxm=24` this peak was 181 times the unitarity bound. In the window above
the last shell `basis_change` is 0.523 there, where 1.0 was reported, and
`handover_change` is 0.267, where 0.829 was reported. The poles and the
curves do not move, but `converged` can
(`tests/test_audit_2026_12_23_certs11.py::test_the_certificates_read_the_spectrum_above_the_last_shell`).

`E_sub_mean`, `E_sub_spread` and `keep_change_sub` of
`nrgpairing.pairing_spectrum` and `junction_spectrum` are formed from the
signed E_odd - E_even. They move only when the meshes lie on two sides of
the transition between the two ground states. At Jz = 2.942932 and a gap
of 1e-3 the two meshes sit at -2.095e-3 and +2.095e-3 of the gap, and the
reported spread was 2.0e-8 of the gap. This case warns now and is not
converged, and so is a ground state whose parity changes between keep and
keep/2 (`::test_the_subgap_level_of_meshes_on_two_sides_of_the_crossing`).

`josephson_current` with `n=` or `wilson=` warns, and returns
`converged=False`, when its chains end above the gap. The current does not
move. With 2, 4 and 6 sites per lead and a gap of 1e-3 it is 11 to 13%
off, and it was called converged
(`::test_a_current_on_chains_above_the_gap_is_not_converged`).

`nrgspectral.channel_thermo` and `channel_critical_coupling` take
`su2="auto"` by default, and run on spin multiplets when the impurity has
the spin symmetry. The numbers agree with the old ones to rounding, and
the entry `su2` of the result of `channel_thermo` says which pass ran. The
cells of adaptive broadening and the sums with one width run in compiled
loops, and move the curves by at most 5e-14 of the peak
(`tests/test_audit_2026_12_23_nrgspeed11.py`).

`nrgspectral.channel_thermo` with two channels takes `beta_bar=1.5` by default,
where it was 0.75. The temperatures of the curve are half of the old ones, and
the entropy of two free channels at `Lambda=4` and `keep=800` is 7e-3 off
instead of 0.16. One channel keeps 0.75. The NRG routes warn when a shell is
truncated too hard, and `converged` of the pairing and junction routes is then
False where no run at keep/2 was made. `converged` of `josephson_current` is
also False at a phase where the meshes have ground states of different parity.
No current moves (`tests/test_audit_2026_12_23_nrg14.py`).

## The 2026-12-23 spectra of non-Hermitian Hamiltonians

`submode="KPM"` of a non-Hermitian H is now a density per area of the
complex plane, <psi_L| A delta^2(z-H) B |psi_R>, on every backend. The
old curve is multiplied by 2/(pi E_max^2), so it is divided by 56.5 at
`E_max=6`, by 157.08 at 10 and by 628.3 at 20. The old one depended on
`E_max`, which only sets the window of the expansion. On a 4-site
Heisenberg chain with a term 0.3i Sz the integral over the plane was
39.44 at `E_max=10` and 157.79 at 20, and is 0.251 for both, where the
exact value is 0.25
(`tests/test_audit_2026_12_23_nonherm.py::test_nh_kpm_is_a_density_in_the_complex_plane`).

The ED correlators measure the state they are given. `submode="CVM"`,
`"INV"` and `"EX"` with `wf0=x` on ED of a non-Hermitian H read the
ground state instead, 0.24 off with a peak of 0.35 on 4 sites, and 0.31
off after `set_gs(x)`. They now read x, with its complex energy <x|H|x>.
`submode="KPM"` needs the left partner of the state, so it raises a
RuntimeError there. `submode="EX"` with `wf0=` on ED had the same defect
for a Hermitian H, 0.18 off in one check, and is fixed too.

`generalized_excited_states(nwf>1)` with the recursive search gave the
same level of A x = lambda M x several times when M is not of order one,
since the levels already found were removed with the plain overlap and
not with the metric M. With M multiplied by 0.01 it gave -67.679 three
times, where the levels are -67.679, -54.143 and -43.929, and with
A + 10 M it gave 9.3232 three times for 9.3232, 9.4586 and 9.5607. This
holds for a Hermitian A. The first state of a non-Hermitian A can still
stop unconverged.

`mpsarnoldi` returns the energy `<H>`. The mode `"MRGS"` returned the
energy minus half the number of sites (-5.4795 for -2.4795 on 6 sites),
`"SM"` returned the energy plus its target (1.7149 for 0.2149 at a
target of 1.5), and `"LM"` raised an UnboundLocalError.

Two levels of a non-Hermitian H that are closer than their residuals are
separated before the lowest one is taken. On a 6-site chain with gain
and loss, in a field of 5e-5, 3 of 48 solves on v3 returned the upper of
two such levels. None of 48 does now, on v3 and on `"python"`. The
notice that a lower level did not converge is a RuntimeWarning, where it
was a printed line
(`tests/test_audit_2026_12_23_hunt5b.py::test_levels_closer_than_their_residual_are_separated`).

`gs_energy()` of a non-Hermitian H raises a TypeError for a keyword that
its solver does not read (`maxit=`, `delta=`, `maxde=`). They were
ignored before. `get_gs(best=True)` raised a TypeError on such a chain
and now answers, and keeps the left state and the certificate of the
solve that it chose. `gs_energy(reconverge=False)` after `set_gs(x)`
takes x as it is and gives its energy, where it solved again before
(`tests/test_audit_2026_12_23_hunt5a.py`).

## The 2026-12-23 thermal averages and METTS

The ED average of a non-Hermitian H at T > 0 is the trace Tr[e^{-H/T}
O]/Tr e^{-H/T}, in `vev(T=)` and in `get_correlation_matrix(T=)`.
Before, it was a sum over right eigenvectors with real Boltzmann
weights. On a 6-site Hatano-Nelson chain at g = 0.4 and T = 1 the
occupation <N_0> goes from 0.758 to 0.458
(`tests/test_audit_2026_12_23_ed.py::test_thermal_average_of_a_non_hermitian_hamiltonian`).
The correlation matrix is no longer made Hermitian, so its natural
occupations, the entropy and the orbitals that follow from it raise a
ValueError when it is not. The average raises NotImplementedError when a
symmetry block is above 2000 states, or when `n=` asks for fewer states
than the space holds, and ValueError when the partition function
vanishes. Note that the T = 0 value is <R|O|R> with the right
eigenstate, so it is not the limit of the trace at small T.

A Hermitian H with more than 2000 states whose symmetry blocks are small
now takes the full trace, where the call raised or summed the 10 lowest
states.

METTS and `get_krylov_spectrum` do not depend on a constant in H. With a
large positive energy the evolved state is exponentially small, and the
imaginary-time steps compared their error with an absolute goal, so they
stopped too early. The long steps now measure the energy from the state.
One sample on 6 sites at T = 1, whose exact energy is -2.02524, gave
-1.25 on `"python"` with a constant of 800, and -2.068, -0.740 and
-0.063 on v3 with constants of 400, 800 and 1000. `metts_vev` on
`"python"` gave -0.0375 with a constant of 1000, for -0.66747 without
it. `get_krylov_spectrum` on `"python"` gave -1.3618 for a level of
-2.493577 with a constant of 100, and 92.389 for -0.075925 on spins 1
with an anisotropy of 40, a case with no constant at all
(`tests/test_audit_2026_12_23_pytdvp.py`).

METTS refuses a non-Hermitian H with a ValueError, on every backend. The
samples converged to another number with a small error bar: with a loss
term of 0.7 they gave -0.8309(37) on `"python"` and -0.8625(36) on v3,
where the trace is -0.6749.

On v3 `metts_dynamical_correlator` stopped with a RuntimeError when the
operator annihilated one of the samples. That sample now counts as zero.
`Thermal_Spin_Chain` keeps the band edges between two temperatures,
which moves nothing beyond the randomness of the solves.

`metts_dynamical_correlator` and its spectrum were frozen in real time
when H has terms that skip a site, on v3, `"python"` and `julia_live`. Each sample starts from a product state, and the evolution
could not open the bond that such a term crosses. On 8 spins with a
coupling to the second neighbor only, a field of 4 and T = 0.05, |C(t)|
stayed at 1.0000 where the exact value falls to 0.4247. The largest
error goes from 0.74 to 1.2e-5 on v3 and `"python"`
(`tests/test_audit_2026_12_23_metts9.py::test_magnon_hopping_over_a_site`).
Any coupling beyond first neighbors is in this case. A chain with
couplings between first neighbors does not move. The real-time evolution
with padded bonds (`set_pad_bonds`) had the same defect, in METTS, TD and
TDZ, and is expanded too.

`metts_vev` with a list of operators measures them in one sweep, and the
averages are the same (9.7e-16).

The static METTS averages on `"python"` run in real numbers when H and
the bases of the collapse are real and no sample is expanded. The averages
at a fixed seed move by at most 2e-14 at 24 and 32 sites, and by 1.9e-12
with padded bonds
(`tests/test_audit_2026_12_23_pychain11.py::test_metts_in_real_arithmetic_gives_the_same_samples`).

`get_magnetization` of a spinful chain at T > 0 with a non-Hermitian H, on ED,
measures both spin-flip averages, also when one of them is zero. A component went from -0.0536 to -0.0596 on
3 orbitals (`tests/test_audit_2026_12_23_constant16.py::test_thermal_spin_profile_of_a_non_hermitian_chain`).

## The 2026-12-23 entropies and density matrices

`get_correlation_entropy_density` has one entry per site. The entries of
the operators of one site are now added, so the length of the array
changes and its sum does not: from 2n to n on
`Spinful_Fermionic_Chain_Native`, from 3n to n on
`Spinful_F_Fermionic_Chain`, and the particle and hole halves of the
Nambu basis are added too (from 2n to n for spinless and from 4n to n
for spinful fermions). It holds for ED states as well. A call with its
own `operators=` gives one entry per operator, where
`Spinful_Fermionic_Chain` added neighboring pairs of them
(`tests/test_audit_2026_12_23_esrent.py::test_the_entropy_density_of_electrons_has_one_entry_per_site`).

`get_two_particle_density_matrix(wf=)` and
`get_second_order_correlation_entropy(wf=)` do not depend on the norm of
the state. A state of squared norm s gave a matrix s times too large. A
zero state, and a state outside the conserved sector of the chain, raise
a ValueError. A normalized state moves by 3.3e-9 at most (10 sites on
v3).

`get_site_entropy`, `get_pair_entropy` and `get_mutual_information`
answer for spins above 1/2, where they raised NotImplementedError: any
spin on `"python"` and v3, and up to S = 3/2 on v2, `julia_live` and ED.

`get_correlation_entropy(basis="Nambu", operators=)` adds the daggers of
the operators it is given. Without them the correlation matrix had no
pairing block, so a paired state had an entropy that it does not have.
For the first four sites of an 8-site Kitaev chain it gave 0.532, where
the entropy of the bond is 0.241, and for all the sites 1.019, where a
pure Gaussian state has 0. Both are right now, at T = 0 and at T > 0
(`tests/test_audit_2026_12_23_small9.py::test_nambu_entropy_of_a_block_of_a_kitaev_chain`).
The correlation matrix of m operators is 2m x 2m, and the density keeps
one entry per operator given. A list that already holds its daggers does
not move. Operators that are already MPOs raise a TypeError.

`get_correlation_matrix(operators=)` with spin operators on an
interleaved spinful chain takes the exact sweep. It moves by the
truncation of the old route: 8.4e-6 on `"python"` and 5.1e-6 on v3 at
`maxm=16`, and 3.9e-8 at `maxm=40`, on 8 orbitals
(`tests/test_audit_2026_12_23_sweeps9.py::test_spin_correlators_of_the_interleaved_chain`).

These readers take one sweep and move by rounding: the bond entropies on
v3 (3.1e-15), the four-point tensor on v3, whose default route is now
`"batched"` (1.2e-14), and `get_correlation_matrix(operators=)`, which
agrees with ED to 1e-11.

On `"python"` the excited states of a conserved sector, and those of
`method="state_averaged"`, start from real random states. The converged
levels are the same, and a run with a fixed seed differs in its last
digits.

## The 2026-12-23 ground states, ED and small tools

`gs_energy_generalized` returns the smallest eigenvalue and checks it.
The solve started from the state that the chain held, and stayed in its
sector when H and A conserve Sz or N. The numbers that move, all on a
chain that had been solved before, with Sz the total spin and N the
total number:

- 6-site Heisenberg chain with A = 1 + 0.3 Sz: from -2.49357713 to
  -2.85999337.
- 8 sites with A = 1 + 0.2 Sz: from -3.37493260 to -3.72780061.
- 6-site t-V chain at V = 3 with A = 1 + N: from -1.46366795 to
  -1.52553236.

The state left on the chain, and so every correlator after the call,
moves with it. The solve now starts from a random state, and the lowest
eigenvalue of H - lambda A certifies the result. The certificate is in
`chain.generalized_certificate`, and a RuntimeWarning is given when it
does not close. It costs at least one more ground-state solve
(`tests/test_audit_2026_12_23_gslayer.py::test_generalized_eigenvalue_of_a_solved_chain`).

A plain `gs_energy()` after it does not start from that state. On the
6-site Heisenberg chain with A = 1 + 0.3 Sz, with another `maxm` or
another number of sweeps for the second call, 2 of 20 solves on v3
stayed at -2.00199536, where the ground state is -2.49357713. They were
reported as converged
(`tests/test_audit_2026_12_23_hunt5a.py::test_plain_solve_after_a_generalized_one`).
The state of a generalized solve is not carried to another backend
either.

`promote_to_dense()` also frees the ED side of the sector. On a 6-site
Heisenberg chain solved at Sz = 1, `get_excited(n=4, mode="ED")` after
the promotion still gave the levels of the sector, -2.00199536,
-1.42146154, -1.01420703 and -0.87278875. It now gives -2.49357713 and
three times -2.00199536.

`get_gs(best=True, n=k)` always makes k new solves. It returned the
stored state before, for instance -2.00199536 on v3 from a chain first
solved in a field, where the ground state is -2.49357713. A conserved
sector that is refused leaves H and the state of the chain usable.

`excited_vev` contracts the operator exactly, where it applied it to the
state and truncated. The staggered structure factor of a 10-site chain
(Jz = 0.7, `"python"`) goes from 23.913367 to 24.427701 at `maxm=6`,
from 24.709864 to 24.787621 at `maxm=10`, and from 24.798457 to
24.799693 at `maxm=16`, where ED gives 24.799775.

The energy variance (`gs_energy_fluctuation`, `gs_energy(maxde=)`, the
sigma of the ESR levels) on v3 and `"python"` comes from two layers of
the MPO, with no compression of H^2. On a loosely converged state of 32
sites it moves by a relative 5.5e-6 on v3 and 1.6e-5 on `"python"`
(`tests/test_audit_2026_12_23_scaling.py`).

`gs_energy(maxde=)` warns when the fluctuation per site is still above
`maxde` at the end, on every MPS backend. The energy does not move. With
`maxdepth=1` a 12-site chain ended 9.73e-3 above the ED energy at a
fluctuation of 1.23e-2 per site, with no message. `gs_certificate` keeps
the fluctuation after such a solve, where it could be None
(`tests/test_audit_2026_12_23_cert10.py::test_maxde_that_is_not_reached_warns_with_the_fluctuation`).

The time evolutions, the imaginary time and `applyinverse` on ED refuse a
state of another conserved sector with a ValueError, and an operator made
by `toMPO(mode="ED")` in another sector is refused too. Two sectors of the
same dimension were mixed before. A state of 6 spins at 2Sz = 2, evolved
on a chain at 2Sz = -2, gave `<Sz_tot>` = -1 for +1
(`tests/test_audit_2026_12_23_edge10.py::test_an_evolution_keeps_the_charge_of_the_state_or_refuses_it`,
`::test_an_operator_of_another_sector_is_refused`).

A ground state in a conserved sector is checked when H conserves one more
charge that the sector does not fix, on v3 and `"python"`. For H made of
terms on one site only, 17 of 200 random chains on v3 and 15 of 200 on
`"python"` came back in a wrong block of that charge, up to 2 above the
ground state, with no warning. The energy is now compared with the lowest
product state found in the sector. A solve that ends above it is solved
again from that state, with a RuntimeWarning. No chain fails now, and 19
and 10 of them were repaired
(`tests/test_audit_2026_12_23_sector12.py::test_a_solve_that_starts_in_a_wrong_block_reaches_ed`).
The check does not see a wrong block whose energy is below every product
state. Such a miss can still happen in a cold solve of two spins on the
surrogate bath of a superconductor.

The search for this product state now also goes down by swaps of two sites.
Before, a Heisenberg exchange with a repulsion on 14 or 16 orbitals of a
spinful chain, at one electron per orbital, ended about 6 J above the Neel state
in 7 of 10 solves on v3, with no warning. Now all 10 end at the same energy,
below the Neel state
(`tests/test_audit_2026_12_23_last13.py::test_product_state_bound_with_one_electron_per_orbital`).
On `"python"` this second solve now leaves the product state also where a term
of H moves more than two neighboring sites. It returned the energy of the Neel state
before, -1.25 for -2.49 on 6 orbitals with a Heisenberg exchange
(`::test_a_repaired_solve_leaves_the_product_state`).
`Spinon_Chain` in the sector of one particle per site raised in 6 of 8
solves at 14 sites on v3, and solves now
(`::test_spinon_chain_in_its_sector`).

On `"python"` such a chain, for instance a Kondo chain at fixed Sz or a
Hubbard chain at fixed Nf, now runs a real H in real numbers. The
converged energies are the same to rounding. The random start is another
one at the same seed, so a solve that is not converged gives slightly
other numbers
(`tests/test_audit_2026_12_23_pychain11.py::test_kondo_chain_over_several_starts`).

`Spinon_Chain` gives the lowest state of P H P for every H, with P the
projector on one particle per site. With a hopping of 0.3 on a Heisenberg
chain of 4 sites `gs_energy()` was -2.158948, below the exact -1.616025.
`mode="ED"` answers for the projected state too. `bandwidth` and
`lowest_eigenvalue` are those of the whole space, and a sector with no
state of one particle per site raises a ValueError. An H that commutes
with P, and whose ground state has one particle per site, does not move
(`tests/test_audit_2026_12_23_certs11.py::test_the_ground_state_of_a_spinon_chain_is_that_of_php`).

`random_state(orthogonal=)` is orthogonal to the given states whatever
their norm, also when they are not orthogonal to each other. On ED the
keyword was not read, and the overlap was 0.36 on 4 sites. On MPS a state
of norm 1/2 left an overlap of 0.11 on `"python"` and 0.125 on v3. It is
now at most 7e-16 in these runs. At a small `maxm` the truncation still
leaves some, 7e-4 on `"python"` and 8.5e-4 on v3 for 20 sites at
`maxm=20`. States that span the whole space raise a
RuntimeError, where the call did not end
(`::test_random_state_is_orthogonal_to_states_of_any_norm`,
`::test_no_random_state_is_orthogonal_to_the_whole_space`).

`get_excited`, `get_excited_states` and `get_gap` on ED above 2000
states lost a level at exactly zero energy, and lost the excited levels
when the ground state is near zero and the gap is above about 9. Twelve
fermionic sites with a ground state at zero energy gave a gap of 0.171
for 18.058, and with the ground state at 0.5 the call raised an
IndexError. Both give 18.058 now
(`tests/test_audit_2026_12_23_ed.py::test_levels_above_a_large_gap`).

The default window of `submode="maxent"` follows H. `bnds=None` takes
the interval [-b/50, b], with b twice the ratio of the last two moments,
where it was [-0.1, 5] for every H. A spectrum outside that window gave
a wrong weight: a spin-1 chain of 8 sites with a coupling of 10 had a
weight of about 1e301 for 0.667. A curve at a coupling of 1 also moves,
by 0.06 to 0.15 in the integral of the absolute difference on the chains
checked. `bnds=(-0.1, 5.0)` gives the old window.

A Hamiltonian that is an MPO (`set_hamiltonian(sc.toMPO(h))`) works on
every chain that takes it. The MPO was tied to the sites of the session
where it was built. On v3 `copy()` followed by `gs_energy()`,
`lowest_eigenvalue` and `bandwidth` stopped the whole process with no
Python exception, and they now give the values of the dense matrix
(ground energy -1.6160254038 and bandwidth 2.3660254038 on 4 sites). A
conserved sector or `setup_cpp(3)` after the MPO raised a ValueError, and
now solves. An MPO of a chain with other sites raises a ValueError
(`tests/test_audit_2026_12_23_interop9.py::test_an_mpo_hamiltonian_follows_the_site_indices`).

A `"python"` chain that is loaded from a pickle in another process now
gives its own numbers. Before, two different legs of its tensors could be
taken as the same one, and a `<Sz_0>` came out as 0.158 for -0.199, with
no error (`test_a_python_chain_loaded_in_another_process`).

`SpinBoson_Chain` has an ED solver, up to 10000 states. `mode="ED"`
raised NotImplementedError, and so did v3 below three sites. One spin
and one boson, which v3 cannot solve by DMRG, are now exact
(`test_one_spin_and_one_mode`). A conserved sector on this ED is refused.

Small tools:

- `degeneracy.pole_eigenvalue_degeneracy` does not grow with the size of
  the space. A Heisenberg chain at delta = 0.1 gave 0.505 on 8 spins and
  -0.477 on 10, where the degeneracy is 1, and a dimer gave 2.994 for 3.
  It now works on every kind of chain, where it raised an AttributeError
  on boson, spin-boson, native spinful, parafermion and mixed chains. In
  a conserved sector it counted with the size of the full space, and was
  too large by 16/6 for four spins 1/2 at Sz = 0
  (`tests/test_audit_2026_12_23_interop9.py::test_pole_count_in_a_conserved_sector`).
  `degeneracy.eigenvalue_degeneracy` counts the level nearest to its
  target.
- `effectivehamiltonian.get_effective_hamiltonian_couplings` and
  `Spin_Chain.get_effective_hamiltonian` raise a ValueError when two
  products of operators are the same matrix on the manifold and share a
  coupling. Which of the two got the coupling (0.4 in the example) was
  decided by the order of the list.
- `tol=` of `get_effective_hamiltonian_couplings` and
  `get_effective_hamiltonian` is relative to the largest coupling. It was
  an energy in the unit of the caller. An exchange of 3.85e-4 was printed
  as `H = 0`, and with energies of 1e-8 the call refused a clean cut as a
  degenerate one. At the default 1e-4, a coupling between 1e-5 and 1e-4
  now appears when the largest one is 0.1. On DMRG, couplings that are all
  below 1e-7 of the scale of H are returned with a warning, since they can
  be numerical noise
  (`tests/test_audit_2026_12_23_certs11.py::test_effective_couplings_scale_with_the_hamiltonian`).
- `gap.sector_gap` reads the energy without the penalty that selects the
  sector, which entered with up to 0.01 times `lagrange`. It warns when
  the ground state is not an eigenstate of the charge.
- `topology.berry_phase_old` changes sign, to that of
  `berry_phase_matrix`. Its keyword `max_waves=` raised a NameError and
  now works, and raises a ValueError when it does not reach an occupied
  band.
- `spinchain_meanfield` at `p=0` is in closed form (the same moments to
  7e-15), the ED `get_dos` takes symmetry blocks (2e-13), and the ED
  time evolution of `submode="TD"` takes a Chebyshev series, equal to
  rounding.
- `get_density`, `get_magnetization` and `get_correlator` of a DMRG chain
  take an ED state in `wf=`, where they raised an AttributeError.
  `get_onsite_pairing` takes one sweep and moves by rounding.

A solve in a conserved sector is also compared with short solves in the other
blocks of a charge that H conserves and the sector does not fix. A solve that
ended in a wrong block now returns the lower level, with a RuntimeWarning: one
particle on 8 sites in two unconnected groups went from -1.108 to -2.525, and
one electron on two spinful orbitals from -2.269 to -3.867. `bandwidth` of
such a chain moves too, 0.4180 to 0.4651 for two electrons on 3 orbitals. A
small Hubbard chain with only Nf fixed takes about twice the time
(`tests/test_audit_2026_12_23_blocks15.py`).

On `"python"` every fresh solve in a sector is compared with the lowest product
state of the sector, and a solve above it is done again from that state with a
RuntimeWarning. The ground state of an easy-axis ferromagnet away from full
polarization ended with its domains in wrong places in most solves. On four
spins S=2 at Sz=0 the energy went from -13.650 to -20.052. The comparison takes
0.3 s at 40 sites and 0.6 s at 100 sites, and it runs with
`dmrg_method="CBE"` too, which missed in 8 of 18 solves of that chain
(`tests/test_audit_2026_12_23_penalty15.py::test_a_wrong_pattern_of_domains_is_solved_again`).

The excited states on `"python"` take a small noise in their first sweep, as the
ground state does. In a sector with a further conserved charge a level could be
absent: the levels 2.595, 4.620 and 5.128 of a boson chain are 2.595, 3.465 and
4.620 now (`tests/test_audit_2026_12_23_levels17.py`). All excited energies on
`"python"` move by the tolerance of the solver.

The upper band edge of a sector on `"python"`, which sets the window of KPM,
comes from Davidson steps and is never below the highest product state that is
found. On an easy-axis antiferromagnet it could be short by more than the margin
of the window. A KPM curve moves with its window, within the error of the method
(`tests/test_audit_2026_12_23_penalty15.py::test_upper_band_edge_of_a_boson_sector`,
`::test_upper_band_edge_of_an_easy_axis_antiferromagnet`).

The non-Hermitian ground state of a sector, on `"python"` and v3, is the lowest
of four certified pairs when H conserves a charge that the sector does not fix.
One of them alone was in a wrong block in 4 of 59 random chains, -2.743 for
-3.008 in one of them, silently. Such a call takes about four times as long
(`tests/test_audit_2026_12_23_levels17.py::test_non_hermitian_ground_state_of_two_unconnected_groups`).

With `noise=0.0` on v3, the levels of a sector of the interleaved spinful
chain with exchange agree with ED. They were too high in most solves
(`tests/test_audit_2026_12_23_constant16.py::test_levels_of_a_sector_without_noise`).

The lowest product state of a sector, with which every sector solve is
compared, is exact now, and v3 makes the comparison in every sector. An
easy-axis ferromagnet in random fields ended above it in 23 of 24 solves on
v3 and in 16 of 24 on `"python"`, most of them silently: on one chain
-3.8769 and -4.6356, where the product state has -4.9270. Such a solve is
repeated from that state with a RuntimeWarning
(`tests/test_audit_2026_12_23_levels18.py::test_domains_of_a_ferromagnet_in_random_fields`).

The excited states on `"python"` take Lanczos steps in their first sweep. In a
sector that H splits into several blocks a level was absent in 7 of 27 solves,
silently. On one chain -2.0129 was missing and -1.6694 came in its place
(`::test_levels_of_groups_that_h_does_not_join`). All excited energies on
`"python"` move by the tolerance of the solver.

The levels of a sector in which H is a constant, such as one electron on
orbitals with one energy and no hopping, are orthogonal now, on `"python"` and
v3. They overlapped, and so the weights of `submode="SECTOR"` and
`get_spectral_function` did not add up to the sum rule
(`tests/test_audit_2026_12_23_mpo19.py::test_levels_of_a_sector_with_one_energy_are_orthogonal`).

A level that a sector solve found twice in `get_excited` is solved again. With
fields only, one chain in two on `"python"` had a level twice and another one
absent, silently (`::test_levels_of_a_sector_with_fields_only` of the same
file).

A chain whose H is Hermitian in one sector and not in another, such as an
imaginary field at Sz = 0 and at Sz = 2, kept the first answer. The energy lost
its imaginary part, 0 for 0.47. On `"python"`, `promote_to_dense()` after a
change of `maxm` returned the energy of the old `maxm`, and
`set_initial_wf(None)` after a read kept the state that was dropped. An ED state
of a chain with its sites in another order now raises ValueError
(`tests/test_audit_2026_12_23_carry20.py`).

On `"python"`, the non-Hermitian KPM in a conserved sector stays in its sector.
Bosonic chains gave numbers of 1e6 to 1e10 for a density below 1, silently.
`evolve_and_measure` with a non-Hermitian H gives the normalized average on ED
and with `tevol_method="MPO"` on `"python"` and v3, as it did with TDVP; it gave
the average of the decaying state (v2 still does). `get_charge_gap` next to pairing no longer takes a mixture
of the sectors N-1 and N+1 for the sector N, 0.05 for 0.437 on ED and in 5 of 14
runs on v3. The correlators with `submode="EX"` and `submode="SECTOR"` solve
again when a keyword of the search, `mpomaxm` or another solver setting changes,
where they kept the first answer. Two of the four starts of a non-Hermitian solve
in a sector come from the lowest product states of its blocks
(`tests/test_audit_2026_12_23_keys21.py`).

`gs_energy_generalized` of a non-Hermitian H solves again at the lambda it found
and goes on while a lower real part comes out. On `"python"` 6 of 12 fermion
chains with A = 1 + N/2 gave the level of another charge, for instance -0.417 for
-0.529. A call takes about twice the time
(`tests/test_audit_2026_12_23_keys21.py::test_lowest_generalized_eigenvalue_of_a_lossy_chain`).

`get_charge_gap` starts its penalty at the size of the hoppings of H and not at
1. In units of 1e-3 the gap on v3 was 0.4034 for 0.2713, silently, and in units
of 1000 the call took 21 solves for 3. `lagrange=` gives the penalty by hand as
before (`tests/test_audit_2026_12_23_levels18.py::test_charge_gap_does_not_depend_on_the_units`).

`exponential(mode="ED")` works above 2000 states, where it raised, and a time
evolution, a fluctuation or `submode="TD"` with H set as an MPO works on v3,
where it raised (`tests/test_audit_2026_12_23_mpo19.py`). So do CVM,
`submode="TDZ"`, `get_gr` and `get_charge_gap`, and `"python"` takes an MPO as
its H too.

New warnings: when the effective couplings leave out more than 10 percent of H,
when `get_excited` finds a level below the stored ground-state energy, and when
two of its states overlap.

## The 2026-12-23 models and operators

The total spin `S2` of a site is S(S+1). On a spin-2 site it was wrong
on v2, v3 and `"python"`: 4.8 in a Heisenberg chain and 0 for a state
polarized with m = -2, where it is 6
(`tests/test_audit_2026_12_23_models.py::test_total_spin_of_a_spin_two`).

`get_fermionic_parity()` on DMRG gave 0 on `Spinful_F_Fermionic_Chain`,
where F is the name of an orbital and not of the parity of a site, and
raised an AttributeError on the native spinful and on the mixed chains.
It now gives (-1)^N on all of them, and a ValueError on a chain with no
fermionic site.

The factors of a term are sorted by site before its charge is read. A
Dzyaloshinskii-Moriya term written as `Sx[j]*Sy[i]` with j > i was
refused in a conserved sector, and is accepted now. `conserved_qn_names`
of such a chain gives `('Sz',)`, where it was empty.

The atom of `atomtk` (`atom.generate_atom`) has the number of electrons
that is asked, in any unit of energy. The penalty that selects the
filling was 200 whatever the unit, so an atom written in meV came out
with the wrong filling. For `Ne=2` it had 5 electrons and an energy of
-30.10 eV, where the right one is -13.868 eV, and for `Ne=3` it had 5
electrons and -32.10 eV, where the right one is -20.903 eV. The penalty
now follows U, J and the one-body term, and `lamb_Ne=` still sets it by
hand. The levels
at the right filling do not move, and the levels of the other fillings
do. Entries of `tij` below 1e-6 in the unit of the caller are no longer
dropped
(`tests/test_audit_2026_12_23_small9.py::test_the_atom_has_its_electrons_and_the_hund_energy`).

On `"python"` the MPO of a long-range H takes a QR sweep before its SVD
sweep. The operator moves by about 1e-7 of its norm at 30 to 80 sites,
and the energy is the same to eight decimals at 24 sites.

The sum and the difference of two MPOs on v3 are truncated by one SVD of
the direct sum, as on `"python"`. The difference of two close operators
lost its accuracy before. On 8 sites the error of [(H + eps V) - H]/eps
goes from 7.5e-4 to 1.4e-9 at eps = 1e-6, and from 3.1e-2 to 1.5e-8 at
1e-7
(`tests/test_audit_2026_12_23_cpp10.py::test_difference_of_two_close_mpos`).
A chain in a conserved sector on v3 takes the same sum
(`tests/test_audit_2026_12_23_sectors14.py::test_difference_of_two_close_mpos_in_a_sector`).

The correlation matrix by one sweep on v3 builds its closing blocks once.
Only its rounding can change. The test holds it to 1e-11 of the route pair
by pair
(`tests/test_audit_2026_12_23_cpp10.py::test_correlation_matrix_of_free_fermions`).

Spins 3/2 and 5/2 have the operators S+ and S- on v3, `"python"` and
`julia_live`. A coupling of the XY kind on them was refused in a conserved
Sz sector, and it runs now, with the energies of ED in the sector
(`tests/test_sector_conservation.py::test_xy_coupling_of_large_spins_in_a_sector`).
v2 does not have them. No number moves.

These calls raised and now answer:

- `applyinverse` with a number, which divides the state by it, on MPS and
  on ED
  (`tests/test_audit_2026_12_23_task12.py::test_inverse_of_a_number`);
- the names `"+-"` and `"-+"` on the interleaved spinful chain and on
  the mixed chains (IndexError);
- an operator with a constant on an ED state of a parafermion chain
  (KeyError);
- the Fermi string `F` on the ED of a fermionic chain (ValueError);
- a Lindbladian written with the quadratures X and P (ValueError);
- `get_magnetization(mode="ED")` with `T=` or with `wf=` (TypeError);
- `generate_bilinear` with the couplings as a matrix, an array, a nested
  list or a sparse one
  (`tests/test_audit_2026_12_23_edge10.py::test_ising_couplings_as_a_matrix`);
- a number c as an operator in `vev`, `toMPO`, `applyoperator`,
  `exponential` and `set_hamiltonian`, which is c times the identity, the
  0 of an empty sum included
  (`::test_a_number_is_that_number_times_the_identity`);
- `sum()` over a list of ED states.

These calls raised and now answer: excited levels of a boson sector on
`"python"`, whose charge penalty was too weak (`tests/test_audit_2026_12_23_penalty15.py`); the ED
readers and the ED time evolution of a chain whose H is an MPO; the sectors
`Nb` and `Sz` of `SpinBoson_Chain` on ED; `C`, `Cdag` and `N` of a
`Majorana_Chain`; and `channel_poles` and `channel_thermo` with two channels on
chains of two sites (`tests/test_audit_2026_12_23_operators14.py`, `tests/test_audit_2026_12_23_nrg14.py`). The ground states of
the boson sectors were right and do not move.

## The 2026-12-23 results of `julia_live`

- `submode="CVM"` with a `cvm_maxm` different from `maxm` had a random
  sign, since the ground state was solved again in the middle of the
  call: 4 of 8 calls came with the opposite sign. The state of the chain
  is now handed over and kept
  (`tests/test_audit_2026_12_23_julia.py::test_cvm_at_its_own_bond_dimension_has_the_right_sign`).
- Real-time evolution (TD, TDZ and the evolution of an observable), and
  the resolvent by sweeps (`applyinverse`, `submode="CVM_explicit"`),
  expand their start when a term of H skips a site, as v3 and `"python"`
  do. On a 4-site Hubbard chain the occupation of the first orbital was
  0.376 off, and the TD spectrum 0.54 of its peak off. Both follow ED
  now (`test_end_occupation_moves_as_in_ed`,
  `test_end_orbital_spectrum_matches_ed`).
- METTS takes its long steps with the energy measured from the state,
  and expands a sample when a term of H skips a site, in imaginary and in
  real time. A sample that the operator annihilates counts as zero.
- The sum and the difference of two MPOs are truncated by an SVD of the
  direct sum. The difference of two close operators lost its accuracy
  before: [(H + eps V) - H]/eps at eps = 1e-6 gave 0.2994 for 0.4070 on
  a ground state, and agrees with `<V>` now
  (`test_difference_of_two_close_mpos`).

## The 2026-12-24 speed of `"python"`

Nothing here was wrong before. The numbers move by less than the truncation
error of the calculation.

- Two-site TDVP (`submode="TD"`, `submode="TDZ"`, `evolve_and_measure`)
  runs on charge blocks when H conserves a charge and the state has one
  value of it. On a truncated evolution the state moves by up to 1e-8 in
  the infidelity, against 3e-6 of truncation error, and a TD spectrum at
  `maxm=40` on 20 spins by 1.5e-4 of its peak
  (`tests/test_block_tdvp.py`).
- The excited states of a conserved sector run on charge blocks. The
  energies agree with the dense route to 1e-8 or better, and the random
  starts are other ones (`tests/test_sector_block_excited.py`).
- The last sweeps of a plain ground state run on charge blocks when H
  conserves a charge. The energies move by less than 1e-11 in the chains
  that were compared (`tests/test_block_plain_gs.py`).
- `CVM_explicit` sweeps charge blocks when the operators have a definite
  charge, a weight of 1e-9 outside it included. A curve moves by up to 2e-7
  of its peak in the cases measured
  (`tests/test_block_resolvent.py`).
- The KPM recursion runs on charge blocks when `kpmmaxm` is at least 48 and
  the operators have a definite charge. A curve moves by its truncation
  error: 6e-7 of the peak at `kpmmaxm=100` on 20 spins, 1.4e-5 at 60
  (`tests/test_block_kpm.py`).
- `get_bond_entropy` moves by rounding.
- `vev` of an operator on a few sites is read from the environments of the
  state instead of an MPO sweep. A value moves by rounding
  (`tests/test_python_local_vev.py`).

## 2026-12-24: Sz sectors of spinful fermions on spinless modes

These calls raised and now answer:

- `set_conserved_sector(Sz=...)` and `(Nf=..., Sz=...)` on DMRG, on
  `Spinful_Fermionic_Chain` (and the classes made from it) and on
  `Mixed_Spin_Fermion_Chain`. `Nf` alone stays refused on a chain with spin
  and fermion sites
  (`tests/test_interleaved_sz_sector.py::test_sector_energy_is_the_ed_one`,
  `::test_mixed_chain_sector`);
- `get_correlation_matrix`, `get_correlation_entropy` and
  `get_four_correlation_tensor(ctmode="explicit")` in a sector that fixes
  `Sz`, on every spinful chain and on ED: the entries that change the spin
  are zero (`::test_correlation_matrix_in_the_sector`).

What changes a number or the place of an error:

- The default sectors of `submode="SECTOR"`, `get_spectral_function` and
  `get_spin_spectral_function` on these two classes are now those of `Nf` and
  `Sz` when H conserves both, as on `Spinful_Fermionic_Chain_Native`, and
  not of `Nf` alone. A curve with all the states of the sectors is the
  same. With a finite `nex` it holds more of the weight, and on a ground
  level degenerate in Sz it is the curve of one Sz, with a warning.
  `conserve=("Nf",)` gives the old sectors. On a chain with both spin and
  fermion sites `submode="SECTOR"` raised before.
- The ground state of a sector on `"python"` moves at the level of its
  truncation when a term of H skips a site, since the first sweeps now mix
  H|psi> into the density matrices. On a spinless ladder, a native Hubbard
  ladder and a J1-J3 spin chain the energies agree with the old ones within
  the spread of the random starts
  (`::test_twelve_orbitals_agree_with_the_native_chain`).
- On a chain pinned to `mode="ED"` an empty `Sz` sector now raises in
  `set_conserved_sector` and not at the first calculation.

## Combinations that did not work, 2026-12-24

One number moves:

- the trace of an operator in a conserved sector (`trace`, and the
  `.trace()` of `toMPO`) on v3 and `"python"` was the trace over the whole
  Hilbert space, 29.10 for the 9.357 of the sector on a 5-site chain. It is
  the trace over the sector now, as with `mode="ED"`
  (`tests/test_holes_2026_12_24.py::test_trace_in_a_sector`).

One call returned a number of another state and raises now:

- `timedependent.evolution_DC` with DMRG on a chain with a non-Hermitian H
  evolved the Hermitian ground state of the session, up to 0.37 off ED
  (`::test_quench_correlator_refuses_a_non_hermitian_chain`).

These calls raised on v3 and `"python"` and now give the answer of ED:

- `evolve_imaginary_time`, `evolve_imaginary_time_and_measure` and
  `get_nh_levels` in a conserved sector
  (`::test_imaginary_time_in_a_sector`, `::test_nh_levels_in_a_sector`);
- with H set as an MPO of `toMPO`: METTS, `evolve_imaginary_time`,
  `exponential`, `applyinverse`, `nhdmrg`, `get_nh_levels`,
  `get_krylov_spectrum`, `get_dos`, `evolve_and_measure_biorthogonal`,
  `get_distribution`, `is_zero_operator`, `submode="SECTOR"`, and
  the sum of an MPO with a number or with an operator expression
  (`::test_hamiltonian_as_an_mpo`,
  `::test_non_hermitian_hamiltonian_as_an_mpo`,
  `::test_krylov_and_sector_spectra_of_a_hamiltonian_as_an_mpo`);
- `get_site_entropy`, `get_pair_entropy` and `get_mutual_information` on
  the spinful, native Hubbard, mixed, boson and parafermion chains, for DMRG
  and ED states (`::test_entropy_of_two_sites_is_that_of_the_rest`,
  `::test_entropy_of_two_modes_of_a_spinful_chain`);
- `hadamard_product`, `elementwise_map` and `get_participation_entropy` in
  a conserved sector (`::test_elementwise_products_in_a_sector`);
- `pickle` of a solved v3 chain, of its states and of its `toMPO` operators,
  which a parallel scan returns
  (`::test_pickle_of_a_solved_chain_and_its_states`);
- `get_correlation_matrix` and what is built on it, in a sector that fixes
  $S^z$ of a native Hubbard chain, and with `basis="Nambu"` in every sector
  (`::test_correlation_matrix_of_a_hubbard_sector`);
- `get_dos` in a conserved sector, and `method="purification"` on every
  chain (`::test_density_of_states_in_a_sector`,
  `::test_density_of_states_of_fermions_by_purification`).

- `evolve_imaginary_time` warns when `<H>` rises along the evolution, which
  is an error of the truncation at `maxm`. No number changes.
- In a conserved sector, `get_dynamical_correlator` takes a pair that changes
  the charge with every submode, on DMRG and ED. Only KPM and SECTOR did
  (`tests/test_sector_pair.py`).

## The correction vector of a state of small rank, 2026-12-24

- `CVM_explicit` and `CVM` on v3 and `"python"`: where the sweeps did not
  converge (they warned), they now do. On 6 sites with C_3 on a state of two
  particles the curve was 8e-2 of its peak off at omega=3, and is 2e-6 off
  (`tests/test_sector_pair.py::test_correction_vector_of_one_particle`).
- `applyinverse` by two-site sweeps (`inverse_solver="sweep"`, the default for
  a shifted Hermitian H): the same cure, from a residual of 0.26 to 1e-11 on
  that state (`::test_inverse_by_sweeps_on_one_particle`).

## Thermal averages on DMRG, 2026-12-24

- `vev(O, T=T)` with T>0 raised on DMRG. On v3 and `"python"` it is now the
  thermal average by purification, for every chain, and the canonical average
  in a conserved sector (`tests/test_thermal_dmrg.py`).
- `vev(O, T=T, npow=n)` raised on ED for n>1, and gives Tr[rho O^n] now.
- `get_correlation_matrix(T=T, mode="DMRG")` ignored the mode and answered
  with ED. It is now the matrix of the purified state on v3 and `"python"`.
  Without `mode=` it stays the exact trace.
- `get_dynamical_correlator(T=T)` raised on DMRG. It is now the thermal
  spectral function on v3 and `"python"`, for every chain
  (`tests/test_thermal_spectrum.py`). On ED, a pair that changes the charge
  of a conserved sector raised, and is now averaged over the sector.
- `get_excited_states(method="state_averaged")` raised in a conserved sector
  and on v3. It runs in both now, on v3 through the `"python"` solver
  (`tests/test_state_averaged_dmrg.py`).
- A sector of `Nf` alone on a chain with electrons and spins, and of `Nb` or
  `Sz` alone on a chain with bosons and spins, raised on DMRG. They work on v3
  and `"python"` (`tests/test_mixed_nf_sector.py`). The v3 extension has to be
  rebuilt.
- On an infinite chain the excitations, the spectral weights,
  `apply_operator`, `overlap` and `summps` raised for a cell of more than two
  sites, and the last three also for a coupling longer than the cell. They work
  on v3 and `"python"` (`tests/test_infinite_large_cell.py`).
- `exponential(h, wf)` and `evolve_WF(h, wf)` raised on DMRG for an h that is
  neither Hermitian nor anti-Hermitian, and run now
  (`tests/test_exponential_general.py`).
- `get_spectral_function`, `get_spin_spectral_function` and `get_gr` raised a
  `TypeError` for `T=`, and give the thermal ones now, on DMRG and ED
  (`tests/test_thermal_spectral_function.py`). `get_distribution(T=T)` too.
- The two spectral functions raised for an H that conserves no charge (a
  pairing term, a transverse field), and with `submode=`. They are sums of
  `get_dynamical_correlator` there, with a warning in the first case.
- `get_dos(mode="ED")` was zero where the band of the sector is narrow against
  `delta` (one level in the sector gave an integral of 0). The half
  width of its axis is at least five broadenings now, on DMRG too, and in a
  sector ED takes the axis of the whole band, as DMRG does. Before, the peaks
  of the two routes differed by up to a factor of 2 in height. The default grid
  of energies is wider where `delta` is not small against the band
  (`tests/test_audit_2026_12_24_readers.py`, also for the next three).
- KPM of a `Spinon_Chain` in a sector raised on DMRG, and
  `Lindblad_Chain.get_spectrum(start=)` on spins with bosons. Both work now.
- On v3, `apply_operator` and `summps` of an infinite chain returned a state
  without a norm when `maxdim` cut too much. They raise now, as on
  `"python"`.
- `get_excited_states` of a non-Hermitian H warns when `maxm` truncated the
  search, since a level between the returned ones can then be missing.
- On v3, a sector of `Nf` alone on a chain with spins could stop above the
  ground state (3.6e-4 at 12 sites and `maxm=80`). Its sweeps take a noise of
  at least 1e-5 now
  (`tests/test_mixed_nf_sector.py::test_both_backends_agree_at_a_larger_size`).
- In a sector of `Sz` on `"python"`, `vev(Sx[i]*Sx[i])` raised, since the
  S+S+ of its expansion was refused though it is zero on a spin 1/2.
- `get_dynamical_correlator(mode="ED", T=T)` raised without `submode="ED"`,
  which is the default there now.
- `Lindblad_Chain` raised for a chain with fermions or parafermions, and
  takes every site type now (`tests/test_lindblad_fermions.py`).
- `get_krylov_spectrum` raised in a conserved sector on DMRG. It gives the
  levels of the sector now on v3 and `"python"`
  (`tests/test_krylov_sector.py`).
- `get_rdm(mode="ED")` and the bond entropy of an ED state raised, and are
  computed now. `get_gr` in a conserved sector raised, and runs now, in both
  modes (`tests/test_ed_reduced.py`).
- `get_gr` and `get_two_particle_density_matrix` were missing on
  `Spinful_Fermionic_Chain_Native`. The modes are those of its `C`, 2i up and
  2i+1 down on site i (`tests/test_native_electron_readers.py`).
- `get_density`, `get_magnetization`, `get_gr`, `get_kondo_spectrum` and
  `get_esr_spectrum` were missing on `Mixed_Spin_Fermion_Chain`. `site` is
  the location of the chain, and `get_gr` counts 2k up and 2k+1 down on the
  electron location k (`tests/test_mixed_chain_readers.py`).
- `get_charge_gap` was missing on `Bosonic_Chain`, and works also in a sector
  of `Nb` (`tests/test_boson_charge_gap.py`).
- `wf.get_dm(inds=...)` raised on `Spinful_Fermionic_Chain_Native` for a DMRG
  state (`tests/test_native_electron_readers.py`).
- `get_rdm(mode="ED")` and the site, pair and bond entropies of an ED state
  raised on `SpinBoson_Chain` and `Majorana_Chain`
  (`tests/test_ed_reduced.py`).
- `get_gaussian_state` raised in a conserved sector. A state with the
  particle number of the sector is built in it now, on DMRG and ED
  (`tests/test_gaussian_mps.py`).
- `evolve_and_measure(operator=O, h=h1, T=T)` raised a `TypeError`. It is now
  the quench from the thermal state of the Hamiltonian of the chain,
  evolved with `h1`, on v3, `"python"` and ED, also in a conserved sector
  (`tests/test_thermal_quench.py`).
- A `Spinon_Chain` at T>0 averaged over the states with empty and double
  sites too: <Sz0 Sz1> of 4 sites was -0.053 at T=0.5, and is -0.132 now, that
  of the spin chain. This holds for `vev`, the profiles, the correlators,
  `get_distribution` and `evolve_and_measure`. The Kondo and ESR spectra of
  such a chain are those of the spin chain too, at every T. A correlator of
  operators that move a spinon raises at T>0.
- `get_distribution` on DMRG of an operator that is a constant in the space,
  such as the charge of the sector, had an integral between 0 and 1.22, or
  raised. Its axis is at least ten broadenings wide now.
- `get_spectral_function` and `get_spin_spectral_function` read a positional
  `nex` as the temperature when H conserves no charge.
- `get_rdm(i=-1)` stopped the process on v3. It is the last site now, as on
  ED.
- In a conserved sector, `submode="EX"` of a pair that changes the charge
  refuses and names `submode="SECTOR"`.
- `gs_energy_generalized` raised on ED, on v3 below 3 sites and on one site.
  For a Hermitian H it is a dense solve there now
  (`tests/test_dmrg_generalized.py`).
- `Spinful_Fermionic_Chain_Native` had no `get_gaussian_state`. It has the one
  of the interleaved chain now, with the same modes
  (`tests/test_gaussian_mps.py`).

- `get_gr` of a non-Hermitian H raised. It is now the average between the left
  and the right ground state, on v3, `"python"` and ED, also in a conserved
  sector (`tests/test_holes_thermal_nh_2026_12_24.py`).
- `get_kondo_spectrum(mode="DMRG", order=2, submode="KPM", T=T)` raised at
  T>0. It takes the thermal state of the sample now, on v3 and `"python"`, and
  gives the curve of `mode="ED"` (`tests/test_holes_thermal_nh_2026_12_24.py`).
- `wf.get_dm(inds=...)` raised on `Bosonic_Chain`, `SpinBoson_Chain` and
  `Mixed_Spin_Fermion_Chain`, and for an ED state in a sector. It is the matrix
  of $\langle a_j^\dagger a_i\rangle$ there now, with the modes of `get_gr` on
  a mixed chain (`tests/test_holes_thermal_nh_2026_12_24.py`, also for the
  next one).
- `get_two_particle_density_matrix(T=T)` raised, and is the thermal average
  now, on v3, `"python"` and ED, also in a conserved sector.
- `get_spectral_function` and `get_spin_spectral_function` raised with
  `mode="ED"` and on a v3 chain of 2 sites. They sum over every state of the
  sectors there now (`tests/test_spectral_function_ed.py`).
- `gs_energy_fluctuation(T=)` raised on DMRG and worked on ED. It is
  $\sqrt{\langle(H-\langle H\rangle_T)^2\rangle_T}$ on both, so its square
  over $T^2$ is the specific heat. `get_participation_entropy(T=, mode="ED")`
  returned the number of the ground state, and raises `TypeError` now as DMRG
  does.
- `get_rdm(T=)` and `get_mutual_information(i=, j=, T=)` raised. They are those
  of the thermal state now, on v3, `"python"` and ED, also in a sector.
- On `"python"` in a conserved sector a term with two operators of one site
  could be dropped as zero, in $H$ and in an observable. The product was taken
  in the opposite order, so $n_ic_i^\dagger c_j$ vanished and
  $c_i^\dagger n_ic_j$ did not. The same order was wrong in the test that
  decides whether the charge blocks can be swept. This is an error of the same day
  (commit 59f0e567).
- `get_full_SS_correlator()` without `es=` raised in a sector of $S^z$, where
  the three components had two default grids.
- `timedependent.evolve_and_measure()` and `evolution_ABA()` raised an
  `AttributeError` on a chain pinned to ED with `mode = "ED"`, and on two sites
  with `itensor_version=3`, where the ground state is the one of ED. They run
  on ED there now.
- `Mixed_Spin_Fermion_Chain` has `get_density_fluctuation()`,
  `get_onsite_pairing()`, `get_charge_gap()` and
  `get_two_particle_density_matrix()`. `get_correlation_matrix()` and the
  correlation entropy take there, by default, the up and the down electron of
  each fermion location. They raised without `operators=`.

## Sketched sums in a conserved sector, 2026-12-24

On `"python"`, in a conserved sector, one apply, one sum of 4 states or
more, BiCGSTAB and ROOTN take the random sketch now, projected on the
sector. Where `maxm` cuts, the numbers move within the error of the
truncation (`tests/test_sketch_sector.py`). `compress_method="deterministic"`
gives the old ones.

On v3 the same operations in a sector, and KPM and NH-KPM, take a sketch
inside the charge blocks. The numbers move within the error of the truncation.
On 12 sites with `kpmmaxm=20` the KPM curve is off ED by 6.9e-4 of the peak on
spins and 9.5e-4 on fermions, against 5.1e-4 and 9.1e-4 with
`"deterministic"`. On 30 sites at `maxm=60` a curve takes 12 s against 32 s on
spins and 25 s against 83 s on fermions. BiCGSTAB at `maxm=40`, 1.0
below the ground state, goes from 13 to 5.2 s on 30 spins and from 5.7 to
4.2 s on 20 fermions, with a residual of 3.9e-4 against 5.9e-4 and 1.7e-3
against 2.7e-3. The exponential at t=1 on 20 sites goes from 5.7 to 1.2 s and
from 24 to 3.9 s. exp(-H/2) goes from 16 to 8 s on spins and from 27 to
10 s on fermions there. ROOTN at one frequency on 20 spins goes from 32 to
8.8 s. NH-KPM on 8 spins at `kpmmaxm=10` goes from 21 to 5.4 s and is off ED by
2.7e-3 against 5.0e-3. `compress_method="sketch"` does not warn there any more.

## Real-time exponential by a Chebyshev expansion, 2026-12-24

On v3 and `"python"`, `exponential(-1j*t*h, wf)` without `nt` and `nt0`, and
`evolve_WF` without `dt`, sum the Chebyshev expansion of the exponential. The
numbers move within the truncation: on 20 spins at t=1 the error goes from
3.9e-5 to 1.0e-5 at `maxm=60` and from 6.7e-4 to 8.0e-4 at `maxm=24`
(`tests/test_sketch_sector.py::test_exponential_matches_the_dense_one`).

## The imaginary-time route of a non-Hermitian ground state, 2026-12-24

- `gs_energy()` and `get_nh_levels()` of a non-Hermitian H on v3 and
  `"python"` take other steps to the same levels, so a converged energy moves
  inside its certificate only (below 1e-5 on the chains tested). What
  changes is which level is found when the levels spread far in Im (strong
  loss, imaginary couplings larger than the real ones): the shift is now the
  complex <H>, and `get_nh_levels()` finds the lowest level where it could
  miss it before. `gs_energy()` went to NH-DMRG there, in 11 of 40 random
  6-site chains, and in 1 of 40 now
  (`tests/test_implicit_evolver.py::test_lowest_level_far_in_im_of_the_next_one`).

- `gs_energy()` and `get_nh_levels()` of a non-Hermitian H on v3 and
  `"python"`: a lower level that has not converged is now followed also when
  the coefficients of H are larger than one, and `get_nh_levels()` follows it
  too. A real 7-site chain with hoppings of about 3 and of opposite sign to the
  left and to the right gave the level 0.02 above the lowest, with no warning.
  It now gives the lowest one in 20 of 20 starts on both backends
  (`tests/test_implicit_evolver.py::test_real_chain_with_hoppings_of_opposite_sign`,
  `::test_get_nh_levels_follows_a_lower_ritz_value`). With hoppings of about 10
  a level up to 0.03 above the lowest can still come back.
- In a conserved sector `gs_energy()` of a non-Hermitian H took NH-DMRG and
  now takes the imaginary-time route on v3 and `"python"`, as without a
  sector, with NH-DMRG after it when the check fails. Where NH-DMRG stood
  still the energy changes: on 12 sites of a non-reciprocal chain with a
  staggered imaginary field, whose lowest levels are a complex pair, it
  returned a state of residual 0.14 with a warning, 0.011 above the level.
  A sector where H conserves a further charge stays on NH-DMRG
  (`tests/test_implicit_evolver.py::test_steps_in_a_sector_keep_it`).

## The correction vector of a non-Hermitian chain, 2026-12-24

- `CVM_explicit` and `CVM` of a non-Hermitian H on v3 and `"python"`, at
  frequencies inside its levels: the local solve stood still at a finite
  residual, and the sweeps did not converge (mostly with a warning). It converges now.
  On random 8-site chains with complex fields the curves were up to 45
  percent of their peak off against ED, and are below 1e-6 off
  (`tests/test_nh_resolvent_sweeps.py`).
- `submode="KPM"` of a non-Hermitian H with $H^T=H$ and $A^T=B$ takes half
  of the vectors for the same moments. A curve that `kpmmaxm` truncates moves
  inside its truncation error, by 3e-5 of its peak on 12 sites at 40.
- `get_excited_states(n>1)` of a non-Hermitian H on v3 and `"python"`: the
  states of a search that `maxm` truncates are now brought to the best ones
  of that bond dimension. On 10 sites at `maxm=30` the energies were 1e-4 to
  2e-4 off against ED and are 1e-9 off
  (`tests/test_nh_excited_states_repair.py::test_states_at_a_bond_dimension_that_truncates_the_krylov_space`).
- When `maxm` truncates that search so much that its order of the levels is not
  known, it could skip one of the n lowest levels. On random complex 6-site
  chains at `maxm=4` one of the four lowest was missing in 5 of 11 draws, and
  in none of the 4 of them that were repeated with the new steps, which take all
  states of the search and not the n lowest. The warning that a level can be
  missing stays, and in a conserved sector the states are now improved too
  (`::test_no_level_is_skipped_at_a_small_bond_dimension`).
- The same search keeps a space of the size that ARPACK keeps from one restart
  to the next. It returns more copies of a degenerate level, 4 to 6 of a
  7-fold one where it returned 2, so the list of the n lowest states can
  change there
  (`::test_highly_degenerate_level_is_found_several_times`).

## Infinite chains, 2026-12-24

No number of a converged state changes beyond roundoff. These calls raised and now answer:

- `excitation_energies`, `excitation_gap`, `spectral_weights` and
  `dynamical_structure_factor` with couplings that reach past the next cell,
  on v3 and `"python"`
  (`tests/test_infinite_long_range_excitations.py`);
- `local_excitation_gap(window>0)` on v3, and on a cell of two sites on both
  backends, where an odd window is rounded up with a warning
  (`tests/test_infinite_readers.py::test_windowed_local_gap`);
- `overlap`, `apply_operator` and `summps` on v3 with `gs_method="idmrg"`
  (`::test_v3_idmrg_algebra_against_python`).

A VUMPS run that stayed at a gauge mismatch between 1e-9 and 1e-6, because
`maxm` cuts a multiplet of Schmidt values, converges now in most cases, so
`converged` is True where it was False. The energy moves by less than 1e-12
(`::test_vumps_converges_when_maxm_cuts_a_multiplet`).

## Four checks that did not see their error, 2026-12-24

- `submode="TD"` and `"TDZ"` at the default `dt`, with a `delta` above 0.5:
  the step is at most 0.05/`delta` now. With the couplings, `delta` and the
  frequencies times 50 the curve was 3.6 percent of its peak off where the
  lines lie low, and is below 0.1 percent off now
  (`tests/test_audit_2026_12_23_spectral2.py::test_td_of_low_lines_under_a_wide_broadening`).
- `get_dos` on DMRG with `kpmmaxm` left at its default: the Chebyshev vectors
  get the full bond of the chain when it is at most 128, so a short chain has
  no truncation error (2e-3 in a moment before, on a Kondo chain of 4 sites
  with two electrons). `info["certificate"]` is the estimated error of the
  moments, 10 times the residual, and the warning is raised above 5e-3 of
  it, half of the residual that it took before
  (`tests/test_many_body_dos.py::test_dos_of_a_sector_at_its_default_bond_dimension`).
- `submode="TASK"` with neither `pad_bonds` nor `expand_bonds`: the call
  enlarges its tangent space by itself when its checks say that the curve
  can be off, and warns when that does not converge inside a limit of cost.
  On 5 spins with one magnon the curve was 12 percent of its peak off without
  a warning and agrees with ED to rounding now. `variance=False` gives the
  old curve. `get_stm_spectrum` takes the same route
  (`tests/test_task_own_rounds.py`).
- `Lindblad_Chain.get_spectrum()`: `res` holds the residual
  $\lVert\mathcal L r_k-\lambda_k r_k\rVert$ for the first six levels, where
  it held the change of the level with the number of snapshots. A
  `GapWarning` says when the slowest mode found is not converged; it does
  not see a slower mode that was missed. The levels do not move
  (`tests/test_lindblad.py::test_a_wrong_gap_warns`).

## A ground state that maxm truncates, 2026-12-24

`gs_energy()` on v3 and `"python"` raises a `TruncatedGroundStateWarning`, a
`RuntimeWarning`, when the truncation leaves an error on the energy of about
3e-6 of the sum of the couplings or more. A Kondo chain of 4 cells at
`maxm=24` stopped 1.7e-3 to 1.1e-2 above ED without a warning. No number
moves. `gs_certificate["error"]` is the estimate, and with `maxde=` the
fluctuation judges the state as before
(`tests/test_gs_convergence_check.py::test_a_state_that_maxm_truncates_warns`).

## The correction vector of ED, 2026-12-24

`submode="CVM"` on `mode="ED"` takes every frequency from one Lanczos run,
which stops at a relative residual of 1e-9. It was one conjugate gradient
solve per frequency. The curve moves by about 1e-10 of its peak on small random
chains, and by 1e-8 on 12 spins at `delta=0.1`. Its distance to the exact sum
over the spectrum went from between 1e-10 and 6e-10 to between 1e-13 and 3e-11
on the small ones, and from
1.1e-8 to 6e-12 on the 12 spins. A non-Hermitian H does not take this route
(`tests/test_dynamical_correlator.py::test_ed_cvm_solves_every_frequency`).

## Fixes of the evening hunt of 2026-12-24

- `Spinon_Chain.get_magnetization(T=, mode="ED")` and
  `get_correlator_spinless(T=, mode="ED")`: the average is over the states with
  one particle per site, as every other reader. <Sx> and <Sy> were averaged
  over empty and double sites too, up to 0.06 off, next to a right <Sz>
  (`tests/test_audit_2026_12_24_spinon_thermal.py::test_averages_are_those_of_the_spin_chain`).
- `get_correlator_spinless(mode="ED")` and `get_pairing(mode="ED")`: a site past
  the end of the chain raises `IndexError`, where it returned 0, and a negative
  site counts from the end as on DMRG
  (`tests/test_audit_2026_12_24_hunt.py`).
- `set_hamiltonian(H2, restart=False)` with a state that no read had taken yet
  (`set_gs()`, `set_initial_wf()`, `promote_to_dense()`): the state is the start
  of the next solve. `gs_energy()` returned <x|H2|x>, for instance -0.591 for
  -2.398 on a promoted chain (`tests/test_audit_2026_12_24_hunt.py`).
- `submode="SECTOR"` and `get_spectral_function()` after `promote_to_dense()`:
  the reference is the sector that the chain left, whose state it still holds.
  They measured the global ground state, 0.43 off a peak of 0.52 on 5 spinless
  fermions with two particles
  (`tests/test_audit_2026_12_24_hunt.py::test_sector_spectrum_of_a_promoted_chain`).
- `set_initial_wf(x)` on a chain that answers by ED makes x the state, as
  `set_gs(x)`. It was dropped without a message. An MPS raises `TypeError`.
- An operator on a mode past the end of a fermionic chain raises `IndexError` on
  `mode="ED"`, as on DMRG. It was the zero operator, also as a term of H.
- `impurity_didv` and `shared_bath_didv` of a cluster that breaks the spin flip,
  as in a magnetic field: the curve is the sum of the two spin spectra. It was
  twice the spin-up one, so one Zeeman line was nearly lost and the other nearly
  doubled (0.47 and 20.9 for 10.8 each on a free level). The curves without a
  field do not change
  (`tests/test_audit_2026_12_24_hunt.py::test_didv_of_a_cluster_in_a_field_has_both_zeeman_lines`).
- `kondo_temperature(definition="local")` warns when the field polarizes the
  impurity by more than 0.05. T_K is then too large and goes to 0.2 B. No number
  changes.
- `get_distribution(mode="ED")` at the default `scale`: the window follows X when
  a value of X is above 9. The weight of the values from 9.5 to 10 was dropped
  without a message, so a polarized chain of 10 sites with X = 2 Sz gave zero.
  Larger values raised and now work, and an explicit `scale` that is too small
  raises with the value to give.
- `gap.sector_gap` with `|d|` below 1 (a density N/L): it returned the gap of a
  neighbouring sector, 0 for 0.041 on 12 sites.
- `analyticcontinuation.imag2real` of a function of one or two poles gives the
  function, where it gave NaN at every frequency when the fit had more points
  than the function needs.
- `functionfit.fit` of a function whose minimum is above 1e8 returns the best
  parameters, where it returned 0.
- A real-time spectrum or `evolution_ABA` whose operator annihilates the state
  exactly (`Cdag` on a full sector) is zero on v3 and `"python"`. It raised, or
  it ended the process on v3.
- `get_kondo_spectrum(mode="DMRG")` on a ground state of small bond dimension,
  such as a Hubbard chain polarized by a field: the spin-flip step is there and
  at its energy. The interleaved chain lost it (0.58 of the peak off ED), and
  the native one had it at the energy of an isolated orbital (0.36 of the peak
  on 4 sites). A space that passes the new check gives the same numbers
  (`tests/test_kondo_task_space.py`).
- `submode="TD"` and `"TDZ"` with `tevol_method="TEBD"` or `"MPO"`, and `"TD"`
  and `"TDZ"` on `itensor_version=2`: the default `dt` is shorter, so that the
  second-order error stays near or below 1e-2 of the peak. It was up to 8.6e-2
  with no warning on 6 sites, and TDZ blew up on 24 sites. `"TDZ"` with `"TEBD"`
  takes the TDVP step and warns; it took the MPO step. These calls take longer. TDVP,
  the default on v3 and `"python"`, does not change
  (`tests/test_audit_2026_12_24_hunt.py::test_default_time_step_of_the_second_order_integrators`).
- `submode="KPM"` on a band narrower than 10 `delta`: the line has the width
  `delta`. It was narrower and higher (a peak of 1.50 goes to 1.32 at a band of
  4.7 `delta`). A space of one energy level gives its line, and not 0 on ED or
  NaN on v3. `itensor_version=2` and `kpm_energy_truncate=True` keep the old
  scale (`test_kpm_of_a_space_with_one_energy_level`).
- VUMPS takes at least 10 starts at bond dimensions 1 and 2. At `maxm=4`, 5% of
  the solves of an Ising chain in a small longitudinal field ended in the
  metastable state, and 0 of 1467 do now, on both backends and both solvers
  (`test_vumps_does_not_end_in_the_false_vacuum`).

## The night of 2026-12-25

The record is `docs/audit_2026_12_25_hole_hunt.md`.

- `sc.copy()` on v3 and `"python"`, and the pickle of a v3 chain, keep the
  state of the chain. Their first read solved again, so a state that a solve
  does not find was lost: one promoted out of a sector (N = 2 became 4), one
  set with `set_gs()` (<Sx1> = -0.4843 became 0.0000), or a member of a
  degenerate level. `clone()` and `copy.deepcopy()` do not change. On v2 a copy
  of a chain with a set state warns that it solves again
  (`tests/test_audit_2026_12_25_state.py`).
- A solve in a sector that leaves one charge of H free checks the other blocks
  of that charge also when it follows a state from before: after
  `set_hamiltonian(H, restart=False)` on a set state that was not read, and at
  the first solve after a switch of backend. It stayed in the block of that
  state, -1.3187 for a ground state energy of -3.7977 for two fermions on two
  decoupled legs. A start given with `wf0=` or `set_initial_wf_guess()` still
  keeps its block.
- `copy.copy(chain)` has a session of its own. A solve on the shallow copy
  changed the KPM spectrum (0.19 on a peak of 0.47) and the excited levels
  (-1.955 for -2.055) of the original.
- `set_gs(x)` with an MPS on a chain that answers by ED raises `TypeError`. It
  was dropped, and every average was that of the ground state. An ED state
  given to `set_initial_wf()`, `set_initial_wf_guess()` or `gs_energy(wf0=)` of
  a DMRG chain raises `TypeError` in place of `AttributeError`.
- `gs_energy(reconverge=True)` and `get_gs(reconverge=True)` right after
  `set_gs(x)` or `set_initial_wf(x)` sweep from x and give the ground state
  energy. They returned <x|H|x> (0.856 for -2.055) unless something had read
  the state in between.
- `get_distribution(scale=...)` on DMRG with a scale below max|x|/0.95 raises
  `ValueError`, as on ED. It returned a curve with an integral of 0.31, 0.067
  or 0.005 for an exact 1. A window below 5 delta is widened to 5 delta on both
  modes; on ED it raised or gave a line much narrower than delta. A
  non-Hermitian X raises `ValueError`
  (`tests/test_audit_2026_12_25_spectra.py`).
- `kpm_energy_truncate=True` on a band narrower than 10 delta computes the
  correlator without the filter and warns. The line had 0.02 to 0.5 of the
  right width.
- `gap.sector_gap(chain, A, d)` for a charge A = u N of spacing u: the gap is
  that of N with d/u. It was the gap of a neighbouring sector where |d| is ten
  spacings or more (5.1 off 27.0 on 12 free fermions), with no warning.
- `factor` > 1 of `submode="TD"` and `"TDZ"` and of the infinite-chain S(k,w):
  the resampling spline has degree 7 and not 3. A peak rises by 1.7e-3 at w dt
  = 1 and by 5e-2 at w dt = 2. The default `factor=1` does not change.
- `submode="TDZ"` with `tmax=`: the number of steps is tmax/dt rounded up. One
  step was lost to rounding, for example at `tmax=0.3`, `dt=0.1`. `"TD"` and
  `"TDZ"` warn when the total time is too short for `delta`, and `"TDZ"` names
  `dt` when the time step is unstable.
- `submode="TASK"` with `nkry` not given, also inside `get_stm_spectrum`: the
  Lanczos takes as many steps as the curve needs, at least the 100 that it
  always took. Curves move by up to 8e-3 of the peak on Hubbard chains of 6 and
  8 sites, and by about 2e-2 on 14 sites at delta = 0.1. A given `nkry` gives
  the same numbers, and now warns when it is too small
  (`tests/test_audit_2026_12_25_task.py`).
- `submode="TASK"` at its default keywords enlarges its tangent space from an
  error bound of 0.01 of the peak on, and not 0.1, and it also reads the
  residual of the curve where several poles share one line. Curves move by up
  to 0.2 of the peak on chains of 5 to 7 sites with one or two magnons at delta
  = 0.3 and 0.6, and by about 2e-3 on a Heisenberg chain of 14 sites at maxm
  30. These calls take longer. On Hubbard chains of 10 to 14 sites this bound
  alone leaves the error against ED as it was; the entry on two rounds below
  lowers it.
- `get_dos(info=True)`: `"certificate"` is 20 times the largest doubling gap
  and not 10, so it doubles, and it warns from a gap of 4e-4 on, not 5e-4. The
  density of states does not change.
- The NRG spectra of a normal metal at T > 0 (`nrgspectral.impurity_didv`,
  `impurity_poles`, `stm_spectrum`, `spin_spectrum`, `spin_correlations`, the
  spectra of a cluster, `nrgsu2.impurity_poles`, `sharedbath`,
  `nrgclustermps.cluster_poles` and `cluster_didv`): the default Wilson chain
  is as long as T needs, and not 40 sites. It is longer for T below about 1e-4
  D at Lambda = 2 and 0.04 D at Lambda = 1.5. The change is 1 percent or less
  until T is near the last hopping of the 40 sites, and large below it:
  dI/dV(0) of a resonant level at T = 1e-8 D was 754 and is 12.44 (exact
  12.73). A chain given by hand that ends above T warns
  (`tests/test_audit_2026_12_25_nrg.py`).
- `nrgpairing.junction_poles` and `junction_spectrum` of a cluster in a
  magnetic field: the curve is the sum over both spins and not twice the spin
  up, which was 0.3 to 0.96 of the peak off dense diagonalization.
  `nrgspectral.impurity_didv` of a tip on one orbital of a symmetric cluster in
  a staggered field had the same error, 0.85 of the peak on a dimer. Without a
  field nothing changes.
- `nrgspectral.impurity_didv` and `sharedbath.shared_bath_didv` with both spins
  of one orbital in `ops`, named x_up and x_dn: each curve is half of what it
  was, and the two add up to dI/dV. Their sum was twice dI/dV. An operator
  given alone, and a `spin_factor` given by hand, do not change.
- `get_esr_spectrum(mode="DMRG")` on a fermion chain whose kept states lie in
  two sectors of the electron number, or of its parity when H has a pairing
  term: v3 could return a curve up to 0.51 of the peak off, since rounding
  joined the two sectors in the relaxation. It agrees with ED now. The
  `"python"` calls that raised "the relaxation does not connect" answer
  (`tests/test_audit_2026_12_25_esr.py`).
- `get_esr_spectrum(mode="DMRG")` answers when `nstates` covers the whole
  space, at any temperature and window. It raised.
- `get_esr_spectrum(mode="DMRG", submode="KRYLOV")` with the field and the tip
  moment along an axis other than z can raise and name `submode=None`. It could
  return a curve 5.3 times its peak off with no message.
- `get_esr_spectrum(submode="KRYLOV")` on ED up to 2000 states keeps the states
  that a second photon populates: the peak moves by 4.3e-2 on a spin 1 at the
  default drive and by up to 0.79 on a saturated spin 5/2. `mode="DMRG"` uses
  the solved states that the drive needs. Where the band is still too short the
  call warns.
- `Lindblad_Chain.get_spectrum(start=(psi, phi))` and `steady_state_vev` with
  it: decay rates that were 1 to 4 percent off on some chains of 4 fermions are
  at 6e-4 or better, and calls that raised "still unstable with 64 TDVP
  sub-steps" return. Runs from random starts change only where they take more
  than one sub-step (`tests/test_audit_2026_12_25_nh.py`).
- `Lindblad_Chain.get_spectrum(mode="ED")` returns the `nk` slowest levels, and
  not all of them, when the density matrix has more than 2000 entries (from 6
  spins 1/2 on). The values agree with the dense ones.
- `evolve_imaginary_time` and `evolve_imaginary_time_and_measure` with
  `shift="ground"` from a start with no weight on the ground state: the long
  times take 8 steps per panel whatever `nsteps` is. From `nsteps=12` on they
  ended in the ground state of another sector (1.5 off in energy at tau = 100
  on 8 spins), and end now in the lowest level of the sector of the start.
- `get_excited` and `get_excited_states` on `itensor_version=3` in a conserved
  sector, when H conserves one more charge that the sector does not fix (the
  electron number of a mixed chain with only Sz fixed): a level could be
  missing with the next one in its place, silently, in 55 of 450 solves of hard
  chains of three and four sites. They agree with ED now, in 340 of 340. The
  call costs one more excited solve (`tests/test_audit_2026_12_25_v3.py`).
- Real-time evolution on v3 with `"TDVP"` or `"TDVP_GSE"` of a state A|GS> of
  small norm: C(t) was off by 3e-6 to 3e-5 of its size for A scaled by 1e-5 and
  below, and is at 1e-10 now, as for A of order one. With `"TDVP_CBE"` a norm
  below 1e-20 ended the process.
- An error inside ITensor raises `RuntimeError` on v3. It ended the Python
  process.
- `submode="KPM"` on v3 with a large constant in H does not depend on it. On
  random chains of 6 sites the curve was 5e-3 of its peak off at a constant of
  1e3 and 9e-2 at 1e5 (couplings of order one), and 5e-2 and 0.16 with
  `kpm_energy_truncate=True`. The eigenvalue of `gs_energy_generalized()` was
  up to 8e-6 off at 1e5 (`tests/test_audit_2026_12_25_cppdelta.py`).
- `get_dynamical_correlator(mode="ED", submode="ED")` at T = 0 in a conserved
  sector with a degenerate ground level, for a pair that changes the charge (C
  and Cdag at fixed Nf, S- and S+ at fixed Sz): the average over the level,
  where it was the curve of one arbitrary state. The change is up to 0.98 of
  the peak on a Hubbard trimer at Nf = 3. A `Spinon_Chain` with an odd number
  of spins had the same error. A level that is not degenerate gives the same
  curve. A state of the sector given as `wf0=` for such a pair works, where it
  was refused (`tests/test_audit_2026_12_25_ed.py`).
- The same submode at T = 0, `get_gr(mode="ED")` and
  `get_distribution(mode="ED", T=)` work above 2000 states when each symmetry
  block has at most 2000, where they raised.
- `submode="TD"` and `"TDZ"` at the default `dt` and `alpha0`, for a state set
  with `set_gs()` (or `wf0=` on ED) that is not an eigenstate of H, when B
  multiplies it by a number (Sz_i on a Neel state, N_i on a density wave): the
  step and the angle follow the energy of the lines. In units of the peak TDZ
  was 0.4 to 527 off at delta = 0.05, TEBD 0.15 at J = 5 and TDVP 0.17 at J =
  30. A solved ground state gives the same curve.
- `submode="KPM"` on ED in a sector takes sums of Sx and Sy with any
  coefficients. It raised for some of them.
- `gap.sector_gap` and `get_charge_gap` on v3 for bosons with many levels: the
  gap was up to 3.5e-4 off (1.18444 for 1.18479 on 3 sites of 5 levels), nearly
  always with a warning, or the call raised. It agrees with ED to 1e-6 now
  (`tests/test_audit_2026_12_25_review_core.py`).
- After a `gs_energy()` that stopped with an error or with Ctrl-C, a correlator
  is that of the state the chain held before the call. It was that of a half
  swept state. `gs_energy(maxde=)` puts `maxm`, `nsweeps`, `noise` and
  `bond_ramp` back also when it fails.
- A ground state solve on v3 or `"python"` whose H has diagonal terms more than
  ten times larger than the rest (a charge penalty, a very large U) can warn
  that it did not converge, where it was silent. On v3, 33 of 162 such solves
  of 8 spins were wrong in silence, the worst by a full gap. No energy changes.
- `submode="SECTOR"`, `get_spectral_function()` and
  `get_spin_spectral_function()` on a chain that was promoted out of a sector
  and then solved again (another `maxm`, `reconverge=True`, a switch of
  backend): the reference sector is that of the state the chain holds. It was
  the sector of the global ground state: 0.62 off a peak of 0.698 for 6
  fermions at Nf = 2, where the ground state has Nf = 3. On an ED chain with a
  set state that is not the ground state of its sector they raise
  `NotImplementedError`; they returned the spectrum of the ground state
  (`tests/test_audit_2026_12_25_state.py`).
- A correlator after `set_gs(w)`, an evolution at another `maxm`, and `maxm`
  put back is that of w, and `gs_energy()` stays `<w|H|w>`. It was that of the
  ground state, 0.092 off a peak of 0.188 on 5 sites, on v3 and `"python"`.
- `gs_energy()` outside a sector, started from a state kept from before
  (`set_hamiltonian(H, restart=False)` on v3, a state promoted out of a sector
  and then solved again, a set state after a switch of backend): it is the
  ground state energy, with a RuntimeWarning when the block changes. It could
  be the lowest energy of the old block: 0.63 too high in a field sweep of 6
  spins on v3, and 0.4 to 1.0 on promoted chains on `"python"`.
- `submode="KPM"` after `gs_energy(wf0=w)` or `set_initial_wf_guess(w)`, when
  the solve stays in the block of w: the lower band edge is that of H. It was
  the energy of the solve, and KPM raised that its moments diverge, or gave a
  wrong curve.
- Default `submode="TASK"` where only one round of the tangent space fitted in
  the limit of work: two rounds run now. Hubbard chain, U = 4, maxm 64, delta =
  0.1, against ED: 1.8e-2 to 3.3e-3 of the peak on 10 sites, 7.2e-2 to 3.1e-2
  on 12 sites. The Lanczos work goes from 2.7 to 4.6 and from 3.0 to 5.2 times
  that of the plain space. Calls with `nkry` or `expand_rounds` given do not
  change (`tests/test_task_two_rounds.py`).
- `td_dynamical_correlator` of an infinite chain warns when `nt*dt` is too
  short for `delta`. No number changes. At the default `nt` and delta = 0.05 a
  line has 0.63 of its height.
- `get_distribution(scale="auto")` on `mode="DMRG"`, and `scale=None` and
  `"auto"` of `method="INV"` on ED, give the automatic window. They ended in a
  `TypeError`.
- `get_distribution(mode="ED")` works in a space of one or two states, for
  example the sector of the largest total Sz, where it raised a `TypeError`.
- `timedependent.evolution_ABA` takes `T`, and in a conserved sector A and B
  may change the charge. `evolve_and_measure` and `evolution_ABA` take a list
  of operators. `get_dynamical_correlator(T=)` on DMRG takes `submode="TASK"`
  and `"ROOTN"`. All of these raised before
  (`tests/test_holes_2026_12_25_dyn.py`).
- `get_dynamical_correlator` takes `manifold=True`, the average over a
  degenerate ground level. `get_full_SS_correlator` runs on DMRG too and takes
  `T`; its numbers on ED stay. With a non-Hermitian H whose ground level is
  degenerate it raises `NotImplementedError`, where it averaged over states
  that are not orthogonal.
- `evolve_imaginary_time` warns when the final state has more than 1e-6 of its
  weight in charge sectors where the start has less than the cutoff. No number
  changes. A start that mixes two sectors can end in the ground state of a
  third one (6 fermions, N = 4 plus 1e-3 of N = 3, tau = 100: E = -2.836 for
  -2.587).
- dI/dV of the NRG at T > 0 (`nrgspectral.thermal_didv`, so `impurity_didv`,
  `stm_spectrum`, `nrgmps.get_stm_spectrum` and
  `ysr.get_stm_spectrum(submode="NRG")`) is convolved with the Fermi function
  of the tip for |V| < max(60, 36/b) T, where it was |V| < 60 T for every width
  b. A curve moves only between 60 T and the new cut, and only for b below 0.6:
  up to 4.8e-3 of the peak with the fixed kernel at b = 0.15, and up to 4e-4
  with adaptive broadening. On a sharp free level at 60 T the fixed kernel had
  a step of 3.6% at b = 0.15 and 21.7% at b = 0.05. The continuum of a gapped
  bath had the same cut (5.5e-3 for one pole at b = 0.4)
  (`tests/test_audit_2026_12_25_nrgdelta.py`).
- `get_excited()` and `get_excited_states()` on `"python"` in a sector, when H
  conserves one more charge than the sector fixes (Sz in a sector of Nf): no
  level is missing. The fourth level of three moments with empty orbitals
  between them was +0.375 for -0.375 in up to 7 of 8 solves, with no warning,
  and the third level of an interacting chain F,1/2,1,F was -1.36029 for
  -1.50378. When the solves for further states do not end, the call warns that
  a level may be missing, as on v3. In a small sector the call raised for a
  state that is solved only for the purification, and does not any more
  (`tests/test_audit_2026_12_25_excited.py`).
- `get_charge_gap()` when the ground level holds N and N+2 particles, as with
  an attraction: it is E0(N+d) - E0(N) from the N farthest from N+d, on every
  backend, without a sector and in a sector that fixes Sz alone. For the
  attractive Hubbard chain of 3 sites (U = 3) it was 0.868 or 1.571, or a
  ValueError, by the random start, and in the Sz sector with no warning. It is
  0.868 now, with the warning that N is ambiguous. Unless the sector fixes N,
  the call takes at least one more solve.
- `local_excitation_gap()` of an infinite chain with a Hamiltonian in small
  units: the gap scales with it. At couplings of 1e-7 it was up to 31% off with
  `window=0` on `"python"`, and about a factor of two off with `window=2` on v3
  and `"python"`. From couplings of 1e-5 on nothing changes
  (`tests/test_audit_2026_12_25_infinite.py`).
- `summps` of two normalized infinite chains raises `NotImplementedError` for
  every pair. On v3 with VUMPS it returned an arbitrary mixture of the two
  states for 7 of 30 pairs of Ising chains.
- `get_kondo_spectrum(mode="DMRG", order=3)` with the default TASK, on a ground
  state of small bond dimension: dI/dV at a bias depended on the largest bias
  of the call. With `eV=[0]` alone it was 6 to 9 percent too low on a polarized
  4-site Hubbard chain and 0.7 percent on a spin 1/2 with two orbitals. It
  agrees with ED now (`tests/test_audit_2026_12_25_kondo.py`).
- `get_kondo_spectrum(mode="DMRG")` with the default TASK, on a ground state of
  small bond dimension: one far bias in the grid moved the steps at low bias.
  With a point at 100 or 200 meV, dI/dV below 1 meV was 22 to 28 percent of the
  peak off for a spin 1/2 with an exchange of 0.2 or 0.4 meV to a Hubbard
  dimer. The limit for a state cut at `maxm` is stricter too: 10 spins at
  `maxm` 4 to 6 go from 11 to 14 percent of the peak off to 0.3 percent or
  less, at a higher cost. The call also warns when the space stops growing at
  its work limit.
- New calls, which raised before: `ysr.get_stm_spectrum(submode="NRG",
  head="exact")` for a spin larger than 1/2 with `Dz`, for an Anderson level in
  a chain of spins, for a Wilson chain given by hand, and for two spins or
  levels on two metals or on one (there it is the default, with `keep=2000`).
  `Infinite_Many_Body_Chain.evolve_and_measure`, and `T=` in `vev`,
  `correlator`, `get_magnetization` and `get_density` of an infinite chain.
  `Lindblad_Chain.evolve_and_measure`. No older number changes.
- v3 ground states and levels with a wide local spectrum: `gs_energy`,
  `get_excited`, `get_excited_states` and `dmrg_method="CBE"` on
  `itensor_version=3` precondition the local solves with the diagonal of H. The
  energies go down where that spectrum is wide: bosons with 8 levels by up to
  0.1, random spins under a penalty of 1e2 to 1e3 by up to a full gap, a
  12-site Hubbard chain at U=100 by 0.15 without a sector and by 6e-3 to 3e-2
  in one. The upper levels of ordinary Hubbard chains of 4 sites go down by up
  to 5e-3. Most of the wrong ground states came with a convergence warning.
  Ground states of ordinary chains move by 2e-7 at most. Excited states of long
  chains cost up to twice as much (`tests/test_audit_2026_12_25_v3solver.py`).
- `get_spinflip` and `get_orbital_cotunneling` with `manifold=True` and a
  submode other than "ED": the elastic line taken out is that of the ground
  level. On a doublet the curves were up to 33% (spin flip) and 11%
  (cotunneling) of the peak off. Without `manifold=True` nothing changes.
- `get_dynamical_correlator(manifold=True)` on a `Spinon_Chain` whose H has a
  hopping averages over the ground level of the projected H, as `submode="ED"`
  does. The curve was 90 to 120% of the peak off.
- `mode="ED"` after `set_gs()`: `sector_gap` and `charge_gap` start from the
  ground state and not from the charge of the set state (a RuntimeError in the
  case found), and `get_dynamical_correlator(manifold=True)` of a non-Hermitian
  H is that of the ground state. `manifold=True` with `wf0=` raises
  `ValueError`.
- `evolution_ABA(wf=)` in a conserved sector with A or B that changes the
  charge: the values have the factor <wf|wf>, as for a pair that keeps the
  charge. Nothing changes for a normalized `wf`.
- `get_rdm(i)` at T=0 of a fermionic state that mixes the parity (a term linear
  in C, or two degenerate parities as in a Kitaev chain), on ED, v3, `"python"`
  and `julia_live`: the elements between local states of different parity carry
  the string of the sites left of i. `rho[1,0]` is <C_i> (site 2 of a 4-site
  chain: 0.14439, it was -0.29848), and the eigenvalues give `get_site_entropy`
  (0.65021, it was 0.50178). On an 8-site Kitaev chain the entropy of site 3
  was 0.0006 for 0.6931. A state of definite parity, spins and site 0 do not
  change (`tests/test_audit_2026_12_25_nstatic.py`).
- `get_onsite_pairing`, `get_pairing` and every profile whose operators all
  change a charge of the sector: a state `wf=` with weight outside the sector
  raises ValueError, as in `vev`; it returned exact zeros. With `npow=` other
  than 1 an operator that leaves the sector (Sx at fixed Sz) raises too; it
  counted as zero.
- `get_correlation_matrix()` answers without `operators=` on `Majorana_Chain`,
  on `Spinon_Chain` at T=0 and on subclasses of `Fermionic_Chain`; it raised
  ValueError.
- The spectral functions of TD, TDZ, CVM, `CVM_explicit`, `CVMimag` and
  `get_gr`, when every hopping skips a site and A|GS> is close to a product
  state, such as an electron added to an empty `Spinful_Fermionic_Chain` or a
  magnon of a polarized ladder. The electron stopped after about four hoppings,
  without a warning: on 7 orbitals the end orbital was 0.5 (TD, TDZ) to 0.8
  (CVM) of its peak off, on 8 orbitals up to 2. Now 1e-12 (`CVM_explicit`,
  `get_gr`) and 1e-3 to 1.5e-2 (TD, TDZ on v3; up to 6 percent with
  `split=False` and TDZ in the small test). `CVMimag` stays 0.3 to 1.0 off
  there, with its warning (`tests/test_audit_2026_12_25_nreaders.py`).
- `metts_vev` and `metts_dynamical_correlator` at the default step, when the
  largest coefficient of H is not 1. The step was 0.05 in absolute units, so at
  J = 100 and T = 10 (6 spins) <H>/J was 1.7 (`"python"`) to 3.5 (v3) percent
  high. `dbeta_half_step=` by hand is used as given.
- A `Bosonic_Chain` on v3 with a site of one level (`maxnb=1`) stopped the
  whole Python process at the first hopping onto it. It gives the energy of ED
  now (`tests/test_audit_2026_12_25_burst.py`).
- `get_distribution(mode="ED", method="INV")` when max|X| is above 9 or `delta`
  above 2. The window was |x| < 10 whatever X was, so an X of 15 gave an
  integral of 0.010 for 1, without a warning. It follows X now, as
  `method="KPM"` does, and a `scale=` below the values of X raises ValueError
  (`tests/test_audit_2026_12_25_burst.py`).
- The non-Hermitian KPM (`submode="KPM"`, `E_max=`) raises ValueError when its
  moments diverge, since `E_max` is below the norm of z-H. It returned numbers
  up to 1e121.
- `Lindblad_Chain.evolve_and_measure` on DMRG warns, and `info["converged"]` is
  False, when `maxm` cuts the initial state |wf><wf|. The values were wrong
  from t = 0 on with no warning (10 Heisenberg spins at `maxm=20`: <Sz3 Sz6> =
  -0.0230 for -0.0320). `info` has the new key `start_error`. The numbers do
  not change.
- `local_excitation_gap` of a chain with couplings below about 1e-6 next to a
  constant of order one was 6 to 9 times too large; the constant is taken out
  before the solve (iDMRG of `"python"`, and `window>0` on v3).

## The energy-filtered KPM is faster, 2026-12-25

- `submode="KPM"` with `kpm_energy_truncate=True`, on v3 and `"python"`. The
  filter makes one sweep by default (`kpm_truncate_nsweeps=1`, it was 3), and
  the recursion takes the random sketch, as plain KPM does. A call is 2 to 2.5
  times faster (v3, 14 to 40 sites; 40 sites at `maxm=24`: 8.5 s to 3.3 s).
  The curves move by the error of the route. On 6 to 14 sites the error against
  ED on the window is about the same. On 20 sites at `maxm=32` it goes
  from 4.6e-3 to 1.1e-2 of the peak (J2=0.3) and from 7e-3 to 1.9e-2 (J2=0),
  which is that of plain KPM at the same `maxm`, and these calls warn now. This
  part comes from the sketch: `compress_method="deterministic"` gives the old
  error (4.8e-3) in 2.3 to 3.8 s, where the old code took 5.4 to 7 s and the
  default takes 2.0 to 3.4 s. Plain KPM does not change
  (`tests/test_kpm_energy_window_check.py`).
- `kpm_energy_truncate=True` in a conserved sector takes a pair that changes
  the charge, (C, Cdag) at fixed Nf or (Sx, Sx) at fixed Sz, on v3 and
  `"python"`. It raised NotImplementedError. The curve is within 4e-3 of the
  peak of the exact one on its windows at `kpm_scale` 0.7 and 0.8 on 8 sites
  (`tests/test_kpm_sector_charged.py`). ED still raises.

## Compatibility holes, the night of 2026-12-26

Calls that one solver refused and another one answered.

- `correlator.get_correlator(name="SS")` takes a negative site on v3 and
  `"python"`, as the other names and ED do. It raised IndexError.
- `get_kondo_screening(imp=-1)` and `get_kondo_cloud(imp=-1)` leave the last
  orbital out of the default bath and lead. It was counted in both, so `M_env`
  and `Sigma(x)` held the impurity itself (`M_env` 0.548 for -0.290 on three
  Hubbard sites).
- The correlator names `"cdcup"`, `"cdcdn"`, `"delta"`, `"deltadelta"` and
  `"deltadeltad"` work on a chain of electrons with a spin; they raised
  ValueError. `delta` is the operator `Delta` of the chain.
- `vev_MB` follows a chain pinned to `mode="ED"`, as `vev` does; it raised
  AttributeError.
- `get_dynamical_correlator(submode="EX")` in a conserved sector, on DMRG. The
  default `nex` is cut to the number of states of the sector, as ED does; it
  raised ValueError. A pair that changes the charge gives the sum over the
  states of the sector it goes to, that of `submode="SECTOR"`; it raised
  NotImplementedError. An `nex` above the size of the whole space is cut too.
- `Bosonic_Chain(n, maxnb=6)` and `SpinBoson_Chain(sites, maxnb=6)` take one
  number for every boson site. They raised TypeError.

### ED and finite temperature

Pinned by `tests/test_holes_2026_12_26_ed.py`.

- `get_dynamical_correlator(mode="ED", T=T)` takes the submodes KPM, TD, ROOTN,
  INV and EX, also in a conserved sector and for a pair that changes the charge.
  They raised NotImplementedError. INV, CVM and ROOTN are the exact sum of
  `submode="ED"`. EX, on DMRG too, takes the `nex` lowest states and at T>0 refuses a
  pair that changes the charge in a sector.
- `submode="CVM_explicit"` runs on ED at T=0, as the resolvent of `"CVM"`, and
  `submode="maxent"` on the moments of the ED state. They raised, also on a 2-site v3 chain, which goes to ED by itself.
- `get_dynamical_correlator_moments` takes `mode="ED"` and `T=`, and a pair that
  changes the charge in a sector by one amount. The returned `emin` carries the
  origin of the frequencies, so `dynamical_correlator_from_moments` without
  `origin=` measures a state given with `set_gs()` from its own energy. It
  measured from the lower band edge before, and that curve moves.
- `get_dynamical_correlator_moments` of a non-Hermitian H raises
  NotImplementedError on DMRG, as on ED. It returned moments of an expansion
  that assumes real levels, or RuntimeError when they diverged.
- `get_distribution_moments` takes `mode="ED"` and `T=`.
- `get_dynamical_correlator(dex=)` averages over the levels below `dex` on every
  submode but SECTOR, on DMRG and ED. It raised TypeError but on
  `mode="ED", submode="ED"`.
- `get_distribution(mode="ED")` takes `kernel=`, `hodc_order=`, `hodc_eta=`, `A=`
  and `B=`, as DMRG does, and it follows `kpm_extrapolate`, which it ignored. A
  missing `X=` raises TypeError on both.
- `get_distribution(mode="ED")` uses 3 `scale`/`delta` moments, as DMRG does. It
  used 4, so at the same `delta` and `scale` its peaks were 4/3 higher and
  narrower than those of DMRG.
- `get_distribution` on DMRG reads the moments that `delta` asks for. The
  recursion returns up to two more, which made the curve narrower by 2/n for n
  moments (3 percent at `scale=4`, `delta=0.2`).
- `get_distribution(A=, B=, T=T)` on DMRG measured A and B on wrong sites of the
  doubled chain. With A = B = Sz of one spin the integral at T=0.6 was 0.604 for
  an exact 0.25.
- `get_dynamical_correlator(mode="ED", wf0=, T=T)` raises ValueError. The state
  was ignored.
- A pair split into channels in a sector takes every `kernel=` on ED.
- An MPO of `toMPO()` is taken on ED by the correlators, `get_distribution`,
  `applyinverse` and `inverse_trace`. On v3 and `"python"` the submodes that
  build the operators from their terms (KPM, TD, TDZ, TASK, SECTOR) take one
  too. Both raised TypeError.
- `inverse_trace` raises for an unknown `mode=`, where it returned None, and for
  an unknown keyword, which it ignored on ED.
- `toMPO(A, mode="ED")` on a fermion chain with no Hamiltonian gives the
  operator. It raised AttributeError.
- `submode="maxent"` on ED counts the energies from the state it measures, also
  one given with `set_gs()` and the one of a sector above the lowest level, and
  its default interval then goes below zero.
- `get_dynamical_correlator(dex=)` of a `Spinon_Chain` averages over its levels
  on every submode of ED.
- `submode="EX"` with `mode="ED"` takes a pair that changes the charge in a
  sector at T=0, as DMRG does. It raised ValueError.
- An unknown keyword raises TypeError for `submode="TD"` and `"INV"` of ED. It
  was ignored, as `dex=` was for `"TD"` at T>0.

### Real-time evolution by one-site steps

- `tevol_method="TDVP_GSE"` and `"TDVP_CBE"` go on expanding the state while a
  bond is closed, in `evolve_and_measure`, `evolution_ABA`, and for `TDVP_GSE`
  in `submode="TD"` and `"TDZ"` too, as the default method does. They stopped
  after the first steps, without a warning, so an electron on an empty chain of
  8 spinful orbitals never reached the other end: the density there was 0 where
  the exact one goes up to 0.85. It is 1e-4 (`TDVP_GSE`) and 2e-2 (`TDVP_CBE`) off
  now at `dt=0.1`. A `TDVP_GSE` run from a product start costs more
  (`tests/test_holes_2026_12_26_evol.py`).
- On `"python"` with `cutoff=0` the default method did not move such an
  electron at all, without a warning, since the bonds of the start were full of
  states with zero weight. Only states with weight are counted now.

### Products of operators in a sector

- In a conserved sector, `toMPO()` takes an operator that changes the charge,
  as a factor of one that does not:
  `toMPO(Sx)*toMPO(Sx) + toMPO(Sy)*toMPO(Sy) + toMPO(Sz)*toMPO(Sz)` for the
  square of the total spin. It raised ValueError. The MPO is then built from
  all the terms. The factor alone still raises ValueError, when it is applied
  to a state and not when it is built
  (`tests/test_holes_2026_12_26_mpo.py`).
- `vev()` at T=0 takes an operator of `toMPO()` on DMRG, as it does at T>0. On
  ED, `bandwidth`, `lowest_eigenvalue`, `is_hermitian`, `is_zero_operator`,
  `trace` and `gs_energy_generalized` take one of `toMPO(mode="ED")`. They
  raised TypeError or AttributeError.

### Sectors of the fermion parity and of the clock charge

- `set_conserved_sector(Pf=0)` or `(Pf=1)` fixes the fermion parity of a chain
  with pairing, alone or with `Sz`, and `set_conserved_sector(T=q)` the clock
  charge of a parafermion chain, on v3, `"python"` and ED. Both raised
  ValueError. v2 and `julia_live` raise NotImplementedError
  (`tests/test_holes_2026_12_26_sector.py`).
- `submode="SECTOR"` on a chain whose H conserves no other charge takes these
  sectors by itself. It raised ValueError.
- `submode="SECTOR"` with no `T` given, on a ground state that combines two
  clock charges, starts from the charge of largest weight. It rounded the mean
  of the charges. For a Z4 ground level with T=1 and T=3 the mean can round to
  T=2, whose lowest state was 1.24 above the ground state in one case.
- `get_spectral_function()` on a chain with no fixed particle number (a
  pairing term), or in a sector that fixes `Sz` and not `Nf`, has mu=0, the
  chemical potential in H. With `Sz` conserved mu was half the Zeeman splitting,
  with opposite signs for the two spins, so the curve of each spin was shifted
  (0.3 at a splitting of 0.6).
- `submode="SECTOR"` on a ground state that combines the two members of a
  doublet starts from the nearest sector that has states. <Sz> could round to 0
  for an odd number of spins 1/2, and about 3 in 8 calls on v3 raised
  `EmptyTargetSector` for three spins.
- A thermal average of a `Spinon_Chain` in the parity `Pf` that one particle
  per site does not have raises ValueError. It returned an average over states
  with empty and double sites (-0.350 for the energy of three spins at T=0.5).

### julia_live

Changed numbers on `itensor_version="julia_live"`:

- `gs_energy` of a Hermitian H and `get_excited_states`. The two-site solves
  take 5 and 12 Krylov vectors, where the default of ITensorMPS is 3. With 3
  the weight of the wrong charge sectors in the random start went away too
  slowly: on 3 native spinful sites, 5 solves of 12 sweeps ended up to 4.6e-3
  above the ground state, without a warning, and they agree to 1e-14 now. The
  residual of the lowest 5 states there goes from 8e-2 to 1e-11. A
  ground-state solve takes 1.2 to 1.4 times longer on 24 sites, and the
  excited states of small chains about twice. The solve also has the check
  of its sweeps that v3 and `"python"` have: it warns naming `nsweeps` or
  `maxm`, and `chain.gs_certificate` holds the record.
- `gs_energy` of a non-Hermitian H takes the route of v3 and `"python"`: the
  imaginary-time evolution of `get_nh_levels`, with a certificate, and NH-DMRG
  when it does not certify. It was one NH-DMRG solve, without a certificate.
  `nh_gs_method="nhdmrg"` asks for NH-DMRG.
- `CVM`, `CVM_explicit` and `CVMimag` solve the resolvent by two-site sweeps at
  `cvm_maxm`, with a certificate per frequency, as on v3 and `"python"`, and
  also in a conserved sector. They took the conjugate gradient and
  `applyinverse`.
- `exponential` takes the steps of order 8 of the other backends. It took
  steps of second order, 1000 per unit of bandwidth by default, and `nt0=` steps
  were off by their second-order error. `nt=` counts steps per unit of
  |dt| times the bandwidth, as on the other backends.
- The real-time evolution of a start with closed bonds, when a term of H skips
  a site, goes on expanding while a bond is closed, as on the other backends.
  An electron on an empty `Spinful_Fermionic_Chain` stopped after a few
  hoppings, without a warning.

These raised on `julia_live` and answer now: `vev(O, T=T)`,
`get_dynamical_correlator(T=T)`, `get_dos`, `get_nh_levels`, `get_gr`,
`get_excited_states(method="state_averaged")`, `get_krylov_spectrum` with
product starts or in a conserved sector, `evolve_imaginary_time` and the
Hadamard products in a conserved sector, `set_hamiltonian` with an MPO, and
`mps_sum(...).contract(method="exact")`. The complex conjugate of a state,
`applyinverse` and `tevol_method="TEBD"` in a conserved sector ended in an
error of Julia and answer too, and so does `get_kondo_spectrum` with `n_gs`
above 1. `tevol_method="TEBD"` with an H beyond first neighbors raises
NotImplementedError, as on `"python"`, and no longer an error of Julia
(`tests/test_holes_2026_12_26_julia.py`).

### Infinite chains

- `set_hamiltonian` of an infinite chain takes terms on any number of sites, on
  v3 and `"python"` and with both solvers. A term on three or more sites raised
  ValueError.
- `gs_method = "idmrg"` on a cell of more than two sites keeps `"vumps"` and
  warns. `gs_energy()` raised NotImplementedError.
- `excitation_energies`, `excitation_gap`, `spectral_weights` and
  `dynamical_structure_factor` under `gs_method="idmrg"` solve the chain with
  VUMPS on an internal copy and warn. They raised NotImplementedError.
- `td_dynamical_correlator` and `local_excitation_gap` run on a VUMPS state,
  the default, for any cell. They raised NotImplementedError.
- `td_dynamical_correlator(..., T=)` gives the correlator of the thermal state.
- `td_dynamical_correlator` on v3 with `gs_method="idmrg"` raises `n_window`,
  with a warning, when `x_values` reach outside the window. It raised
  RuntimeError.

- `get_correlation_length` of an infinite chain takes `T`.
- On `"python"`, VUMPS with `vumps_nrestarts=1` and a `maxm` above the bond
  dimension that the state needs goes on with random starts. It could
  raise RuntimeError in every run, where v3 gave the energy.
- `overlap` of two infinite chains takes chains of different backends and of
  different `gs_method`, which raised ValueError.
- The thermal averages and the quench of an infinite chain work on the smallest
  blocks that hold every coupling on two neighbours, and not on whole cells. A cell of more than 64 states
  raised NotImplementedError. The value of an operator is the mean over all the
  cells of the period, and `info["entropy"]` is that of the cut between two
  cells, as before. Numbers move by about the dropped weight.
- The thermal state and the quench of a coupling longer than one site take
  only the leading singular values of their large blocks, from a sampled range.
  Numbers move below the truncation: 4e-10 at a discarded weight of 1e-5, 1e-6
  at 1e-4.
- `get_correlation_length(T=)` at high T: it returned 0 for an Ising chain with a
  cell of three sites or more at T = 20 (exact 0.228), and free fermions were
  up to 0.3 per cent off at T = 3 and 3 per cent at T = 30, now 0.03 and 0.5.
- A thermal state whose correlation length is beyond rounding (about 1e7 sites
  and more, an Ising chain far below its gap) warns. The average of the order
  parameter without a field, which is zero, can come out there as that of the
  ordered state. Its value does not change.

Nothing else that was returned before changes
(`tests/test_holes_2026_12_26_infinite.py`).

### Open systems and non-Hermitian chains

These calls raised an error, or did not exist, and give a result now. The
checks are in `tests/test_holes_2026_12_26_open.py`.

- `Lindblad_Chain.two_time_correlator` and
  `Lindblad_Chain.get_dynamical_correlator` are new, and
  `Lindblad_Chain.evolve_and_measure` takes `T=`.
- `timedependent.evolution_DC` on DMRG takes a non-Hermitian H, on v3 and
  `"python"`. It gives the series of `mode="ED"`, with the conjugate of the
  right ground state as the bra and the complex E0. In a conserved sector the
  pair may change the charge, as (C, Cdag) does, on ED and on DMRG. After
  `set_gs()` the energy E0 of `mode="ED"` is that of the state, as on DMRG; it
  was the one of the ground state, a phase of the whole series.
- `evolve_and_measure`, `evolution_ABA` and `evolution_DC` of `timedependent`
  raise ValueError for a complex `dt`. ED gave the state without a
  normalization, `"python"` another number, and v3 raised TypeError.
- `submode="KPM"`, `"TD"`, `"TDZ"`, `"SECTOR"` and `"TASK"`,
  `metts_dynamical_correlator` and `evolution_DC` take the operators of
  `toMPO()` on v3 and `"python"`, through the terms that they keep
  (`tests/test_tompo_correlator_operators.py`). They raised TypeError.
  `submode="CVM"` takes its default solver for them, or
  `cvm_solver="variational"`; it went to the conjugate gradient with a warning,
  or raised.
- `metts_vev(T=np.inf)` answers on `"python"`. It raised.
- A `Lindblad_Chain` of fermions with `H=` runs on ED also when the chain has no
  Hamiltonian. It raised AttributeError.
- `evolve_imaginary_time` and `evolve_imaginary_time_and_measure` take a
  non-Hermitian H on v3 and `"python"`, by the steps of `exponential()`. They
  raised ValueError. With `mode="ED"` a start without weight on the lowest
  level was continued with the eigenvectors of a Hermitian matrix, also for a
  non-Hermitian H, so its values at long times were wrong (by 0.08 in <Sz> at
  tau=40 on 5 spins).
- `metts_vev` and `metts_dynamical_correlator` of a chain of 2 sites on v3 run
  on `"python"`, with a warning. They raised NotImplementedError.
- `Lindblad_Chain.get_spectrum` and `steady_state_vev` on DMRG follow the
  conserved sector of the chain, as `mode="ED"` does, when H and every jump
  keep it. They ignored it, and returned one combination of the steady states
  of all the sectors, with a warning. When a jump leaves the sector, ED takes
  the full space too; it raised. `start=` works for electrons, and keeps every
  conserved charge that its two states share, not the sum of the state indices.
  On ED the averages of `get_spectrum` in a sector take an operator that leaves
  it, as on DMRG.
- `evolve_and_measure` and `evolution_ABA` with `T>0` take a non-Hermitian
  `h=`, with the trace of the density matrix kept at its first value, as the
  norm of the state at T=0. They raised.
- `timedependent.evolution_DC` takes `T=`, on ED, v3 and `"python"`. It raised
  TypeError.
- `vev`, `get_density`, `get_magnetization` and `get_correlation_matrix` with
  `T>0` take a non-Hermitian H on v3 and `"python"`, as on ED. They raised
  NotImplementedError. `get_two_particle_density_matrix(T=T)` takes one on ED
  too.
  At a small overlap of the left and the right state the pair is evolved again
  with a lower cutoff. The first version did not, and gave 7.45 for 7.58 without
  a warning on 5 fermions with a hopping 20 times larger to one side.
- `Lindblad_Chain.get_spectrum` on DMRG warns when the conserved sector leaves
  another conserved charge free, as Sz in a sector of Nf. The steady state is
  the one of the start there. ED warned already.
- `T=` of a `Lindblad_Chain` whose chain has a non-Hermitian Hamiltonian raises
  NotImplementedError on ED too. It took the Hermitian part.
- A correlator from a steady state that get_spectrum did not reach warns on every
  call, and its `info` has converged=False. It had converged=True.
- The thermal averages on DMRG in a conserved sector warn when `maxm` is too
  small, as they do without a sector. The estimate read the empty states that
  the projection on the sector leaves, so it never warned: on 10 fermions at
  half filling with T=0.5 t and `maxm=20` the averages are off by 3e-3.
- After `gs_energy_generalized(A)` of a non-Hermitian H on 2 sites of v3, the
  averages are those of the generalized state, as on the other backends. They
  were those of the ground state. The solve goes to ED there.
- `vev(O, T=T)` on DMRG raises ValueError in a conserved sector for an O that
  leaves it, as on ED and at T=0. It gave the average of the part that stays.
- `vev(O, T=T)`, `gs_energy_generalized(A)` and `Lindblad_Chain` take operators
  of `toMPO()` on DMRG. They raised TypeError or AttributeError.
- `timedependent.evolution_DC` without `nt=` and `dt=` takes the grid of
  `evolve_and_measure`, 1000 steps of 0.01, on ED and DMRG. It took 100 of 0.01
  on ED and 10000 of 0.1 on DMRG. An unknown keyword raises TypeError on ED too.
- `metts_vev` and `metts_dynamical_correlator` raise ValueError on v3 too when
  the sites have no operator of `basis_ops`, as the default ones on a fermion
  chain. It was RuntimeError.
- `gs_energy_generalized` of a non-Hermitian H takes `mode="ED"`, and goes to
  ED by itself on one site or without a compiled extension.
- `get_nh_levels(mode="ED")` gives every level of a small chain. A chain that
  is too short for the sweeps goes to ED by itself.
- `metts_vev` and `metts_dynamical_correlator` take `njobs>1` on v3, and
  `metts_dynamical_correlator` takes `tdvp_cutoff=` and `tdvp_maxdim=` there.

### Kondo, impurities and STM

These calls raised, or did not exist, and now run. One entry changes a
number of a call that ran before, that of `get_kondo_spectrum` on states that
the spin does not reach.

- `ysr.get_stm_spectrum(submode="NRG")` with a gap takes a spin
  $S > 1/2$ with its anisotropy, an Anderson level, two superconducting
  leads, one superconducting and one normal lead, and two spins on one
  superconductor. It raised for all of them.
- `ysr.anderson_spin_chain` takes `Delta`, and
  `ysr.spin_chain_on_metal(shared=)` a nonzero `Delta`. With one level on
  one superconductor `ysr.subgap_energies`, `parity_ground_state` and the
  STM spectrum by TASK run as for a Kondo spin.
- `ysr.get_stm_spectrum` on DMRG with several spins on superconducting leads
  runs with `expand_bonds=8, expand_rounds="auto"` in the sides order. It
  raised, and still does for the other orders and submodes.
- `get_kondo_spectrum(mode="DMRG", submode="TASK")` at a temperature where
  excited states of the sample are occupied, or on a degenerate ground level
  without `n_gs` at $T>0$, raised a `ValueError`. On v3 and `"python"` it now
  sums over the occupied eigenstates, at second and third order, and warns.
  `julia_live` raises as before.
- `get_esr_spectrum(mode="DMRG", submode="KRYLOV")` takes a drive with terms
  on more than one MPS site, such as the spin of a
  `Spinful_Fermionic_Chain`. It raised `NotImplementedError`.
- `ysr.get_stm_spectrum(submode="NRG")` with the DMRG head, the default,
  takes a `kondo_chain` of spin $S > 1/2$. It raised and asked for
  `head="exact"`.
- `nrgspectral.stm_spectrum(Lambda=1)` raised `ZeroDivisionError`. It raises
  a `ValueError`, as `wilsonchain.star_levels` does.
- `get_kondo_screening` and `get_kondo_cloud` exist on a
  `Mixed_Spin_Fermion_Chain`, with a spin site of any $S$ as the impurity.
- `nrgspectral.chain_poles`, `stm_spectrum`, `spin_spectrum` and
  `spin_correlations` take `S` and `Dz`, one value or one per spin. They held
  spins 1/2 only.
- `nrgthermo.kondo_nrg` takes `S` and `Dz`, for the entropy and the moment of
  a larger spin. It held a spin 1/2 only.
- `nrgspectral.spin_spectrum` takes `Delta`, the gap of a superconductor, at
  $T=0$. It was offered on a normal metal only.
- `spin_spectrum` and `spin_correlations` with `Delta` and a field `B` give
  $S^z$, $S^+$ and $S^-$ a threshold each (`info["edges"]`), since the total
  $S^z$ is conserved. All of them began at $E_{\text{sub}}+\Delta$. For a
  doublet at $B=0.2\Delta$, $S^-$ begins at $2\Delta$ and not at $1.67\Delta$,
  where the curve held up to 3% of its peak. For a singlet at the same field,
  $S^+$ begins at $1.34\Delta$ and not at $1.22\Delta$, and the curve held up
  to 32% of its peak in between. Without a field no number changes. A
  chain that ends above $0.1\Delta$ now warns, and so do meshes with ground
  states of both parities.
- `ysrtk.surrogate.sector_energies(nstates=)` above 1 runs on
  `itensor_version="python"`. It raised `NotImplementedError`.
- `ysr.subgap_energies` and `paritystate.parity_ground_state` take several
  spins on one superconductor, `spin_chain_on_metal` with one spin on it.
  They raised a `ValueError`, and still do for `shared=`.
- `nrgpairing.pairing_spectrum`, `pairing_poles` and `routeb_poles` take `S`
  and `Dz`, one value or one per spin. They held spins 1/2 only.
- `ysr.get_stm_spectrum(submode="TASK")` takes a chain of spins with a single
  superconducting lead, in both orders, and the sector tools take one Anderson
  level in such a chain. Both raised a `ValueError`.
- `get_kondo_spectrum(mode="DMRG", submode="TASK")` at $T>0$ on a chain of
  spins checks also the excited states that the spin of the site does not
  reach. When one is occupied, the call sums over the occupied eigenstates
  and warns; `julia_live` raises. It kept the ground state alone, silently:
  5e-2 of the peak off ED for a spin with an Ising coupling to its neighbour.
- `atom.get_spinflip` and `atom.get_orbital_cotunneling` with `mode="DMRG"` and
  no `submode` run TASK averaged over the ground level, the quantity of the ED
  default. They raised a `ValueError`, and still do at `T>0`.
- `ysr.get_stm_spectrum(submode="TASK")` with its default keywords at $J=0$
  gives the ED spectrum (since 2026-12-25) and no longer warns that it is
  incomplete. The warning stays for one round of `expand_bonds` or an integer
  `pad_bonds`.

### States between backends

- `import_mps(wf, project=True)` of a dense ground state into a sector of v3 or
  `julia_live` raised a `RuntimeError` for about one state in 25 at `cutoff=0`
  (24 spins, `maxm=16`). The state has the same overlap as on `"python"` now.

### The lowest level of a non-Hermitian chain

- `gs_energy()` of a non-Hermitian $H$ gave a higher level in about one run in
  150, without a warning, on a chain of 7 sites whose lowest levels are 0.02
  apart in the real part (-0.608 or -0.370 for -0.628, v3). The older versions
  do it too. A lower level that shows up while another one is refined is
  followed now. A level of NH-DMRG that lies above the imaginary-time value is
  taken only after new starts, and then with a warning. In 677 runs none was
  wrong (`tests/test_implicit_evolver.py`).

### Defaults and one new charge

- `get_distribution(mode="ED")` and its moments expand on the band of $X$ when
  `scale=` is not given, as on DMRG. The window was 10, or wider for a larger
  $X$. The curves of the two solvers differed by up to 39 percent of the peak at
  the default, and agree now. `method="INV"` keeps its window.
- Real-time evolution with `"TDVP"`, `"AUTO"` or `"TDVP_CBE"` takes one-site
  steps with an expansion while the bonds of the state stay small and a term of
  $H$ skips a site. An electron on an empty chain of 8 spinful orbitals was 5e-3
  off at `dt=0.1` without a warning, and is 7e-5 off now.
- `"TDVP_GSE"` expands again when a bond has no state of small weight left. The
  bonds stopped growing after `tdvp_gse_sweeps` steps: 2e-3 off at $t=8$ on 16
  spins from a Neel state, without a warning, and 5e-5 now.
- `evolve_imaginary_time` and `evolve_imaginary_time_and_measure` have the
  default `order=8` and not 2, on the same time grid. The energy along the
  evolution was up to 2e-2 off on 10 spins, and is 8e-5 off now.
- `set_conserved_sector(Pb=0)` and `Pb=1` fix the parity of the number of
  excitations on `Bosonic_Chain` and `SpinBoson_Chain`, on v3, `"python"` and ED.
  It raised an error for an unknown charge.

## Ground states and levels with a large diagonal term, the night of 2026-12-27

- `get_excited` on `"python"` under a large penalty in $H$, $P(S^z-m)^2$ next to
  couplings of order 1. On six random spins the three lowest levels were up to
  2.8e-3 off at $P=10^6$ and up to 0.36 off at $P=10^7$, in every solve and with no
  warning. They are 3e-9 and 4e-8 off now. The local solves stopped relative to the
  penalty. v3 with `purify=False` has the same repair.
- `get_excited` on v3 and `"python"` weights the overlap with the states found before
  by the terms of $H$ that move something, not by the penalty. For five mixed spins at
  $P=4\times10^3$ a level was 3.5e-3 to 1.6e-2 off on `"python"`, and up to 2.6e-5 off
  on v3, where such a call takes a third of the time now. The check of the variance of
  the levels has the same scale on v3 and `"python"`, so more calls warn.
- `gs_energy` on `"python"` cut couplings of order 1 out of the operator next to a
  penalty of $10^4$: 3.4e-4 off for eight spins, with no warning, and below 1e-6 now.
  A transverse field of order 1 on sites that a penalty of $10^6$ leaves out was cut
  too, 0.58 off.
  A boson hopping of 2e-5 next to $N_i^2N_j^2$ (10 levels) was cut to zero, and the
  energy of one particle was 0 for $-\sqrt2$ times the hopping.
- `gs_energy` of very anharmonic bosons on `"python"`, two sites with $N^4-N^3$,
  30 levels and a hopping of 1e-3 to 0.3, gave 250 to 1000 for an exact energy of
  minus the hopping, with no warning. It is 1e-9 off now. When the diagonal terms
  of $H$ are far larger than the others, the solve is compared with the lowest
  product state and with a short solve from it, on v3 and `"python"`. A lower state
  is followed, with a warning. This adds to the time of such a solve only.
- `cvm_dynamical_correlator` of v3 (`cvm_solver="cg"`) next to a large constant $C$
  in $H$: the error grew to 0.14 at $C=10^7$, which is the peak of the curve. The
  curve does not depend on $C$ now, up to $10^8$.
- `get_excited(method="state_averaged")` on `"python"` in a sector looks for a
  level that the block of states missed, solves again and warns when it does not
  find a complete set. It missed the ground state in 1 of 121 random solves.
  With a free charge the call takes up to 80 percent longer.
- `gs_certificate` after a second solve that did not end lower is that of the
  state returned. It described the solve that was dropped, or was `None`.
- `get_excited` on `"python"` under a penalty that joins its low states only through
  states that pay it, such as two penalties that share a spin: a level was skipped with
  no warning in 3 of 44 random models of seven spins, up to 0.36 off, with all the
  states returned exact. Four of them, solved ten times each, had 6
  misses in 40 before and none after. When the diagonal
  terms of $H$ are more than ten times the others, every level is solved a second time
  from the product states of low energy and the lower solve is kept, so such a call
  takes up to twice the time.

## Impurity methods, the night of 2026-12-27

- `nrgspectral.spin_spectrum` and `spin_correlations` refuse a nonzero `U`, the
  potential scattering of the tip, which had no effect there.
- `get_kondo_spectrum(submode="KRYLOV", tol=...)` at `order=3` waits also until
  the Kondo logarithms of the intermediate states settle. It stopped on the
  states below the largest bias: up to 1.4e-5 of the curve off at `tol=1e-4` and
  1.7e-7 at `tol=1e-8`, without a warning. `order=2` and the calls without
  `tol=` are the same.
- `SpinBoson_Chain` has `get_kondo_spectrum` and `get_esr_spectrum`, on ED, v3
  and `"python"`. It had neither. The tip has to be on a spin: a boson site
  raises a `ValueError`.
- `get_esr_spectrum(nharm=)` other than 2 with `method="rates"` raises a
  `ValueError`. It was ignored there, since only the Floquet route reads it.
- `get_kondo_spectrum(order="LL", mode="DMRG")` runs on v3 and `"python"`. It
  raised `NotImplementedError`. The logarithms beyond third order come from the
  lowest `nstates` states (16), and the call warns when the others matter.
- `nrgspectral.stm_spectrum(Lambda=1)`, and every other call of the NRG with
  `Lambda <= 1`, raises a `ValueError`. It was a `ZeroDivisionError`.
- `fermion_impurity_shell` with a tip given by hand for one spin adds the tip
  of the other spin. The curve of such a tip had the spin up half only.
- `spin_chain_on_metal` and `anderson_spin_chain` take spins of any size (`S=`)
  and a single-ion anisotropy (`Dz=`), also on a superconductor.
- `get_stm_spectrum(submode="NRG")` of a chain with a normal and a
  superconducting lead uses the adaptive widths by default for `nz >= 2`, and
  `adaptive=True` runs there. A YSR line had the width of a line on a metal: a
  window of 15 percent around it held 0.45 of its weight at `nz=2`, `b=0.3`, and
  holds 0.78 now.
- `ysr.get_spin_spectrum`, `ysr.get_impurity_thermodynamics` (entropy and
  specific heat) and `ysr.get_anomalous_spectrum` are new, for the chains of
  `ysr` that had the dI/dV only. The spin spectrum needs leads with one size of the
  gap, and raises for two different ones.
- `nrgspectral.channel_thermo` warns when the states that `keep` cuts hold more
  than 0.05 of the specific heat of a shell (`cut_heat`), as it does for the entropy.
- `get_stm_spectrum(submode="NRG")` of two spins on one metal (`shared=F`) runs
  its even and odd channel on one mesh. The exchange that one mesh gives to the
  two spins moved with `z` by 0.66 of its size at F = 0.1, and moves by 0.10
  now. With `shared=0` the spins run as on two metals. At `JK=0.15` a false
  exchange took away the whole Kondo peak at every `keep`, and the curve is
  0.018 of its peak from that of one spin now, at the default `keep`.
- `get_stm_spectrum(submode="NRG")` with two Wilson chains raises a `ValueError`
  for `stop_tol=` and `stop_extra=`, and `get_kondo_spectrum(order=2)` a
  `TypeError` for `dt2=`, `n_t2_half=`, `dtau=` and `n_tau_half=`. They had no
  effect there.
- `nrgspectral.impurity_didv` and `sharedbath.shared_bath_didv` compute one mesh
  again at `keep/2` when there are several baths (`keep_check="auto"`), and warn
  when the curve moves by more than 0.05 of its peak. A free dimer on two metals
  was 0.33 of its peak off at `keep=1000` without a warning. The curves are the
  same.

## Compatibility holes, the night of 2026-12-27

### Infinite chains

- `get_correlation_length` of a superposition of ordered states, which iDMRG
  gives in an ordered phase, is the longest one of these states, with a warning.
  It was the distance of two degenerate eigenvalues, about 1e9 sites, or `inf`.
- `vev`, `correlator`, `get_correlation_length`, `get_bond_entropy` and
  `get_entanglement_spectrum` under `gs_method="idmrg"` in an ordered phase give
  the means over the ordered states and warn. They raised RuntimeError for a
  degenerate transfer matrix, on v3 and `"python"`.
- `summps` of two infinite chains gives the superposition of the two states,
  with `weights=`. It raised NotImplementedError.
- `evolve_and_measure`, and the readers with `T=`, take couplings that
  reach over any number of sites. A coupling over more than 64 states raised
  NotImplementedError. A coupling that needs blocks of more than 16 states takes
  another route, much faster and with a larger truncation at the same `maxm`: the
  density of free fermions with random hoppings to the fifth neighbor is 3e-4 off
  at `maxm=40` and T=2. It warns.
- `gs_energy` and the static readers of a non-Hermitian Hamiltonian give the right
  state of lowest real part of the energy per site, a complex number. VUMPS and
  iDMRG took the Hamiltonian as a Hermitian one: the Ising chain in the complex
  field 1.6+0.7i gave -1.630 (`"python"`) and -1.628 (v3) with a warning about the
  convergence, and the energy is -1.732-0.640i. A call takes about 4 s at `maxm=12`,
  since it compares 12 random starts. The excitations, the window
  correlators and the algebra of such a chain raise NotImplementedError.
- `td_dynamical_correlator` under `gs_method="idmrg"` runs in the topological phase of
  a superconductor. It raised RuntimeError.
- A thermal state whose two leading eigenvalues are equal to rounding keeps the
  symmetry of the Hamiltonian. The average of an order parameter without a field
  could come out as that of the ordered state (with a warning).

### Sectors

- `set_conserved_sector` takes any combination of charges in which every site has at
  least one of them, on v3, `"python"` and ED. `Pb` had to go alone, and `"python"` refused two charges
  modulo a number.
- Two charges are new. `Ps` is the parity of the steps of the spins and of the up
  electrons, on every chain with `Sz`. `Nexc` is the number of excitations of a
  chain of spins and bosons. A charge that the others fix is checked and left out
  of the sector, as `Pf` next to `Nf` already was. So `Pf` next to `Sz` is left
  out on a chain of electrons only.
- `submode="SECTOR"` takes `Ps` or `Nexc` as its sector when $H$ conserves no
  other charge. It raised an error for the XYZ chain and for a Jaynes-Cummings
  chain. The parity of the ground state is read by one contraction of the state,
  so the limit on the length of a spin-1 or boson chain is gone there.
- A Hamiltonian or an operator with more than four factors $S^x$ or $S^y$ in one
  term, such as $(S_i\cdot S_j)^3$, is taken in a sector on v3 and `"python"`. It
  raised an error.
- `get_dynamical_correlator_moments` in a sector takes a pair with parts of
  different charge, such as $S^x_i$ and $S^x_j$ at fixed `Sz`. The parts share one
  window, that of all the sectors they reach. It raised an error.
- `dmrg_method="CBE"` and `tevol_method="TDVP_CBE"` in a sector on v3 run the
  two-site method, with a warning. They raised an error.
- `submode="EX"` in a sector takes a pair that changes the charge from a state
  given with `wf0=` or `set_gs()`, and at T > 0. It sums over the `nex` lowest
  states of every sector that the pair reaches, and warns when they hold less than
  0.9 of the weight. It raised an error.
- `Mixed_Spin_Fermion_Chain` takes boson sites, `"B"` or `"B6"`, on v3, `"python"`
  and ED, for Holstein and similar models. It raised an error for the label.
- `submode="CVM"`, `"CVM_explicit"` and `"CVMimag"` in a sector on v3 and
  `"python"` take the direct sweeps for every pair of a Hermitian $H$, as they do
  outside a sector. A pair that keeps the charge took the conjugate gradient or
  BiCGSTAB, with a warning. A frequency costs about what it costs outside a
  sector: more than five times the old time on 20 spins, where the old solve did not
  converge.
- `inverse_solver="sweep"` works in a sector on v3 and `"python"`. It raised an
  error.
- `get_charge_gap` in a sector keeps every charge that an added electron does not
  change, as `Nb` on a chain of electrons and bosons.

### Finite temperature (night of 2026-12-27)

- The KPM of two different operators warns when `kpmmaxm` truncates it, at T=0
  and at T>0. It was up to a few percent of the peak off without a warning. The
  numbers do not change.
- `get_dynamical_correlator` with `T=` takes `submode="TDZ"` on DMRG, and
  `"TDZ"`, `"TASK"` and `"CVMimag"` on ED, at T=0 too. They raised
  `NotImplementedError`. `"CVMimag"` with `T=` on DMRG runs `"CVM_explicit"` and
  warns.
- `get_spectral_function` and `get_spin_spectral_function` with `T=` on DMRG give
  Lorentzian lines of width `delta`, as at T=0 and on ED. The default was the
  Jackson kernel of the KPM, 0.38 of the peak away on a chain of 5 sites.
  At $T=0$ the same holds for an $H$ that conserves no charge, and with `manifold=`:
  the peak of a paired chain of 5 sites was 0.42 and is 0.29, as on ED.
  `submode="KPM"` gives the old numbers. For a non-Hermitian $H$ it raises, since
  its two parts are densities at two points of the complex plane.
- `evolution_DC` and `evolve_and_measure` with `T=` of a `Spinon_Chain` average over
  the space with one spinon on each site, as `vev` does. They averaged over the whole
  space: -0.041 for -0.105 in $\langle S^z_0S^z_1\rangle$ of 3 sites at $T=0.5$.
- `metts_vev` and `metts_dynamical_correlator` work in a conserved sector on v3
  and `"python"`, also for fermion chains. They raised `ValueError`.
- `get_gr`, `get_spectral_function` and `get_dynamical_correlator` with `T=` on a
  `Spinon_Chain` take operators and a Hamiltonian that leave the space of one
  particle per site. They raised `NotImplementedError`.
- `entanglement.get_correlation_entropy_density(chain, T=T)`,
  `get_second_order_correlation_entropy(chain, T=T)` and the matrices behind
  them gave the average over the whole space on a `Spinon_Chain`, and not the one
  over one particle per site, without a warning.
- `get_highorder_correlation_matrix(T=T, mode="ED")` of a Hamiltonian too large
  for its full spectrum sums the `n` lowest states, and raises when they are too
  few for that temperature. It always raised `NotImplementedError`.
- `dex=` on ED averages over up to 512 states, and not 32.

## Non-Hermitian and open chains, 2026-12-27

- `get_dynamical_correlator(T=)` with `submode="CVM"`, `"CVM_explicit"` and
  `"KPM"` (and `"ED"`, `"INV"` on ED), `get_gr(T=)`, `get_distribution(T=)`,
  `get_distribution_moments(T=)`, `get_spectral_function(T=)` and
  `evolution_DC(T=)` take a non-Hermitian $H$, on ED, v3 and `"python"`. They raised. The correlator is the sum over
  left and right eigenstates with the weights $e^{-E_n/T}/Z$, whose limit
  $T\to0$ has the left ground state as bra.
- `evolve_and_measure(T=)` and `evolution_ABA(T=)` start from the thermal state
  of a non-Hermitian $H$ too. They raised.
- An $H$ can be Hermitian in the conserved sector and not in the sector that the
  pair reaches: a two-body loss is zero at `Nf=1` and acts on the second particle.
  `get_gr`, `evolution_DC(T=)` and, on ED, the correlator with `T=`, with
  `submode="ED"` and with `submode="EX"` took the Hermitian route there, and were wrong
  by the size of the curve, with no warning. They take the non-Hermitian route now, or
  raise where it does not exist (`submode="ED"` at $T=0$, KPM without `E_max`,
  `metts_dynamical_correlator`).
- `get_rdm(T=)` gives the density matrix of a site for a non-Hermitian $H$. It
  raised. The matrix is not Hermitian.
- `submode="KPM"` with a non-Hermitian $H$ in a conserved sector takes a pair
  that changes the charge, and so does `submode="EX"`. Both raised.
- `gs_energy_generalized(A)` of a non-Hermitian $H$ with an $A$ that does not
  commute with it could return the second level without a warning, in 2 of 20
  random chains of 4 fermions (-0.7810 for -0.7833). It looks for a lower level
  by imaginary time now, and none of 600 solves missed it. On v3 it also answers
  when every start of NH-DMRG fails, where the call raised in about 1 of 40 solves of
  one chain. The call is about 1.4 times slower.
  The 600 solves have an $A$ that is well conditioned. When $A$
  is not positive definite, the call raises `RuntimeError`, as on ED. It
  returned a wrong level in silence before (-3.146 for -34.55; -2.03 for -3.2 with an $A$
  that commutes with $H$). A nearly singular $A$ warns.
- `nh_gs_method="filter"` compares its level with the lowest product state, and
  asks the imaginary-time route when that is lower. It could return the second
  level of a chain whose ground state is the vacuum, without a warning.
- `Lindblad_Chain.evolve_and_measure` repeats the evolution at two thirds of
  `maxm` when a bond is cut, and warns when the values move. The densities of 8
  fermions with loss were 7e-4 off at `maxm=24` with no warning. No value
  changes, `converged` can be `False` where it was `True`, and a call that cuts a
  bond takes about 20 percent longer. A `maxm` that holds every state gives no warning, also in
  `two_time_correlator`.
- `vev(O, T=T)` of a non-Hermitian $H$ on `julia_live` gives the thermal
  average. It raised `AttributeError`.

### Time evolution and correlators of a Hermitian chain

- `return_poles=True` or `info=True` with a list of pairs, or with one `delta` for
  each frequency, raises TypeError. They were dropped with no message.
- `applyinverse` in a sector with `inverse_solver="sweep"` refuses an operator that
  leaves the sector, as the default solver does.
- A single number as `es` gives arrays of length 1 with every submode of
  `get_dynamical_correlator`. KPM and TD gave plain numbers, and most of the others
  raised.
- `td_dynamical_correlator` of an infinite chain does not evolve the vacuum longer
  than its amplitude needs, which moves a curve by at most 1e-6.
- `get_charge_gap` in a sector that does not fix the particle number asks also the
  sector of one more particle, so the call makes one more solve.
- `evolve_and_measure(h=...)` takes a function `h(t)`, on ED, v3 and `"python"`,
  at zero and finite temperature and in a conserved sector. It raised an error
  (`tests/test_holes_2026_12_27_real.py`).
- `tevol_method="TEBD"` with a coupling beyond first neighbors, or in a
  conserved sector on v3, takes TDVP and warns, and so does `"TDVP_CBE"` in a
  conserved sector on v3. They raised an error. `julia_live` still raises.
- `evolve_and_measure` on v3 and `"python"` estimates the error of its last state
  from `dt` and `maxm`, warns when it is large, and returns it with `info=True`.
  It costs six to ten time steps. `evolution_DC` gives the same warnings at zero
  temperature. The values do not change.
- `get_dynamical_correlator` takes a list of pairs, and a `delta` with one value
  per frequency. Both raised an error. With `submode="TD"` the pairs with one
  operator $B$ share one evolution.
- `submode="TD"` on v3 and `"python"` warns when `maxm` cuts the evolved states
  too much for the broadening. On random chains of 8 and 10 sites against ED
  the curves with the warning were off by 0.007 to 0.4 of the peak, and those
  without it by 0.01 or less in all cases but one (0.027). The values do not
  change.
- A default TASK call that ends with a bound of the error above 0.03 of the peak,
  because no more rounds fit in its work, warns. It was silent up to 0.1. On one
  magnon in 39 random chains the largest error without a warning goes from 0.15
  to 0.06 of the peak.
- `submode="EX"` warns when the states beyond the `nex` of its sum carry more than
  0.1 of the spectral weight and the frequencies reach them. The curve can be
  0.5 of the peak off there, and it was silent for a Hermitian H. The values do
  not change.
- `evolve_imaginary_time` keeps a start that mixes two neighboring charge
  sectors in them, with a second run when the truncation has moved it into a
  third one. 6 fermions with N = 4 plus 1e-3 of N = 3 end at the lowest level
  of N = 3. They ended at that of N = 2, with a warning.
  A start in three sectors or more is not evolved again, and warns. A start with a
  weight below the cutoff in the others warns too, since it can be its own.

### julia_live, 2026-12-27

These raised on `itensor_version="julia_live"` and answer now, unless the
entry says otherwise (`tests/test_holes_2026_12_27_julia.py`).

- `gs_energy()` in a sector is compared with the lowest product state, solved again
  from it when that is lower, and warns, as on v3 and `"python"`. Nine fermions with
  weak hoppings on 24 random levels ended 0.05 to 0.09 too high, with no warning.
- `gs_energy(reconverge=True)` with `nh_gs_method="filter"` returned the energy of the
  state given with `set_gs()`. It solves now.
- Every reader of an infinite chain: `excitation_energies`,
  `spectral_weights`, `local_excitation_gap`, `kpm_finite`,
  `td_dynamical_correlator`, `apply_operator`, `overlap`, `summps`, the
  entanglement of a cut, the correlation length, the averages at `T=` and the
  quench. The ground state is the one of the Julia VUMPS. For
  `gs_method="idmrg"`, a cell of more than two sites or a coupling beyond the
  next cell, the solver of `"python"` is used, with a warning.
- `set_conserved_sector` with a charge modulo n (`Pf`, `Pb`, `T`), and with
  `Nf`, `Nb` or `Sz` alone on a chain with two kinds of sites.
  `submode="SECTOR"` takes such a charge too.
- A solve in a sector that leaves another charge of $H$ free, as `Nf` alone on a
  Hubbard chain, starts from the best of up to six short solves, one for each value
  of that charge. v3 and `"python"` compare these values after the solve.
- An operator whose terms cancel, such as `N[1]-N[1]`, and `(H-E)` applied to
  an exact eigenstate in a sector. Both raised an error of Julia.
- `evolve_and_measure_biorthogonal`, and `evolution_DC` with `submode="TD"`
  for a non-Hermitian Hamiltonian.
- For a non-Hermitian Hamiltonian, the averages at `T=` and
  `evolve_imaginary_time`. In a sector, `get_charge_gap` too. The product of
  an operator and a state is now truncated once, at the cutoff of the chain. A
  second truncation at 1e-13 followed it before.
- The entropies of a site and of a pair, and the mutual information, on a
  chain of electron sites.
- `get_krylov_spectrum(traceless=True)` of a Lindbladian.
- `nh_gs_method="filter"`, `kpm_energy_truncate=True` and the DMRG head of the
  NRG (`ysr.get_stm_spectrum(submode="NRG", head="dmrg")`, `nrgclustermps`).
  They run on a copy of the chain on `"python"`, with a warning.
- `dmrg_method="CBE"` in a conserved sector.
- This one changes a number. The start of a solve in a conserved sector was a
  random circuit on a domain wall, with all the charge on one side. On a long
  chain it needed more sweeps than the schedule has, and `gs_energy` gave the
  energy of a state that was not converged (-48.09 for -49.26 on the 56 sites
  of finding 2 of `docs/audit_2026_11_15_hole_hunt.md`). The start now has its
  charge spread evenly along the chain (`mpsjulialive/sector.py`,
  `even_plan`).
- This one changes a number. `cvm_solver="variational"` squared a compressed
  MPO of $H-E_0-\omega$, which is not positive on a long chain, and gave a
  wrong weight or raised. The square is now exact, and the route warns when
  its truncations lose weight, as on the other backends.

### The hunt of the morning, 2026-12-27

The findings of `docs/audit_2026_12_27_hole_hunt.md`. The first list is numbers
that were wrong with no warning (`tests/test_audit_2026_12_27_lead.py`).

- An $H$ given as an MPO (`sc.toMPO(h)`) with an anti-Hermitian part below about
  1e-2 counted as Hermitian. `gs_energy()` lost the decay rate: -1.7229 for
  -1.7238-0.4219i in units of 1e-3 of the exchange, on v3 and `"python"`. The
  test is relative to the coefficients now, as for a sum of operators.
- `submode="SECTOR"` on a `Mixed_Spin_Fermion_Chain` with boson sites, without
  `sector=`, took the number of electrons as the number of bosons. The curve was
  0.73 off at a peak of 0.89.
- `gs_energy(reconverge=True)` after `gs_energy_generalized` on v3 could stay in
  the $S_z$ block of the generalized state: -1.3487 for -1.4673 in 10 of 26 runs.
- After `get_gs(best=True)` the correlators ignored `dex=`, and the certificate of
  the solve was lost. The weight of a doublet was that of one random member, 0.20
  to 0.80 for 0.5.
- `get_second_order_correlation_entropy(T=)` of a non-Hermitian $H$ raises
  `ValueError`, as the first order does. It gave 1.408 or 2.010 for the same chain
  in two orders of the sites.
- `get_distribution(mode="ED")` returns its curve up to 0.99 of the window, as on
  DMRG, and not up to 0.95. With `scale=` 5 percent above the largest value of $X$
  the integral was 0.556 for 1. At the default window a line at the edge gains up
  to 2 percent.
- `get_distribution` and its moments could take one moment less when
  $3\,$`scale/delta` is an integer, from call to call. The peak moved by up to
  1.3 percent. It is the integer now.

- In a conserved sector of a chain above 24 sites a loss on few sites could count as
  zero, on v3 and `"python"`. One electron on 40 sites with a loss of 0.3 on one of
  them was taken as Hermitian in 19 of 20 calls, and `gs_energy()` gave -1.98635
  for -1.98623-0.01048i. The test goes over the whole sector now.
- `get_esr_spectrum`: a spin that is not coupled to the tip spin no longer broadens
  its line. With four free spins next to it the peak was 0.596 of the Bloch value, on
  every route and with `method="floquet"`. Lines closer than their width are
  solved together. Two spins with J = 1 GHz in a uniform field had 0.197 for 0.233
  of the one-spin peak, and a free spin 1 moves by 3 percent at 50 mK and 30 percent
  at 1.2 K. Chains of 4 to 6 spins with an exchange of 30 GHz move by up to 7e-3
  (DC) and 2.5e-2 (homodyne). `width` of `return_poles=True` is that of the common line
  for pairs whose lines coincide.
- `"python"`, excited levels under a large charge penalty in $H$: up to 0.9 too high with
  `method="state_averaged"` at a penalty of 1e6, and 6e-4 with `method="penalty"` when
  the charge is written as `Cdag*C`. With two allowed values of the charge the ground
  state was up to 4e-2 too high at a penalty of 1e4.
- `"python"`, weak couplings and fields next to a high power of a boson operator were
  left out of $H$. Energies move by up to a quarter of the coupling.
- `ysr.get_impurity_thermodynamics`: the curves are not smeared in T any more. A free
  spin 1/2 in a field of 0.01 at T=0.002 and Lambda=2 had an entropy of 0.0525 for
  0.0402, and it was up to 0.17 off for free spins and dimers on one metal. At a Kondo
  crossover with Lambda=4 it moves by up to 0.025. With `nz=1` the oscillation of a
  single mesh shows now, up to 0.10 in the specific heat of a resonant level, with a
  warning. Take `nz` of 2 or more. The default curves at Lambda below 2.8 move slightly,
  since the length of the chain at each T follows the cut of the states. The result has `mesh_error`, `cut_entropy` and
  `cut_heat`.
- The spin, charge, orbital and cross susceptibilities and spectra of the exact NRG at
  T > 0 were too large when the cut of the states went through a multiplet, or a
  doublet in a weak field: 36.42 for 22.08 in the static charge susceptibility of a
  level at U=0 and T=0.02. T = 0 does not change.
- The thermodynamics on a Wilson chain given by hand that falls and rises again, or
  has a zero hopping: an entropy of 1.87 for ln 2.
- `spin_chain_on_metal` with spins 1/2 and a large positive `Dz` had empty spin sites
  in the ground state, 2.866 for an energy of 3.840 at `Dz=20`. The default `Upen`
  counts `Dz` now.
- `get_esr_spectrum` of coupled spins: the dephasing of `T2` is local noise on each spin, and
  not the same rate for every coherence. For two spins with equal fields and an
  exchange above the width, with `T2` of the relaxation alone, the peak was 0.81 of the
  exact one, and is within 4e-4 now. Widths in `return_poles` change too. A line between
  two states m and m' of a spin above 1/2 dephases (m-m')^2 times faster: the peak of the
  +2 to -2 line of a spin 2 is 11 times lower at `T1=1e4`, `T2=50`. One spin
  1/2, and spins with no coupling, are the same. A site with `site_weights` 0 does not
  dephase now.
- `get_density`, `get_density_fluctuation` and `get_magnetization` with `T=` on a
  non-Hermitian chain return complex numbers. They dropped the imaginary part, up to
  0.09 in a density of 4 sites.
- The structure factor of an infinite chain whose state repeats after more than one
  cell is taken over the whole period. For the Heisenberg chain of spin 1/2 on one
  site, VUMPS on `"python"` at `maxm=16`, the largest $S(\pi)$ was 513.7 and is
  1.2. With iDMRG it was 1.6195 and is 1.7082 (1.7160 on two sites).
- `get_correlation_length` of such a VUMPS state was infinite. It is the one of
  one ordered state now. `vev`, `correlator`, `get_rdm`,
  `get_counting_statistics` and `get_bond_entropy` give the mean over the ordered
  states, with a warning.
- The connected `td_dynamical_correlator` of an iDMRG state that is a
  superposition loses a false weight, 0.28 at most in an ordered Ising chain.
- `evolve_and_measure(h=h(t), return_wf=True)` gives the final state with its exact
  phase. TDVP lost the phase of $\langle H\rangle$, and every integrator that of a
  constant h(t). Overlaps with this state change, averages do not.
- The `step_error` of `evolve_and_measure(h=h(t))` on v3 and `"python"` sees a change
  of h(t) inside the run. A pulse in the middle was 5.5e-2 off with a `step_error`
  of 4e-7. It is larger now for most drives, and some runs warn that did not. The
  averages do not change.
- `evolve_imaginary_time` and `evolve_imaginary_time_and_measure` of a non-Hermitian
  $H$ on DMRG warn when the state falls to a level that the start does not hold. The
  numbers do not change.

These raised and answer now.

- `Spinon_Chain.get_gr()` at $T=0$ for a non-Hermitian $H$.
- `timedependent.evolution_DC(mode="ED", wf0=)` after `set_gs()` on a chain that
  never solved.
- `gs_energy_generalized(c)` with a number `c` as the metric.
- `ysr.impurity_didv` at B=0 with operator names that are not strings.
- `get_correlation_length` of a non-Hermitian infinite chain of fermions, and every
  reader of a non-Hermitian infinite chain with couplings beyond first neighbors.
- `apply_operator` on an infinite state that is a superposition. A state with a
  smaller norm per cell is dropped.
- `get_gaussian_state(h=, delta=)` of a superconducting chain whose end modes
  split by 1e-10 to 1e-6 of the hopping.
- `get_dynamical_correlator(T=, submode="KPM")` on DMRG in a sector, for an $H$ that
  is Hermitian in the sector and not outside of it. A pair that changes the
  charge takes the non-Hermitian KPM, with `E_max=`, as on ED.
- `submode="KPM"` with `mode="ED"` and `wf0=` in a sector, for a pair that changes
  the charge.
- `get_nh_levels(H=h)` of a chain with no Hamiltonian set.
- `metts_dynamical_correlator("ZZ", T, i=1, j=2)`, `wf + s` with `s` a sum of
  `mps_sum`, and `applyoperator(sc.toMPO(A), wf)`.

## Compatibility holes, the night of 2026-12-28

### Ground and excited states

- `gs_energy`, `get_excited`, `get_gap` and `gs_energy_generalized` under a large
  penalty (or a very large U), on v3 and `"python"`. The sweeps mixed in the states of
  the bonds. A generalized solve was 0.45 off on v3 and 6 on `"python"`, an excited
  level 1e-2 on v3, all silent; most ground states warned. The energies are right to
  1e-7 now, and the levels to 2e-5.
- `gs_energy` of a non-Hermitian H under a penalty of 1e5 to 1e6: 0.9 to 5.6 off, silent.
  `get_nh_levels`: 1e-2 off at 1e3. Both are at 1e-8 on 5 spins. Their certificate counts
  a penalty as at most ten times the terms that move something, so more of these solves
  warn.
- An H given by `toMPO()` in a conserved sector: energies up to 1.3 lower. The
  comparison of the blocks was skipped there.
- The same with the penalty written in `Cdag*C`: `gs_energy` on v3 was 0.2 to 0.7 off for
  six fermions at 1e6. `get_excited(n=3)` of that H times 1e4 was 2 to 3 hoppings off, and
  that of a non-Hermitian chain gave the sixth level for the third. `get_nh_levels` with a
  loss at a penalty of 100 was up to 2e-2 off in some chains.
- v3 takes about twice the time of before at a large U (Hubbard, 8 sites, U=20: 1.6 s for
  0.85 s), and the same up to U=8.
- `gs_energy` under a penalty P(Q-q)^2 warns when its own check, in the units of the other
  terms, fails. P(Sx_tot-m)^2 at P=1e6 was 0.6 to 3 off on v3, silent. The number is still
  wrong, and the warning advises a smaller P or `set_conserved_sector()`.
- `get_heff` raises when the levels cannot tell the operators apart, as ED did. On DMRG it
  returned random couplings, 65, 21231 or -848 for the same call.
- `dmrg_method="CBE"` for excited, generalized and non-Hermitian solves takes two-site
  DMRG with a warning. It raised.
- `get_excited` and `get_gs_degeneracy` of a non-Hermitian H in a space of a few
  states answer, from the whole matrix. They raised.

### Dynamical correlators and spectra

- The spectral functions and the dynamical correlator of a non-Hermitian chain with the
  default keywords are resolvents (`submode="CVM"`), with a warning, and w=0 is the
  chemical potential in H. They raised, and so did TD, TDZ, TASK, ROOTN, CVMimag and
  SECTOR.
- The non-Hermitian KPM finds `E_max` itself.
- `get_kondo_spectrum` runs in a sector of fixed Sz. The first state is in the sector,
  and the others are in every sector that the tip reaches.
- `get_kondo_spectrum` and `get_esr_spectrum` refuse a non-Hermitian H. On ED they read one
  triangle of H and gave wrong numbers. `get_esr_spectrum` refuses a sector of fixed Sz.
- `get_spectral_function(i, j)` between the two spins is zero when Sz is conserved. It
  raised at T=0.
- `submode="EX"` warns and names `nex` when the states left out can move the curve by more
  than 3 percent of its peak. The numbers do not change. A Hubbard chain at T=0.1 was 14
  percent off in silence.
- `kernel=` or `n=` in the correlator of a non-Hermitian chain without a submode does not
  select the KPM any more. Only `E_max=` does.
- `submode="SECTOR"` runs on `mode="ED"` at T=0.

### Time evolution and thermal states

- `evolve_and_measure`, `evolution_ABA` and `exponential` under a non-Hermitian h are
  repeated at a lower cutoff when the truncation can grow, and so is `evolve_WF`. Averages
  were up to 0.57 off, silent, for four bosons with a loss.
- The evolution of an electron on an empty chain moves by up to 7e-5, closer to the exact
  one, and `evolution_ABA` of fermions by 2e-7.
- `step_error` counts a jump of h(t) near the end of a step.
- `evolution_ABA` with TDVP at T far below the gap moves by up to 1.3e-3.
- `evolve_imaginary_time` from a start with a small weight of the ground state on every
  site ends in the ground state. It stopped in between, 0.25 per site off.
- `metts_vev` and `metts_dynamical_correlator` run on fermion, boson and clock chains
  without `basis_ops=`. They raised.
- `evolve_and_measure_biorthogonal` raises for a complex `dt`.

### Infinite chains

- `summps` and `apply_operator`: averages of a sum of states with an overlap above
  1-1e-7 per cell move by up to 2e-5.
- `apply_operator` that leaves several ordered states gives their superposition. It
  raised, or kept one of them.
- `get_rdm` of a topological superconductor has no elements between the two parities.
- VUMPS on a cell shorter than the period of the state solves the longer cell and keeps
  the superposition of its translates, with a warning. The energy is lower, averages are
  means over the translates, and the bond dimension is the sum of theirs. For a charge
  order on v3 the energy was -1.95332 and is -2.08795. For the gapless Heisenberg chain on
  one site at `maxm=24`, v3 now gives -0.443136 for -0.443051, in 16 s for 4 s, and an entropy
  with a log 2 of the two translates. `"python"` keeps the state of one site there.
- `td_dynamical_correlator` of an infinite chain has the default `delta=0.2` (it was 0.05),
  and without `nt` the time is 6/`delta` (it was 200 steps), so default curves change: the
  lines are broader and have their full height. A run at a small `delta` takes longer. It
  warns when the light cone reaches the end of the window or leaves `x_values`.
- `get_correlation_length` warns when iDMRG did not converge.
- The density, the magnetization, the structure factor, the counting statistics and the
  spectral function of a cell with sites of different kinds answer. A site without the
  operator adds zero, and the spectra are per site that has it.

### Impurities

- `get_impurity_thermodynamics`: the specific heat moves by up to 0.04 above 0.3 D on
  broad levels. T above 0.38 D does not raise any more. `mesh_error` is larger and warns
  more often. With two metals it moves between 0.25 and 0.35 D: at 0.28 D against free
  fermions the error goes from 0.96 to 0.25 (`Lambda=3`, Gamma=0.05) and from 0.23 to 0.36
  (`Lambda=2`, Gamma=0.2). Above 1024 states of the impurity, or 64 on two metals, it raises.
- `get_impurity_thermodynamics` and `get_spin_spectrum` raise after a change of H by hand.
  They answered for the old H.
- `get_spin_spectrum`: T > 0 and `charge=True` with a gap run, and it warns when `keep` is
  too small on one chain.
- `get_stm_spectrum(submode="NRG")` runs below 5 Wilson sites.
- `nrgmps.twin_chain` refuses a gap and spins above 1/2, which it dropped.
- `get_kondo_cloud` and `get_kondo_screening` take `T=`. With `E=`, `Tchi_imp` is nan with a
  warning.

### Every kind of chain

- `get_rdm` of several sites or of a given state, and the entropies of a site, a pair and
  a bond at T > 0, answer. They raised.
- An ED state of a sector is taken by the same chain without a sector, and refused only
  when it has weight outside the sector of the chain.
- `load_state` of an MPS file on a chain that answers by ED gives an ED state, not an MPS.
- Density matrices and entropies on ED answer for spins above 3/2 and for
  `Spinful_F_Fermionic_Chain`.
- `random_product_state` answers on every kind of site and in a sector.
- `get_correlation_entropy` of an ED state in a sector, and `get_dm` of any ED state of
  fermions, answer. They raised.
- `random_product_state` of a `Spinon_Chain` has one electron on every site.

### `julia_live`

- `sector_gap` and `get_charge_gap` after `set_gs()` solve the ground state. They took the
  energy of the state that was set, -0.7227 for 1.0127 with four fermions.
- A weak loss on one site of a long chain in a sector is not taken as Hermitian any more.
- `evolve_and_measure` checks `dt` and `maxm` and warns, as the other backends.
- `evolve_and_measure` and `evolution_DC` take a non-Hermitian H at T > 0.
- `tevol_method="TEBD"` beyond first neighbors takes TDVP with a warning. It raised.
- `nsweeps=0` raises ValueError. It gave an energy of zero. v3 and `"python"` raise the
  same now, and not IndexError.
- `get_excited` in a sector whose Hamiltonian has several blocks that no local step joins,
  such as `Pf` with `Ps` on a `Spinful_Fermionic_Chain`, searches each block and keeps the
  lowest state. One random start over all of them could miss a level (0.07 off on three
  sites, in 2 of 19 runs), or raise a `JuliaError` when a state was found twice. The search
  costs as many solves as there are blocks. A sum of two states of a sector that is zero no
  longer raises.

### The decisions of the morning after

- A topological superconductor with a positive hopping on one site per cell (H = +t with
  a pairing) is solved on two cells, with a warning, and converges. It kept the energy of
  an unconverged state, above the exact one by more than 1e-3 at `maxm=2`, and is now 5e-6
  above it there and exact at `maxm=8`. The averages are those of the chain with two sites
  per cell. The entropy is larger by log 2, since the stored state has a definite fermion
  parity, and a warning says so.
- `get_full_SS_correlator` runs on the default mode of `get_dynamical_correlator`, DMRG. It
  ran on ED unless `mode="DMRG"` was given. Without a `submode` both modes take KPM, and
  the curves agree to 6e-4 on a ring of five spins. `submode="ED"` now needs `mode="ED"`,
  and raises a ValueError without it.
- `get_kondo_spectrum(submode="TASK")` at T=0 warns when the ground level holds more states
  than `n_gs` averages over, unless the level is one spin multiplet, whose members all give
  the same curve. The numbers do not change. On a spin 1 at the crossing of two levels one
  state gives 1.0 to 2.0 at zero bias, from solve to solve, for the average 1.5.

### The window of the thermal KPM with a loss outside of the sector

- `get_dynamical_correlator(submode="KPM", T=T)` on DMRG finds its window without `E_max`
  for a loss that acts only outside of the sector and a pair that changes the charge. It
  read the two edges of the band as a width and a center, and raised. The curve is the one
  of ED to 1e-6 of the peak.

### One table for the methods of the dynamical correlator on ED

- On `mode="ED"` a `delta` that is not positive raises ValueError on every submode. `EX` and
  the non-Hermitian KPM of a pair that changes the charge of the sector, and `SECTOR`,
  returned a curve for it.
- On `mode="ED"` a keyword that the method does not read raises TypeError in a sector too:
  `rtol` with KPM, `TD`, `TDZ` and `ROOTN` at T > 0, and `hodc_order` or `hodc_eta` with the
  non-Hermitian KPM, for a pair that changes the charge. They were ignored there, and raised
  for every other pair.

## The night of 2026-12-30

### Time evolution

- `tevol_method="TDVP_GSE"` on `julia_live`, and `gse_order=` of `evolve_imaginary_time`
  there, expand the bonds with Krylov vectors at `maxm`. They were cut to one state more than
  the state has, 2 for a product state. On three Hubbard sites from a product state the
  evolution was 1.6e-2 off. It agrees with ED now, as v3 and `"python"` do. An
  expansion that changes the state is refused and warned, as for `"TDVP"`.
- `evolve_imaginary_time(shift=number)`, and `shift="energy"`, warn when the energy rises along
  the evolution. A shift far below the ground-state energy gave a wrong state with no
  message: 2 below it, on 8 Heisenberg spins at tau = 30 and `cutoff=1e-8`, the energy ended 4.6 too high.
  The numbers do not change. The default `shift="ground"` had this check already.
- `evolve_imaginary_time` and `evolve_imaginary_time_and_measure` with the default
  `shift="ground"` are right in the middle of the evolution too. For a start with a small
  overlap with the ground state the steps were too long at the times where the energy falls.
  <H> was 0.78 off at one time for 8 spins, 1.7 for 40, and by the time-step error alone up
  to 0.4 per site for 100, with no warning. The end was right. It is below 3e-3 now for the
  first two, which is the truncation. A start with a large overlap gives the same numbers.
- They warn when the steps are too long, as with `order=2` at the default `nsteps`.
- They use a smaller cutoff, down to 1e-20, while the state holds the ground state with an
  amplitude below 1e-3. The truncation was 7e-2 of a range of 8.6 in <H> at the times where the energy
  falls, for 9 spins with an overlap of 2e-8, and 0.11 for 16 spins. It is 1e-4 now. Such a run
  on 40 spins takes 2 to 3 times longer.
  The end of the evolution was right, and a start with a larger overlap gives the same numbers.
- `evolve_and_measure(wf=...)` under a non-Hermitian h computes the start again at a smaller
  cutoff when `wf` is the ground state of the chain, as it did without `wf`. The averages were
  up to 0.12 off for four bosons with a loss, with `converged=True`, and 0.49 for a start solved at
  `cutoff=1e-4`. For another state, and in `exponential` and `evolve_WF`, the result does not change.
  The growth of the error of the start is measured by one more run, goes into `truncation_error`, and
  warns. The cure is a start computed at a smaller `cutoff`. The error of the start comes from its
  solve for a state of `get_gs()`, also times a number. An operator applied to it adds the square root
  of the `cutoff`, which is a bound. For any other state it is a bound from the Schmidt weights. The
  bounds can be 100 times too large, and then a right result is warned, mostly at a `cutoff` of 1e-10
  and more. A state that was truncated at a cutoff above 1e-3 is not noticed. The error that the
  start has by itself, without a growth, is not counted.
- Real-time evolution, `submode="TD"` and `"TDZ"` on `itensor_version="python"` in a conserved
  sector are right when H has a loss that vanishes in the sector, as -i Sz at Sz=0. The rounding
  outside of the sector grew: an average was 0.44 off at t=5 with no warning, `"TD"` was 3 percent off,
  and `"TDZ"` diverged. v3 was right.

### Spectra

- With `kpm_extrapolate=True` the `"hodc"` kernel gives lines of half width `delta`. They
  had `kpm_extrapolate_factor` times `delta`, 2 by default, with no warning: a peak of
  0.43 for 0.78 on free fermions. This is the kernel of `get_spectral_function` and
  `get_spin_spectral_function` at T > 0 and with `manifold=True` on DMRG. A call with
  `hodc_eta=`, and the other kernels, give the same numbers as before. The `delta` that
  `get_dynamical_correlator_moments` returns is now the one of the call.
- With `kernel="hodc"` a KPM spectrum keeps the tails of its lines outside of the band.
  They were cut to zero there, on DMRG and ED. `get_spectral_function` of a chain with
  pairing, and at T > 0, uses this kernel: on 4 sites at `delta=0.3` it was 3 to 13 percent of
  the peak off, and is 1 to 2.5 percent off now. The rest is the number of moments:
  `kpm_n_scale=2` gives 1e-3 or less. `get_distribution(xs=..., kernel="hodc")` keeps the
  tails too. The other kernels give the same numbers.
- `get_dynamical_correlator_moments(mode="ED")` in a conserved sector, for a pair with one
  part that keeps the charge and one that changes it, such as Sx + Sz at fixed Sz, has both
  parts. The part that keeps the charge was missing: mu_0 was 0.075 for 0.130 on a chain
  of spins 1/2 and 1. DMRG had it, and the curve of `get_dynamical_correlator` too.
- `submode="EX"` of a non-Hermitian chain on `mode="ED"`, for such a pair, was 0.24 to 1.5
  of the peak off for the same reason. It agrees with the resolvent now.
- `dex=` with T > 0 raises TypeError on DMRG, as on ED. It was ignored there.
- `get_spectral_function` and `get_spin_spectral_function` return what `info=True` or
  `return_poles=True` ask for when they are made of dynamical correlators, one entry for
  each part. It was computed and dropped. No curve changes.
- `info=True` with `manifold=True` or `dex=` on DMRG raises ValueError for a Hermitian H, as
  on ED. It was ignored.
- A list of pairs with no `es=` takes the grid of the first pair for all. In a sector two
  pairs can take two methods with different default grids, and the call then failed.
- `get_spinflip` and `get_orbital_cotunneling` at T > 0 with a `submode` other than `"ED"`
  subtract the thermal average of the operator. They subtracted the average in the ground
  state, which leaves an elastic line at zero bias: 0.33 of the peak on a Hubbard dimer in a
  field at T = 0.3 with CVM, 0.51 with KPM.

### The time step of the spectra of an infinite chain

- `td_dynamical_correlator` and `get_spectral_function` choose `dt` from the energies of the
  lines when it is not given. It was 0.1 in any units, so lines above about 30 came out at
  wrong frequencies or were cut to zero, and no warning named `dt`. One electron on an empty chain
  with levels between 39.2 and 40.8 was the whole peak off, and is 0.003 of it off now. The step stays 0.1
  for lines up to about 10 and a `delta` up to 2, and these curves do not change. A `delta`
  above 2 takes a shorter step.
- A given `dt` that is too long for the lines warns.
- Frequencies above pi/`dt` give the tail of the lines. They gave zero.

### Infinite chains with electrons and spins in one cell

- `get_structure_factor`, `get_string_correlator`, `get_counting_statistics` and
  `td_dynamical_correlator` read a quantity on every site that has it, also where the site has
  it under another name. In a cell with a spinless and a spinful site, `"N"` left out the
  spinful one, where the number of particles is `"Ntot"`. In a cell with an electron and a
  spin, `"Sx"` and `"Sy"` left out the electron, which has `"S+"` and `"S-"` only. There was no
  warning. For an electron and a spin in a singlet S(q=0) of `"Sx"` was 1/4 for 0. S(q) is per
  site that has the quantity, so its norm changes too in these cells.
- `"C"` in a cell with spinless and spinful sites raises ValueError in these readers, as in
  `get_spectral_function`: give `"Cup"` or `"Cdn"`. It left out the spinful sites.
- On a cell of spinful sites `"N"`, `"Sx"` and `"Sy"` work in these readers. They raised.

### Squares of the spin

- `Sx2`, `Sy2` and `Sz2` work on every spin on v3 and `"python"`, as on ED. They existed for
  spins 1 and 2, and raised RuntimeError on v3 and ValueError on `"python"` for the others.

### Ground states and levels

- `get_excited` and `get_excited_states` of a Hermitian H with a large penalty in large
  units return the lowest levels in order. A level could be skipped with no warning, up to
  0.8 of the hopping off: in 8 of 12 runs on 8 spins at H = 1e3 (H0 + 5e6 (Sz+1)^2), and in 6 of
  6 on v3 for 8 fermions at 1e4 (H0 + 1e6 (N-3)^2). The two sizes are what matters, since
  the rounding of the penalty has to be above 1e-6. Other Hamiltonians give the same
  numbers.
- `get_excited`, `get_excited_states` and what reads them (`get_gap`, `get_gs_degeneracy`)
  give the levels of H after `set_gs` of a state that is not an eigenstate, with a warning
  that says so. That state was taken as the lowest level: -2.546, -2.084, -1.950 for -2.556,
  -2.084, -1.973 on 6 spins, with warnings that asked for a larger `maxm`. With n=1
  the energy of the state itself was returned, with no warning. The chain keeps the state, and
  `gs_energy`, `vev` and the correlators read it as before. The state of
  `gs_energy_generalized` is treated the same way. An eigenstate set by hand is still the
  first level. v2 is as it was.
- A chain that goes from v3 to `"python"` pickles before its next solve. It raised TypeError.
- `dmrg_method="CBE"` on v3 and `"python"` warns when the sweeps do not converge and when
  `maxm` cuts the state, as two-site DMRG does. It never did: on v3 there was no check, and
  on `"python"` the spread of the local energies was not measured. Free fermions of 24 sites
  at `maxm=16` were 6.5e-5 of the energy scale above the exact energy with no word.
  `gs_certificate` now has all its entries after a CBE solve. On v3 it was None. The energies are the
  same. The estimate of the error takes the spread three times, since a CBE solve has
  fewer states on a bond than one of two sites. `julia_live` keeps no record with CBE and
  still does not check it.
- A ground state solved with a `cutoff` above 1e-11, on v3 and `"python"`, warns when the
  variance of H says that the sweeps stopped in a wrong state. Spins coupled in far pairs
  ended 0.3 to 1.1 above the ground state with `cutoff=1e-5`, converged, and about a third of these
  runs said nothing. The energies are the same, and the default cutoff has no such check.
  The warnings of the sweeps name `cutoff`, and not `maxm`, when the bonds are
  below `maxm` at such a cutoff.

### Projected states

- `get_gaussian_state(gutzwiller=True)` raises ValueError on DMRG when no configuration of the
  state is free of double occupancy, as four electrons on three orbitals, as `mode="ED"` did. The
  projection left the rounding of the state, which was normalized: a state with 2.0 to
  2.7 electrons for 4, with no warning. Other states do not change.

### Open systems

- `Lindblad_Chain.get_spectrum` on DMRG in a conserved sector gives the levels of that sector alone.
  Every other sector has a steady state too, and weight that leaked to one in the evolution could grow
  to a second level next to zero. The gap was then wrong: 0 for 0.33 and 0.02 for 1.57 on
  three spins, in 1 of 21 and 1 of 19 random chains on `"python"`, and the warning said that the
  steady state is not unique, or that the gap is not converged. An average in the steady state was
  6e-4 off in the first of them, and is 7e-8 off now.
