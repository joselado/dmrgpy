---
paths:
  - "docs/audit_*.md"
  - "docs/numerical_changes.md"
  - "docs/test_suite_reduction.md"
  - "tests/test_audit_*.py"
  - ".claude/skills/hole-hunt/**"
---

# The audits: the records, their scope and what is left open

This is the part of CLAUDE.md's section on the audits that matters only
when a hunt runs or a record is read: the list of the records, what every
hunt leaves out by construction, and what the records leave open. It
loads when a record, the ledger, a regression file of a hunt or the
`hole-hunt` skill is read or edited. The durable rules the hunts left are
in the rule file of their part of the code, one line each at the top and
in full below.

## The records

Ten hole hunts, a fix pass and one review ran between 2026-08 and
2026-11-21, each hunt a multi-lens search for numbers that are plausible and
wrong, with every finding reproduced, handed to a reviewer briefed to refute
it, and fixed: `docs/audit_2026_08_hole_hunt.md` (21 findings),
`docs/audit_2026_09_hole_hunt.md` (36), `docs/audit_2026_09_24_hole_hunt.md`
(16), `docs/audit_2026_09_24b_hole_hunt.md` (18),
`docs/audit_2026_09_24c_hole_hunt.md` (18),
`docs/audit_2026_09_25_open_items.md` (ten open items, a fix pass rather
than a hunt) and `docs/audit_2026_09_25b_hole_hunt.md` (29, all fixed on
2026-09-26 together with its leads), followed by the 2026-09-26 review of
`"python"` real-time evolution (regressions in
`tests/test_pyitensor_time_evolution_review.py`, measurements in
`docs/numerical_changes.md`, leads ranked in
`docs/time_evolution_improvement_plan.md`), and by
`docs/audit_2026_10_hole_hunt.md` (7, over the TASK correlator and the Kondo
spectrum on fermion chains, all fixed on 2026-10-23), and by
`docs/audit_2026_10_23_hole_hunt.md` (four bugs and one performance item,
over the least-covered areas rather than a commit; the bugs fixed the same
day, and its nine leads reviewed the same day into six more findings, all
fixed), and by `docs/audit_2026_11_hole_hunt.md` (17 findings over the Kondo
machinery, bugs and measured hot spots together, 16 fixed on 2026-11-12; its
rules are in `.claude/rules/kondo.md`), and by
`docs/audit_2026_11_21_hole_hunt.md` (22 findings over the 158 commits since
that one, hunted by read-only agents with every repro run by the lead, all
fixed on 2026-11-21; three only in part: finding 1 on DMRG is a guard rather
than a closing stage, finding 3's DMRG half warns, and finding 4 warns on
DMRG and keeps the free-spin band on the Krylov routes). The night of
2026-12-06 added `docs/audit_2026_12_06_hole_hunt.md` (23 findings over the
68 commits since, hunted with repros run on a second workstation and every
finding reviewed, all fixed the same night). Two more hunts over the night's
own work followed before the morning: `docs/audit_2026_12_06b_hole_hunt.md`
(7 findings, the v3 half of the sector start left open) and
`docs/audit_2026_12_06c_hole_hunt.md` (5 findings, all fixed). The night of
2026-12-10 added `docs/audit_2026_12_10_hole_hunt.md` (17 findings: 15 from
an eight-lens hunt over the 28 commits since, one, the global subspace
expansion, found during its fix pass, and one, a silent wrong block of a
`"python"` sector solve, found by the measurement of the `qndmrg` gate the
next morning; all fixed but one, which is the author's choice, and the last
in part). The night of 2026-12-12 added `docs/audit_2026_12_13_hole_hunt.md`
(12 findings over the 37 commits of the cluster NRG with an MPS head, bugs
and speed together, read-only hunters with every repro run by the lead, all
fixed the same night, and four more from a second hunt over those fixes,
three fixed, and seven from a third hunt over the NRG tail and the spin
route, all fixed, two in part, and eight from a fourth over the sector
solve, the superconducting substrate and the infinite chains, six fixed and
two left as picks, and five from a fifth over the Lindblad chain, the
entanglement readers and the boson chains, all fixed, then a sixth of six
lenses and a seventh, a workflow of twenty, whose confirmed wrong numbers
are fixed but for three left open, and the YSR ones uncommitted at the end
of the night). The night of 2026-12-17 added
`docs/audit_2026_12_18_hole_hunt.md` (11 findings over the merges of that
night, 10 fixed, one in part, and one withdrawn). The same day added
`docs/audit_2026_12_18b_hole_hunt.md` (7 findings of a three-lens hunt
over the random sketch, from the plan `docs/sketch_plan.md`: all fixed,
one in part on v3). The night of 2026-12-22 added
`docs/audit_2026_12_23_hole_hunt.md`, a chain of hunts over the whole code,
bugs and speed together: hunters and fixers that ran nothing, every repro
run by the lead, and every fix read by a second agent. Hunt 9 of it compared random models and random
calls with ED, and found what no reader had. Hunt 11 did the same on 2026-12-23
where the earlier scripts had not reached. Hunt 12 changed a problem in ways
that must not change the answer (units, order of the sites, gauge), hunts 13
and 14 followed states and chains through a sequence of calls, and hunt 15 read
every stored answer and its key. The full suite was not run on
these commits. Its durable rules are in the rule files, each
with its test in `tests/test_audit_2026_12_23_*.py`. The record
`docs/audit_2026_12_24_review.md` is the review of the night of 2026-12-24
(16 findings, fixed or refused, one of them in part). The same evening
`docs/audit_2026_12_24b_hole_hunt.md` ran twelve lenses over the whole code
(23 findings, none refuted; its Status lines say what is open). The night after, `docs/audit_2026_12_25_hole_hunt.md` ran
in rounds until the afternoon: 18 findings of its lenses (all repaired), three
reviews of the merged fixes and a fourth of the merged branch, holes that were
filled, and the local solver of v3. The full suite was not run on it. One more record is not
a hunt: `docs/audit_2026_11_15_hole_hunt.md` holds four defects found by the
2026-11-15 backend benchmark, one fixed at the size it was found at, two
fixed on 2026-12-06 and one open (see "Left open" below).

`docs/compatibility_holes_2026_12_26.md` is the record of the night of
2026-12-26, which filled combinations of feature, backend, mode, temperature,
sector and site type that raised or were ignored. It has the wrong numbers
found on the way and what is open; the tests are `test_holes_2026_12_26_*.py`.
`docs/compatibility_holes_2026_12_27.md` is the record of the second such night,
with the tests `test_holes_2026_12_27_*.py`.
`docs/compatibility_holes_2026_12_28.md` is that of the third,
with the tests `test_holes_2026_12_28_*.py`.
`docs/audit_2026_12_27_hole_hunt.md` is the hunt of the morning after it, 42 areas
read in 50 minutes, with 34 findings. All are repaired but finding 6, which is open
on v3. The tests are `test_audit_2026_12_27_{lead,time,inf,nrg,esr,py}.py`.
`docs/audit_2026_12_30_hole_hunt.md` is the hunt of the night of 2026-12-30, 20 findings
of four lenses, of the leads and of the first full suite since 2026-12-18, all repaired but parts
of 7, 8, 13 and 20. The tests are `test_audit_2026_12_30_{spectra,infinite,core,time,lead,leads,hunt_d,speed,julia}.py`.

## Out of scope by construction

**Out of scope by construction** for every hunt: the vendored ITensor and
TDVP folders, the three legacy quirks `.claude/rules/cpp-backend.md` lists
as deliberately reproduced (`evoloperator()`'s z^3/6 term on `H2`, the
`"moise"` key, the unreachable `"tevol_fit_td"` branch), the open
`docs/known_issue_*.md` items, and what `ROADMAP.md` marks as absent by
design.

## Left open

Left open and recorded as such, in the records' "Left open" and "New leads"
sections: of `docs/audit_2026_11_15_hole_hunt.md`, from the 2026-11-15
backend benchmark (finding 2, the `"julia_live"` Sz=0 sector solve from 56
sites on, was fixed on 2026-12-27), the lead of its finding 3, fixed at 10 sites: on the
PT-symmetric XX chain, several eigenvalues with one real part, one NH-DMRG
attempt in three still stalls at 12 sites and the attempts stall at 14
(ITensorNHDMRG.jl does worse), while the imaginary-time route, now
`get_nh_levels()` and the default of `gs_energy()`, finds the distinct
levels of smallest real part up to 16 sites (9 of 9 there on `"python"`, 8
of 9 on v3 at maxm=30; its stored pair passes the certificate at maxm=64, at
maxm=30 neither route does and the better pair is kept with a warning); the
`kpm_energy_truncate` window problem outside its worst regime, which
warns since 2026-12-19 and filters `t_0` and `t_1` since the same day,
whose error left is that of the local filter, and whose full recursion
and cross pairs are read only through their first two moments
(`docs/known_issue_kpm_energy_truncation_window.md`); the sliver just below
`kpm_scale=1/2` where the elastic line is distorted while the moments are
still under the bound; the truncated regime of the conjugate gradient of
CVM (warned, about 2x the cost, still unconverged), which only
`cvm_solver="cg"` and the fallback in a sector reach since 2026-12-23;
`Thermal_Spin_Chain`'s cost and its variational band
width; the MPO-set Hamiltonian and small-unit real-time evolution; v3's
Krylov exponentiator's absolute error goal (`applyExp`; METTS and CLIK
evolve under H minus the energy of the state since 2026-12-23) and v3's
run-to-run `emax` noise, which is the whole of the ED-against-v3 KPM residual;
`kpm_finite`'s `window_chain_kwargs` check; the reason for `julia_live`'s
slowdown; and `ShiftInv`'s `applyinverse(delta=)`. The variational correction vector
(`cvm_solver="variational"`) keeps its operator (H-E0-omega)^2+eta^2 as an
uncompressed operator set on v3 and `"python"` since 2026-12-01, so it no
longer raises from 16 sites, but its weight is a lower bound that converges
slowly in `cvm_maxm` near a pole (31% low at 14 sites with `cvm_maxm=32`)
and it costs 9 times more per sweep on v3; it warns with its truncation loss
and stays experimental, as a check of `submode="CVM_explicit"`, the direct
solve of the resolvent that is the working route since 2026-12-02
(`docs/known_issue_ddmrg_compressed_operator.md`, `docs/development.md` 4.13
and 4.14). `julia_live` still squares a compressed MPO there, and its
`CVM_explicit` still goes through `applyinverse`, with the expansion of its
start since 2026-12-23. The fixes of `docs/audit_2026_11_21_hole_hunt.md`
left open: the
`julia_live` side of the exact BiCGSTAB check was not measured; the cost of
the exact check and of the ESR closing stage at real size was not measured;
and v3's exact `bicstab` recurrence costs 2 to 4 times more where `maxm`
limits the solve, with the divergence under truncation still open. The fixes of
`docs/audit_2026_12_18b_hole_hunt.md` left open (v3's
`global_subspace_expand` above `maxm` was closed the same day, and the trap
of a start that skips a site on `julia_live` on 2026-12-23):
the floor of the exact NH certificate, 5 sqrt(cutoff), was measured to
30 sites only; and the "python" `TDVP_GSE` expansion, TDZ on the MPO
route, CLIK-MPS and a loop of `A*wf` written by the user still draw seed
0 at each operation.

Left open on 2026-12-19, by the author's pick: the imaginary-time route
on the 6-site PT chain in a field of 5e-5 (four levels within 1e-4 in Re)
returns a near-tied level in about 4 of 30 fresh processes on v3, and
`test_audit_2026_11_21_nh.py::test_default_nh_gs_energy_is_the_level_of_smallest_real_part[v3-0]`
fails then. The rate is the same with and without the exact-sandwich
energy of that day (4 of 30 each, D22), so the flake is older. It is the
near-tie selection that the filter route fixed for itself on 2026-12-19
(`docs/development.md`, the filter subsection), still open in
`nhlevels.ground_pair`. No
seed repeats a v3 run, since its random starts come from
`std::random_device`: that test fails in about 1 of 16 draws there, also on
the code before 2026-12-22.

Left open on 2026-12-25, by part of the code (the leads are in the record):

- **v3 local solves.** A charge that H almost conserves still traps the solve,
  and since the preconditioner without a warning: 9 of 20 runs of 8 random
  spins under a penalty of 1e3 end 0.41 too high, on `"python"` 11 of 20, and a
  Hubbard chain of 6 sites at U = 100 (gap 1.8e-4) ends in its first excited
  state in 2 of 4. Not seen in 129 runs of eight spins on v3 on 2026-12-27, and a stiff H
  is compared with short solves since then. The upper band edge keeps the old solver, since a better one
  moves the KPM windows. Excited states of long chains cost up to twice as
  much.
- **Kondo.** TASK on two superconducting leads is right but slow: 9 s on 8 sites of
  v3 and 39 s on 10, and 12 did not finish in 200 s. TASK on 16 polarized Hubbard sites is 0.06 of the peak off, with a
  warning, since the work limit stops the rounds before the flip reaches the
  ends of the chain. With 6 directions per bond in a round of `taskdmrg._enlarge`
  instead of 16 it is 0.009 off, in a third of the time; the smaller sizes were
  not measured, so the default is still 16. The NRG refuses a Dzyaloshinskii-Moriya coupling that is not along z, one next to
  `shared=`, and one next to an anisotropy E on several spins.
- **The exact head on two metals** keeps 2000 states: the first moments are 3
  to 4 percent too large and the shoulder of the Hubbard peak is 18 percent
  low. Three metals need a better truncation. The DMRG routes refuse two spins
  on one superconductor. `ysr.get_spin_spectrum` refuses two leads with different
  gaps: each lead keeps a parity of its own, and the labels of the shells hold
  that of all.
- **The evolution of a density matrix.** Its cost on 12 sites was not measured.
- **Infinite chains.** `vx_dominant_pair` and `ic_dominant_fixed_point` of v3
  see one vector of a degenerate eigenvalue, so their degeneracy test is not
  certain; `summps` does not rely on it any more.
- **Two spins on one metal in the NRG** (`shared=F`): the cut of the states
  still moves the curve of one mesh by 0.015 of its peak at F = 0.1 and
  `keep=2000`.
  `impurity_didv` with several baths needs a large `keep`: a free dimer on two
  metals is 0.33 of its peak off at `keep=1000` and 0.05 at 2000, and the check of
  one mesh at keep/2 warns.
- **Starts of a time evolution.** METTS expands the start twice only. An
  electron on an empty interleaved chain is 1 to 2 percent off with the default
  `TDVP` and with `TDVP_CBE` at dt = 0.1, linear in dt, with a warning since
  2026-12-27; `TDVP_GSE` is 1e-4 off at up to 10 times the cost.
- **`julia_live`** was not run on the changes of 2026-12-25.

Left open on 2026-12-23, by part of the code:

- **Correlators.** `REACH_PHASE` of the default time step was measured on
  one truncated chain only, and the cost grows with the reach silently; the
  warning of a total time that is too short misses 7 of 119 bad curves; the test of the growing ROOTN basis is weak;
  `pyitensor`'s `clik.matrix_elements` is not batched, and `clik.jl`
  truncates after its expansion; `start_expand` in `tdvp.jl` aborts on an
  exception instead of keeping the start.
- **The rounds of a default TASK call.** On Hubbard chains at maxm 64 and delta
  = 0.1 the default curve is 3.3e-3 (10 sites) and 3.1e-2 (12) of the peak from
  ED since the short first round of 2026-12-25, with a warning (0.12 on 14
  sites before it, not run again). `AUTO_FACTOR` = 4 has no room for three
  rounds; 12 gives 1.2e-3 and 1.5e-2 at about 3 times the cost of one round, a
  choice of the author. When no round fits and the bound is between 0.01 and
  0.1 the call is silent, and `info["curve_error"]` shows the bound.
  `get_poles` without `es`, and with it `zaverage.py`, keeps the plain tangent
  space, with the warning only.
- **The certificate of `get_dos`** is 20 times the doubling gap, a factor from
  random chains and not a bound, and `MOMENT_TOL` = 8e-3 is a compromise set on
  the same chains. A real check of the second half of the moments costs one
  more overlap per step: T_2k = 2 T_(k+1) T_(k-1) - T_2. It was not tried.
- **A missed decay mode of a Lindbladian** is repaired for product starts since
  2026-12-25 (49 random chains within 6e-4). The residual of the gap still says
  only that the level is an eigenvalue: on a ring with hopping jumps, where
  several modes sit at the gap, it is 0.4 percent off with no warning. A second
  seed is not a test: in a dense emulation it gave wrong gaps silently.
- **NRG and Kondo.** The thermal TASK near a Coulomb step fails its
  weight check and has no route of its own, `JOINED_WEIGHT_TOL` has no
  calibration, and `joined_weight` is not in `info`; the exact head of
  `nrgmps.get_stm_spectrum` is abelian; the sums over pairs of states in
  `rediagonalize`; the rotated pass of `junction_poles`; an easy-axis
  `charge_scan`; the memory of `bcsperturbative`.
- **Thermal and non-Hermitian.** The T = 0 average of a non-Hermitian H is
  not the limit T to 0 of the thermal one (kept, 2026-12-27);
  METTS runs in reals on `"python"` only, for static averages on plain TDVP
  steps (`.claude/rules/thermal.md`); in imaginary time a start that mixes three
  or more sectors can end in the ground state of another one, with a warning
  (two sectors are held by a penalty since 2026-12-27; three need an operator of
  fourth order in the charge), and a parity is not watched; a weak dissipation on 6
  spins costs a failed sparse search before the dense matrix.
- **Sectors.** The comparison of the blocks sees 6 blocks at maxm 12, no plain
  solve, no excited state and no start of the caller; the cost of
  the probes has two cuts that were not taken (an early stop, one probe for an
  SU(2) symmetric H).
- **The night of 2026-12-27.** The T = 0 limit of CVM, EX, `evolution_DC` and
  `evolve_and_measure` of a non-Hermitian H is not their T = 0 value, which takes the
  conjugate of the right state where T > 0 takes the left states (`get_gr` and KPM do
  join), kept on 2026-12-27; CVMimag up to 0.09 of the peak off below its
  bound of 0.1, from the height of its grid and not from `maxm`.
- **The morning of 2026-12-27** (`docs/audit_2026_12_27_hole_hunt.md`). The cost of
  `get_esr_spectrum`, 13 to 19 s at 9 spins, with a tried form in
  `docs/esr_stm_plan.md` (the dephasing of coupled spins is local noise since the
  same day); `mesh_error` of the impurity
  thermodynamics missed errors of 0.022 to 0.026 in 3 cases (209 runs, and J = 0.8 at
  `keep=500`), and is 5 to 9 times too large at `keep` of 500 to 600 above T of 0.2 D.
- **The night of 2026-12-28.**
  *Penalties*: one that is not diagonal, P(Sx_tot-m)^2 with P = 1e6, is 0.6 to 3 off on v3
  and 0.1 on `"python"`; `"python"` in a sector of 4 of 8 fermions with P = 1e6 on seven
  sites is 4e-3 off, since the free site stops the change of the charge across it (both
  warned since the same night, `groundstate.penalty_certificate`; it is not in
  `gs_energy_generalized` and the non-Hermitian routes, and J(Sx_tot)^2 in a weak field can
  warn on a right energy); a non-Hermitian chain of 10 spins at P = 1e6 is 8.8 off, and
  electrons at Nf = 4 with free Sz 0.7 to 1.2, both warned; `nhfilter.py`, `nhpencil.py`,
  `blockdavidson.py` and NH-DMRG keep the old tie window (by reading); nothing was run above
  11 sites. `gs_energy_fluctuation` of non-Hermitian pairs is 1e-5 to 7e-4 from ED.
  *Spectra*: the thermal spin-flip CVM of a non-Hermitian Hubbard dimer at T = 0.6 does not
  converge on DMRG (warned); the weight that EX leaves out at T > 0 is an estimate (4e-4 for
  3e-3); SECTOR at T > 0, and the moments of a non-Hermitian H, are refused; `toMPO` of a
  charge-changing operator with `mode="ED"` raises in a sector. With only Nf fixed and a
  doublet, the up-down spectral function is that of one state of the doublet.
  *Time*: a growth of e^45 to e^50 out of the sector of the start is 0.44 off, warned. With
  `set_conserved_sector` the run is right (4.9e-11), as the warning says, and to do that
  automatically is open. In imaginary time from a start with
  an overlap below 1e-6 the cutoff falls by itself since the same night. On 40 spins two
  settings differ by 2.9 of a range of 38 in <H> with no warning, and which one is right is not known.
  *Infinite chains*: VUMPS on one site finds a period of two sites and not of three or four
  (warned, but the text advises two cells); v3 and `"python"` keep different states of the
  gapless Heisenberg chain on one site; the excitations of the Majumdar-Ghosh chain differ
  between solves (0.917 and 0.752 at `maxm=2`); at `maxm=2` the state of a weak
  topological superconductor (pairing 0.1 and 0.2) on one site is dimerized, and the warning
  of its entropy calls it a degenerate order (`_merged_by_parity`), right from `maxm=6`.
  *Impurities*: `mesh_error` below 0.3 D is up to 5 times too large, and on two metals up to
  2.4 times too small; the static susceptibility of the NRG at T > 0 is up to 2e-2 off.
  *`julia_live`*: `get_excited` in a sector of several blocks missed a level or raised at
  random (2 and 2 of 19 runs of `test_both_parities_of_electrons`); it searches block by
  block since the same night, and 20 of 20 runs were right. The correlators of Hubbard, native and mixed chains, and those at T > 0,
  were not compared with ED. An evolution under a loss is not repeated at
  a lower cutoff there (by reading).
- **Truncated ground states.** Where `maxm` cuts, the sweeps have several
  minima, and more noise or sweeps do not help. It is warned since 2026-12-24
  (`GS_TRUNCATION_TOL`), and the lowest state of that `maxm` is still not
  found.
- **NRG certificates.** `cut_ratio` does not separate good curves from bad
  ones. A run at keep/2 of the twist with the smallest ratio would, at about 2
  percent of a call with `nz=8` by a count of states, not measured.
- **Infinite chains.** The sign test of the window on v3 is indirect and its vacuum branch doubles the cost
  (`.claude/rules/infinite-chain.md`, "Open").
- **Others.** the value of `VARIANCE_ROUND_TOL`; an MPO builder
  that compresses from both sides; the entropies and the density matrices
  of `julia_live` from the site arrays (not timed); the name of the
  `charge_gap` example.
