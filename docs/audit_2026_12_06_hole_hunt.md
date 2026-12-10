# Audit, 2026-12-06: seven-lens hole hunt of the work since the 2026-11-21 hunt

On the night of 2026-12-05 to 06 we ran a hole hunt over the 68 commits from
`3f73780` to `6541732e`: the Gaussian states and the Gaussian basis, the
reworked installer, the non-Hermitian eigensolvers (block Davidson, left
states, the Arnoldi restart, the EX correlator), the capability table, the
uncontracted sum of MPS and the ESR read on it, the operator set of the
variational correction vector, the TASK pole check, the direct solve of
`CVM_explicit`, the sweep check of the ground state and the state files. The
tree was clean at `6541732e`. Seven hunters, one per lens, ran their repros
on a frozen copy of that commit on the workstation d22, with the v3
extension built from it, and every candidate went to an independent reviewer
briefed to refute it, who ran its own counter-repro there. By the author's
choice of that night ("runs go to d22") the agents ran code, on d22 only,
through a runner of three, later five, slots with BLAS on one thread and a
memory cap; nothing ran on the workstation. The `nh-eigensolver` and
`resolvent` lenses ran on Fable, the other five on Opus; thirty agents in
all. The hunters returned 23 candidates, the reviewers refuted none and
narrowed 18; they are below as 23 findings, ordered by severity.

This file is the evidence, not a task list. Each finding keeps its repro
and has a `**Status**` line.

The fixes ran the same night in seven file-disjoint clusters, each an agent
in its own worktree with its runs on d22, cherry-picked onto `master` by the
lead, who ran the tests of every touched file again on the workstation. A
cluster's regression file is `tests/test_audit_2026_12_06_<cluster>.py`;
each of its tests fails on `6541732e`.

## The seven lenses

| Lens | Brief |
|---|---|
| `nh-eigensolver` | the non-Hermitian eigensolvers: `algebra/blockdavidson.py`, `algebra/arpacktk.py`, `excited.py`, `dcex.py`, `nhlevels.py`, the NH parts of `groundstate.py` and the sector |
| `resolvent` | `cvm.py`, `cvmexplicit.py`, the variational correction vector and its operator set, `pyitensor/ddmrg.py`, `resolvent.py`, `implicit.py`, the TASK pole check |
| `gaussian` | `gaussianmps.py`, `gaussianmpstk/`, `gaussianbasis.py`, the additions to `fermionchain.py`, the one-step and native Jordan-Wigner strings, the ED state and `vev(wf=)` |
| `mps-sum-esr` | `mpssum.py`, `mpsalgebra.py`, `esrtk/spectrum.py`, `pyitensor/svd.py`, the CLIK growth gate |
| `session-state` | `statefile.py`, the ground-state sweep check, `capabilities.py`, the ED operator refusals, `cppext.py`/`doctor.py` |
| `nov21-fixes` | next to the fixes of the 2026-11-21 hunt and the YSR/NRG code touched since |
| `backend-parity` | v3 and `"python"` against each other and against ED over the rows of the capability table: results and exception types |

## Scope

The window `3f73780..6541732e`, and the behaviour next to it that the window
made reachable. Out of scope by construction, as in every record: the
vendored ITensor, TDVP and ITensorNHDMRG folders, the legacy quirks of
`.claude/rules/cpp-backend.md`, the open `docs/known_issue_*.md` items, what
earlier records hold in their findings, "Left open" and "New leads"
sections, `KNOWN_DISAGREEMENTS` of `tests/test_capability_conformance.py`,
and what `ROADMAP.md` marks as absent. Two backends were out of reach on
d22 and are out of scope: v2, whose extension is not built there (a v2 call
falls back to ED), and `julia_live`, whose environment there is ITensorMPS
0.3 while the repository uses 0.4.2. Every repro ran as

```bash
<scratch>/d22run.sh night <script>
```

which runs the script on d22 against `<d22-tree>` (the frozen `6541732e`)
with `MKL_NUM_THREADS=OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=1`, its `src`
first on the path, a 6 to 8 GB cap and a 420 s limit. The scripts and
outputs below are those the agents returned, verbatim except that the
scratch, repository and d22 paths are written `<scratch>`, `<repo>`,
`<d22-tree>` and `<d22-run>`.

## Findings

### 1. On itensor_version="python" a non-Hermitian gs_energy(), nhdmrg() and get_excited_states(n=1) inside a conserved sector return the global ground state: -2.1714-0.8510j with <N>=3 for Nf=2 against the exact -2.0484 of the sector, 0.86 off, with a certificate of 2.8e-15 and no warning.

`bug` &middot; severity **HIGH** &middot; CONFIRMED, NARROWED &middot; lens `nh-eigensolver` &middot; cluster `nh-1`

**Status**: FIXED in `add2e941`, NUMBERS CHANGE. The `"python"` NH-DMRG sweep holds a sector by grading: the pair starts graded, both local Krylov solves are masked to the allowed charge blocks, the shared isometry is diagonalized block by block and every new link is labelled, as the QN indices of v3 do; a pair outside the sector is a redrawn attempt. On the 6-site non-reciprocal chain at Nf=2 the energy went from -2.1714491-0.85097105j (0.86 off, <N>=3) to -2.04840686 (2.5e-15 off), on the PT XX chain at 2Sz=4 from -1.39612641-0.20120744j to -0.84955571, and the generalized problem from -2.09714826-0.91078299j to -1.9589077-0.04836283j; a conjugate-pair sector level at 10 sites, Nf=4, is certified in 1 to 2 s. Pinned by `tests/test_audit_2026_12_06_nh.py`.

**Where**: src/dmrgpy/pyitensor/chain.py:1070-1087 (Chain.nhdmrg, no charge penalty; nhdmrg_generalized at 1089-1114 has the same shape), src/dmrgpy/pyitensor/sector.py:34-36 (penalty "used by gs_energy/excited_states only"), src/dmrgpy/nhlevels.py:70 and 322 (the imaginary-time route is not available in a sector, so the call goes to NH-DMRG), src/dmrgpy/excited.py:162 (n==1 short circuit to gs_energy)

Expected: the level of smallest real part inside the sector, as v3 (QN indices) and ED restricted to the sector give. What happens: on "python" the sector is held only by a charge penalty that the Hermitian variational solves add. Chain.nhdmrg builds the MPOs of H and H^dagger without it and starts from a state of the sector. The dense SVDs leak about 1e-16 into the other sectors and the NH-DMRG sweep amplifies the leak toward the lower level, exactly the mechanism sector.py describes for a variational solve. The pair that comes back is an exact eigenpair of H in another sector, so the two-sided certificate passes at 1e-15 and nothing warns. Measured on two chains, three seeds each, all identical: non-reciprocal fermion chain of 6 sites at Nf=2, gs_energy() = -2.1714491-0.85097105j with <N> = 3.000000 (exact in the sector -2.04840686, |E-ED| = 0.86); PT-symmetric XX chain of 6 sites at Sz=4 (2*Sz units), gs_energy() = -1.39612641-0.20120744j with <2Sz> = 0.000000 (exact -0.84955571, 0.58 off). v3 gives the sector level to 1.6e-15 and 4.8e-16. The same chain answers two questions differently: get_excited(n=1)[0] is the global level (the n==1 short circuit calls gs_energy), and get_excited(n=2)[0] is the sector level -2.048407 (the Arnoldi route with _sector_constraint). nhdmrg() called directly returns the global level too, and every reader of wf0 afterwards (vev, NH-KPM, CVM, EX) measures a state of the wrong sector. Why the tests pass through it: test_conserved_sector uses the PT chain at Sz=0, where the sector holds the global lowest level, and asks n=2; test_python_sector_above_lower_sectors_is_refused_or_right asks n=2 too, the route that got the constraint in 0477e9b1. No test asks for the non-Hermitian ground state (n=1, gs_energy, nhdmrg) of a "python" chain in a sector that does not hold the global level. This breaks the tier rule that v3 and "python" give the same results.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nh-eigensolver/repro_sector.py
```

```python
# A non-Hermitian ground state inside a conserved sector that does not hold the global one:
# "python" (charge penalty only on the Hermitian solves) against v3 (QN indices) and ED restricted to the sector.
import warnings, io, contextlib
import numpy as np
from dmrgpy import fermionchain, spinchain

def setv(c, version):
    if version == "python": c.setup_python()
    elif version == 3: c.setup_cpp(version=3)
    else: c.mode = "ED"

def nonreciprocal(version, sector):
    n = 6
    fc = fermionchain.Fermionic_Chain(n); setv(fc, version)
    h = 0
    for i in range(n - 1):
        h = h + 1.0 * fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * 0.7 * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.set_conserved_sector(**sector)
    fc.maxm = 64; fc.nsweeps = 12
    fc.set_hamiltonian(h)
    return fc, sum(fc.N)

def pt_xx(version, sector):
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"] * n); setv(sc, version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * 0.3 * (-1)**i * sc.Sz[i]
    sc.set_conserved_sector(**sector)
    sc.maxm = 64; sc.nsweeps = 12
    sc.set_hamiltonian(h)
    return sc, 2 * sum(sc.Sz)

for label, make, sector, qname in (("non-reciprocal fermion chain, 6 sites", nonreciprocal, dict(Nf=2), "<N>"),
                                   ("PT-symmetric XX chain, 6 sites", pt_xx, dict(Sz=4), "<2 Sz>")):
    ed, q = make("ED", sector)
    ref = ed.get_excited(mode="ED", n=2)
    print("%s, sector %s.  ED restricted to the sector: %s" % (label, sector, np.array2string(ref, precision=8)))
    for version in ("python", 3):
        for seed in (0, 1, 2):
            np.random.seed(seed)
            out = []
            with warnings.catch_warnings(record=True) as rec, contextlib.redirect_stdout(io.StringIO()) as buf:
                warnings.simplefilter("always")
                ch, q = make(version, sector)
                e = ch.gs_energy()
                wf = ch.get_gs()
                charge = (wf.aMb(q, wf) / wf.dot(wf)).real
                resid = ch._nh_last_residual[0]
                ch2, _ = make(version, sector)
                e1 = ch2.get_excited(n=1)[0]
                ch3, _ = make(version, sector)
                e2 = ch3.get_excited(n=2)[0]
                ch4, _ = make(version, sector)
                e3 = ch4.nhdmrg()[0]
            printed = len([l for l in buf.getvalue().splitlines() if l.strip()])
            print("  %-6s seed %d  gs_energy() = %s  |E - ED| = %.2e  %s = %.6f  certificate %.1e  warnings %d, printed lines %d"
                  % (version, seed, np.array2string(np.asarray(e), precision=8), abs(e - ref[0]), qname, charge, resid, len(rec), printed))
            print("                  get_excited(n=1)[0] = %s   get_excited(n=2)[0] = %s   nhdmrg()[0] = %s"
                  % (np.array2string(np.asarray(e1), precision=6), np.array2string(np.asarray(e2), precision=6),
                     np.array2string(np.asarray(e3), precision=6)))
```

Observed:

```
non-reciprocal fermion chain, 6 sites, sector {'Nf': 2}.  ED restricted to the sector: [-2.04840686+1.55431223e-15j -1.30555958-6.67452683e-01j]
  python seed 0  gs_energy() = -2.1714491-0.85097105j  |E - ED| = 8.60e-01  <N> = 3.000000  certificate 2.8e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.171449-0.850971j   get_excited(n=2)[0] = -2.048407-1.804112e-15j   nhdmrg()[0] = -2.171449-0.850971j
  python seed 1  gs_energy() = -2.1714491-0.85097105j  |E - ED| = 8.60e-01  <N> = 3.000000  certificate 2.8e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.171449-0.850971j   get_excited(n=2)[0] = -2.048407-1.804112e-15j   nhdmrg()[0] = -2.171449-0.850971j
  python seed 2  gs_energy() = -2.1714491-0.85097105j  |E - ED| = 8.60e-01  <N> = 3.000000  certificate 2.8e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.171449-0.850971j   get_excited(n=2)[0] = -2.048407-1.804112e-15j   nhdmrg()[0] = -2.171449-0.850971j
  3      seed 0  gs_energy() = -2.04840686+1.86686858e-16j  |E - ED| = 1.63e-15  <N> = 2.000000  certificate 1.6e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.048407+1.866869e-16j   get_excited(n=2)[0] = -2.048407-4.43005e-15j   nhdmrg()[0] = -2.048407-2.762122e-16j
  3      seed 1  gs_energy() = -2.04840686+1.86686858e-16j  |E - ED| = 1.63e-15  <N> = 2.000000  certificate 1.6e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.048407+1.866869e-16j   get_excited(n=2)[0] = -2.048407-4.43005e-15j   nhdmrg()[0] = -2.048407-2.762122e-16j
  3      seed 2  gs_energy() = -2.04840686+1.86686858e-16j  |E - ED| = 1.63e-15  <N> = 2.000000  certificate 1.6e-15  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -2.048407+1.866869e-16j   get_excited(n=2)[0] = -2.048407-4.43005e-15j   nhdmrg()[0] = -2.048407-2.762122e-16j
PT-symmetric XX chain, 6 sites, sector {'Sz': 4}.  ED restricted to the sector: [-0.84955571-1.98200949e-16j -0.5465707 -4.39303308e-17j]
  python seed 0  gs_energy() = -1.39612641-0.20120744j  |E - ED| = 5.82e-01  <2 Sz> = 0.000000  certificate 9.4e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -1.396126-0.201207j   get_excited(n=2)[0] = -0.849556-1.110223e-16j   nhdmrg()[0] = -1.396126-0.201207j
  python seed 1  gs_energy() = -1.39612641-0.20120744j  |E - ED| = 5.82e-01  <2 Sz> = 0.000000  certificate 9.4e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -1.396126-0.201207j   get_excited(n=2)[0] = -0.849556-1.110223e-16j   nhdmrg()[0] = -1.396126-0.201207j
  python seed 2  gs_energy() = -1.39612641-0.20120744j  |E - ED| = 5.82e-01  <2 Sz> = 0.000000  certificate 9.4e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -1.396126-0.201207j   get_excited(n=2)[0] = -0.849556-1.110223e-16j   nhdmrg()[0] = -1.396126-0.201207j
  3      seed 0  gs_energy() = -0.84955571-1.50751383e-17j  |E - ED| = 4.80e-16  <2 Sz> = 4.000000  certificate 3.6e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -0.849556-1.507514e-17j   get_excited(n=2)[0] = -0.849556-3.243933e-16j   nhdmrg()[0] = -0.849556+5.173484e-17j
  3      seed 1  gs_energy() = -0.84955571-1.50751383e-17j  |E - ED| = 4.80e-16  <2 Sz> = 4.000000  certificate 3.6e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -0.849556-1.507514e-17j   get_excited(n=2)[0] = -0.849556-3.243933e-16j   nhdmrg()[0] = -0.849556+5.173484e-17j
  3      seed 2  gs_energy() = -0.84955571-1.50751383e-17j  |E - ED| = 4.80e-16  <2 Sz> = 4.000000  certificate 3.6e-16  warnings 0, printed lines 0
                  get_excited(n=1)[0] = -0.849556-1.507514e-17j   get_excited(n=2)[0] = -0.849556-3.243933e-16j   nhdmrg()[0] = -0.849556+5.173484e-17j
```

**Reviewer (CONFIRMED, NARROWED)**: On itensor_version="python", a non-Hermitian ground-state solve inside a conserved sector that does not hold the level of globally smallest real part returns an eigenpair of another sector. The routes are gs_energy() (with nh_gs_method "imaginary_time" and "nhdmrg" alike, since nhlevels.available() is False in a sector and the call goes to NH-DMRG), nhdmrg(), get_excited_states(n=1) (the n==1 short circuit of excited.py calls gs_energy) and gs_energy_generalized() with a non-Hermitian H. pyitensor Chain.nhdmrg and Chain.nhdmrg_generalized build H and H^dagger without the charge penalty and never call _check_in_sector. Measured against a numpy anchor that does not use dmrgpy (dense matrices by hand, one block per charge, scipy.linalg.eigvals): non-reciprocal fermion chain, 6 sites, Nf=2, returns -2.1714491-0.85097105j with <N>=3.000000 for an exact -2.04840686 (0.86 off, certificate 3e-15 to 6e-15, four independent start states, library defaults included); PT-symmetric XX chain, 6 sites, 2Sz=4, returns -1.39612641-0.20120744j with <2Sz>=0 for an exact -0.84955571 (0.58 off); 10 sites at Nf=3 returns the Nf=5 level -3.76412854+1.39280914j for an exact -3.31747657 (1.46 off, certificate 1.4e-6, below tol=1e-4, no warning); 10 sites at Nf=4 and 12 sites at Nf=5 return the Nf=5 and Nf=6 levels with certificates 1.4e-6 and 2.9e-6. The generalized problem with A = 1 + 0.2 N_0 at 6 sites, Nf=2, returns the Nf=3 value -2.09714826-0.91078299j for an exact -1.9589077-0.04836283j (0.87 off, <N>=3). v3 gives the sector level in the same calls (1.6e-15 and 4.8e-16 at 6 sites, 3.6e-14 at 10 sites Nf=3, 2.9e-16 on the generalized problem). The state is out of the sector after one sweep at 6 sites and after two sweeps at 10 and 12 sites, and more sweeps change nothing. When the bond dimension does not truncate the certificate passes and nothing warns. At maxm=16 on 10 and 12 sites the residual warning prints (3.3e-3 and 6.9e-3), but it names nsweeps, maxm and krylovdim and not the sector, and the state is still the other sector's. In the sector that holds the global level the answer is right (Nf=3 at 6 sites, 1.3e-15). get_excited(n=2)[0] on the same chain takes the Arnoldi route with the sector constraint and returns the sector level, so n=1 and n=2 answer differently. vev() after gs_energy() measures the wrong-sector state (vev(N)=3.000000, vev(2Sz)=0.000000).

I could not refute it. The hunter's script reproduces digit for digit on d22 against the frozen tree at 6541732e.

Attacks tried, and what happened to each.

Documented or intended: no. The rule file .claude/rules/non-hermitian.md says the imaginary-time route runs "without a sector" and that every other case goes to gs_energy_nhdmrg, so the path into NH-DMRG in a sector is deliberate and is expected to work. ROADMAP marks nh.dmrg, generalized.non_hermitian and sector as supported on "python" with no exclusion of the combination. docs/nh_eigensolver_plan.md says "a conserved sector refuses on MPS" only for the block Davidson solver, and its open choice 5 is the biorthogonal overlap penalty for excited states, a different thing. Nothing in docs/known_issue_*.md, in the Left open sections or in KNOWN_DISAGREEMENTS covers it. pyitensor/sector.py states that the penalty is "used by gs_energy/excited_states only" because "nothing outside the variational solves" amplifies dust; NH-DMRG is an eigen-solve that does amplify it, and commit 0477e9b1 already treated the same leak as a bug on the Arnoldi route for n>=2.

Anchor: the hunter's reference was dmrgpy's own ED restricted to the sector. I rebuilt both Hamiltonians by hand in numpy (Jordan-Wigner matrices, spin matrices), split them by charge and diagonalized each block with scipy. The sector values and the levels the "python" backend returns agree with the blocks to 8 digits: the returned pair is the lowest level of N=3 (fermions) and of 2Sz=0 (XX chain), so it is an exact eigenpair of another sector and the two-sided certificate cannot see it.

Probe: the three "seeds" of the hunter are not independent. In a sector the start is sector_mps(seed=self._sector_draws), drawn from RandomState(9876+draw), so np.random.seed does not reach it and the three rows are one deterministic run. I set the draw counter to 0, 7, 23 and 101 on both chains: all eight runs return the same wrong level. Sweeps were pinned; I also ran the library defaults (nsweeps=15, maxm=30) with the same result, and a sweep scan from 1 to 20 sweeps.

Size: at 6 sites the sectors have 15 and 6 states, fewer than krylovdim=20, so I suspected an artifact of a local Krylov space that runs out of in-sector directions. This does not hold: at 10 sites (sectors of 120 and 210 states) and 12 sites (792 states) the solve leaves the sector within two sweeps, with and without truncation.

Sub-claims: nhdmrg_generalized was read by the hunter and not run. I ran it and it is confirmed (0.87 off, <N>=3, v3 right to 2.9e-16). The control sector that holds the global level is right on "python".

Mechanism: the start state is in the sector to rounding (<(Q-q)^2> between 4e-17 and 8e-16) and H conserves the charge, so the dust comes from rounding and the eigen-solve amplifies it. I did not separate the dense SVD from the rounding of the local Krylov-Schur itself.

Struck by the reviewer:

- "three seeds each, all identical": np.random.seed does not seed the start of a sector solve (sector_mps takes the session's draw counter), so the three rows were one deterministic run. The claim itself survives on four independent draws per chain that I ran.
- The attribution of the leak to the dense SVDs, amplified sweep after sweep "exactly" as sector.py describes for a variational solve: not measured. The state is fully in the other sector after one sweep at 6 sites and after two sweeps at 10 and 12 sites; the source of the rounding dust (SVD or the local Krylov-Schur) was not isolated.
- "every reader of wf0 afterwards (vev, NH-KPM, CVM, EX) measures a state of the wrong sector": only vev was measured (by me, vev(N)=3.000000 and vev(2Sz)=0.000000). NH-KPM, CVM and EX follow by reading and were not run.
- "no warning" as a general statement: it holds when maxm does not truncate (certificate 1e-15 at 6 sites, 1.4e-6 to 2.9e-6 at 10 and 12 sites). At maxm=16 on 10 and 12 sites the residual warning of nhdmrg prints (3.3e-3, 6.9e-3), although it does not name the sector.
- From the suggested fix: "the eigenpairs of the sector do not move" under the penalty is true in exact arithmetic only. Measured with the penalty in place: certificate 2e-5 to 9e-5 at 6 sites Nf=1, and no certified pair in 25 attempts at 10 sites Nf=4 where v3 certifies 1.2e-6.

**Suggested fix** (hunter): Give the "python" NH-DMRG the same protection the Hermitian solves have. In pyitensor Chain.nhdmrg and nhdmrg_generalized, when self.sector is set, add the charge penalty MPO lambda*sum_k (Q_k-q_k)^2 to both H and H^dagger. The penalty is Hermitian and exactly zero in the sector, so the eigenpairs of the sector do not move and every other sector is lifted by lambda. The reported energy stays the biorthogonal value under the unpenalized H. As a guard on every route, measure the charge variance of the returned right state and raise when it is above 1/2, as rayleigh_ritz does with its constraint. Until the penalty is in, the dispatch could send n=1 on "python" in a sector to the Arnoldi route with _sector_constraint, which returned the right level here. This changes returned numbers: every non-Hermitian ground state of a "python" chain in a sector that does not hold the global lowest level, and everything measured on it. I did not run the fix.

**Reviewer on the fix**: I agree with the direction and disagree that the penalty alone closes it. I ran the suggested fix as a monkeypatch of the session method (penalty on H and on H^dagger), and the stopgap, at 6 and 10 sites.

What the penalty does well: the state comes back to the sector in every case. At 6 sites it gives the sector level to 1e-15 in three sectors (Nf=2, Nf=4, 2Sz=4), and at 10 sites Nf=3 to 5.7e-8 with a certificate of 2.7e-7, the same as v3, at maxm=64 and maxm=16.

Three things the fix as written misses.

1. The default strength is wrong on this route. `_penalty_mpo()` takes its default from `self._h_terms`, the Hamiltonian last sent with the session's set_hamiltonian. The NH route passes its terms straight to `Chain.nhdmrg` and never sends H, so the strength was 1.000 in my runs (printed), not the sum of the coefficients that sector.py asks for. With a strength of 1 a sector one unit away whose level lies more than 1 below stays the minimum of H + penalty. The fix has to build the penalty at `sectortk.terms_scale(terms_h)`, or at the user's `set_sector_penalty` value.

2. The penalty degrades the solve where the sector level is a conjugate pair. At 10 sites, Nf=4, maxm=64 the penalized NH-DMRG did not certify once in 25 attempts (five strengths, five tries each): certificates 2.5e-3 (strength 1), 1.1e-3 (2), 8.6e-2 (4), 1.7e-1 (8), 8.0e-3 (20), energies 4e-7 to 5.5e-2 off, with the residual warning. v3 certifies the same pair at 1.2e-6. The unpenalized "python" NH-DMRG handles a conjugate pair fine on the same chain (the Nf=5 pair, certificate 1.4e-6 in one try), so the loss comes with the penalty. This is the behaviour excited.py's `_sector_constraint` docstring already records for the Arnoldi route ("a penalty lambda*(Q-q)^2 in the operator of the search stretched its spectrum and the search stalled"). At 6 sites Nf=1 the certificate with the penalty is 1.9e-5 to 8.8e-5, just under tol=1e-4. So "the eigenpairs of the sector do not move" holds in exact arithmetic only.

3. The stopgap is right or refuses, and it refuses often. `get_excited_states(n=2)` at 10 sites gives the Nf=4 level to 7e-9 in 13.5 s, and raises RuntimeError at Nf=3 after 24 s ("found 0 states of the sector"). A loud refusal is acceptable, but it is not v3's answer.

What I would do instead, in this order. First the guard, since it is cheap and it alone removes the silent wrong number: after `_nhdmrg` and `_nhdmrg_generalized` in pyitensor/chain.py call the existing `_check_in_sector` on psir and on psil (it raises above <(Q-q)^2> = 1e-6, the same check the Hermitian solves run), and let dmrgpy's nhdmrg retry loop treat that RuntimeError as it treats any failed attempt. Second, the penalty at `terms_scale(terms_h)` as the first attempt, with the energy reported under the unpenalized H. Third, when the penalized pair fails the certificate, fall back to the Arnoldi route with `_sector_constraint` and warn naming the switch (the package rule "an input out of reach falls back and says so"); between them the two routes covered both 10-site cases I ran (the penalty certifies Nf=3, the Arnoldi route gives Nf=4). When both fail, raise naming itensor_version=3. `nhdmrg_generalized` needs the same guard and penalty; I measured the defect there (0.87 off) but did not run a fix on it. The regression test should ask n=1, gs_energy(), nhdmrg() and gs_energy_generalized() in a sector that does not hold the global level, on at least 6 and 10 sites, and vary the start through the session's draw counter, since np.random.seed does not reach it. Numbers change, as the hunter says: every non-Hermitian ground state of a "python" chain in such a sector, and what is measured on it; this needs an entry in docs/numerical_changes.md. The strength of the penalty and the fall-back order are a design choice for the author, and whether a penalty-free route (a projection in the local solve) is worth it is a harder question that I did not study.

Other defects the reviewer met:

- The default strength of the "python" charge penalty follows the Hamiltonian last sent to the session (`Chain._penalty_mpo` reads `self._h_terms`), not the operator being minimized. Evidence, from a patched route only: on a chain whose H was set on the dmrgpy side and never sent to the session, `_penalty_strength` came out 1.000 for a 10-site Hamiltonian whose coefficients sum to about 30 (probe_d, section 3, "strength used 1.000"). On the unpatched code I did not find a public route that reaches this, since the Hermitian solves send H first, so this is a lead and not a finding. It is worth one check of the callers of `_penalized` that minimize an operator other than the session's H (band edges of another operator, `gs_energy_generalized`'s shifted operator) before the penalty is reused for NH-DMRG.
- Not new, recorded for the fix only: v3's NH-DMRG in a sector stalls with a warning where the sector level is a complex-conjugate pair. At 12 sites, Nf=5, maxm=64, nsweeps=12 it returned -4.3776561+0.70831525j for an exact -4.3881164-0.92994289j (and its conjugate), certificate 0.14, after 81 s; at 10 sites Nf=4 with maxm=16 the certificate was 8.5e-2. It is warned and it is the known open lead on levels tied in real part (CLAUDE.md, Left open), so v3 cannot serve as the reference for a "python" fix on those rows; the numpy blocks are the reference there.

### 2. get_kondo_cloud ignores the chain's Gaussian basis and measures S_d.S_i of the rotated orbitals: on a 6-site Anderson lead (ED) Sigma(1)=0.0016 against 0.351 in the site basis and xi_0.9=1 against 5, while its sum-rule warning cannot fire

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `gaussian` &middot; cluster `gaussian-1`

**Status**: FIXED in `37d3befe`, NUMBERS CHANGE. `get_kondo_cloud` measures `fc.channels` and `lead=` as original orbitals through `kondoscreening.original_orbitals`, as `get_kondo_screening` does. On `kondocloud.anderson_lead(6, ed=-0.5, U=1, Gamma=0.5, chain="interleaved")` in its U=0 Gaussian basis, Sigma went from [1, 0.0016, 0.0008, 3e-5, 2e-5, 0] to [1, 0.351, 0.358, 0.148, 0.149, 0] and xi_0.9 from 1 to 5, equal to the site basis; on `wilsonchain.anderson_chain(5, basis="gaussian")` Sigma(1) went from 0.039 to 0.656. DMRG on v3 and `"python"` agree with the site-basis ED cloud to 1e-5. Pinned by `tests/test_audit_2026_12_06_gaussian.py` (13 of its 15 tests fail on the old code).

**Where**: src/dmrgpy/kondocloud.py:158-195 (kondo_cloud: lead from fc.channels, vev of _dot(self,imp,i) with no gaussian_basis check); contrast src/dmrgpy/kondoscreening.py:72-79, which rotates; src/dmrgpy/fermionchain.py:53-74 (set_gaussian_basis); src/dmrgpy/wilsonchain.py:331-337

Expected: on a chain set in a Gaussian basis (set_gaussian_basis, or anderson_chain(basis="gaussian")), get_kondo_cloud should give the cloud of the original lead orbitals, as get_kondo_screening does, or it should refuse. What happens: kondo_cloud reads fc.channels and builds S_d.S_i on those site indices directly. In the rotated chain these are the rotated orbitals f_r, not the lead sites. So Sigma(x) and xi_a describe the Gaussian-basis orbitals and come back as plausible numbers with no warning. Measured on ED with kondocloud.anderson_lead(6, chain="interleaved"), the cloud's own model: the energies agree to 5e-15, and get_kondo_screening's M_n agrees exactly. The cloud does not agree. Sigma is [1, 0.351, 0.358, 0.148, 0.149, 0] in the site basis and [1, 0.0016, 0.0008, 3e-5, 2e-5, 0] in the Gaussian basis. xi_0.9 is 5 against 1, and max|dSigma| is 0.357. connected=True goes through correlator.sweep_vevs and fails in the same way. On wilsonchain.anderson_chain(5, basis="gaussian") the same holds: Sigma(1) is 0.039 against 0.656, xi is 1 against 5, and max|dSigma| is 0.661. Why it survives: the built-in guard is the sum rule Sigma(L-1)=0. Sigma(L-1) is built from sum_i S_d.S_i over the whole lead, and a spin-conserving unitary rotation of the lead leaves that total unchanged. So sum_rule is 1e-16 on both chains and the warning never fires. The tests cover get_kondo_screening only (tests/test_gaussian_basis_anderson.py). The guide and the anderson_chain docstring name only get_kondo_screening as rotated. There is no test of get_kondo_cloud on a chain with gaussian_basis set.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/gaussian/p1b_lead.py
```

```python
# Kondo cloud of the real-space Anderson lead (its home model), site basis
# against the same chain set in a Gaussian basis of the lead, ED, L=6.
import warnings
import numpy as np
from dmrgpy import kondocloud
L, Gamma, t = 6, 0.5, 1.0
site = kondocloud.anderson_lead(L, ed=-0.5, U=1.0, Gamma=Gamma, chain="interleaved")
gauss = kondocloud.anderson_lead(L, ed=-0.5, U=1.0, Gamma=Gamma, chain="interleaved")
h = -t*(np.eye(L, k=1)+np.eye(L, k=-1))
h[0, 1] = h[1, 0] = -np.sqrt(Gamma*t)
gauss.set_gaussian_basis(gauss.get_gaussian_basis(h=h, nf=L, fixed=[0]), gauss.hamiltonian)
print("E0 site, gauss:", site.gs_energy(mode="ED"), gauss.gs_energy(mode="ED"))
np.set_printoptions(precision=5, suppress=True)
for conn in (False, True):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        a = site.get_kondo_cloud(mode="ED", connected=conn)
        b = gauss.get_kondo_cloud(mode="ED", connected=conn)
    print("connected=%s warnings=%s" % (conn, [str(x.message)[:70] for x in w]))
    print("  SdSi site :", a["SdSi"]); print("  SdSi gauss:", b["SdSi"])
    print("  Sigma site :", a["Sigma"]); print("  Sigma gauss:", b["Sigma"])
    print("  sum_rule site, gauss: %.2e %.2e   xi site, gauss: %s %s"
          % (a["sum_rule"], b["sum_rule"], a["xi"], b["xi"]))
    print("  max |dSigma| = %.4f" % np.max(np.abs(a["Sigma"]-b["Sigma"])))
sc_a = site.get_kondo_screening(mode="ED"); sc_b = gauss.get_kondo_screening(mode="ED")
print("screening M_n site :", sc_a["M_n"]); print("screening M_n gauss:", sc_b["M_n"])
```

Observed:

```
E0 site, gauss: -6.769383674713932 -6.769383674713937
connected=False warnings=[]
  SdSi site : [-0.30018  0.00346 -0.09724  0.0005  -0.0689 ]
  SdSi gauss: [-0.46159 -0.00037 -0.00037 -0.00001 -0.00001]
  Sigma site : [1.      0.35075 0.35824 0.14793 0.14902 0.     ]
  Sigma gauss: [ 1.       0.00164  0.00084  0.00003  0.00002 -0.     ]
  sum_rule site, gauss: 0.00e+00 -2.22e-16   xi site, gauss: 5 1
  max |dSigma| = 0.3574
connected=True warnings=[]
  SdSi site : [-0.10006  0.00115 -0.03241  0.00017 -0.02297]
  SdSi gauss: [-0.15386 -0.00012 -0.00012 -0.      -0.     ]
  Sigma site : [1.      0.35075 0.35824 0.14793 0.14902 0.     ]
  Sigma gauss: [1.      0.00164 0.00084 0.00003 0.00002 0.     ]
  sum_rule site, gauss: 0.00e+00 5.55e-16   xi site, gauss: 5 1
  max |dSigma| = 0.3574
screening M_n site : [-0.40024  0.00461 -0.12965  0.00067 -0.09186]
screening M_n gauss: [-0.40024  0.00461 -0.12965  0.00067 -0.09186]

(second repro, <scratch>/hunt/gaussian/p1_cloud.py, wilsonchain.anderson_chain(5, ed=-0.5, U=1.0, tD=0.3, Lambda=3.0) with basis="site" against basis="gaussian", ED:)
E0 site, gauss: -2.4275631258785557 -2.4275631258785557
warnings: []
SdSi site : [-0.20874  0.01679 -0.17947  0.00995 -0.24501]
SdSi gauss: [-0.58283 -0.00974 -0.00974 -0.00209 -0.00209]
Sigma site : [1.      0.65582 0.6835  0.38759 0.40399 0.     ]
Sigma gauss: [ 1.       0.039    0.02294  0.00688  0.00344 -0.     ]
sum_rule site, gauss: 2.220446049250313e-16 -4.440892098500626e-16
xi site, gauss: 5 1
max |dSigma|: 0.6605669821893233
screening M_n site : [-0.27832  0.02238 -0.23929  0.01326 -0.32669]
screening M_n gauss: [-0.27832  0.02238 -0.23929  0.01326 -0.32669]
```

**Reviewer (CONFIRMED)**: get_kondo_cloud (src/dmrgpy/kondocloud.py:137-195) ignores the chain's gaussian_basis. It reads fc.channels and measures S_d.S_i (or Sz_d Sz_i, connected=True) on those indices as they are. On a chain set with set_gaussian_basis, or built by wilsonchain.anderson_chain(basis="gaussian"), those indices are the rotated orbitals, not the lead or Wilson sites. So SdSi, Sigma(x) and xi_a are those of the rotated orbitals. They come back as plausible numbers with no warning. get_kondo_screening on the same chain rotates and gives the site-basis numbers. Measured on ED with kondocloud.anderson_lead(6, ed=-0.5, U=1, Gamma=0.5, chain="interleaved"), with and without the Gaussian basis of its U=0 lead: E0 agrees to 1e-15, and the screening M_n agree to all printed digits. Sigma is [1, 0.351, 0.358, 0.148, 0.149, 0] in the site basis and [1, 0.0016, 0.0008, 3e-5, 2e-5, 0] in the Gaussian basis. xi_0.9 is 5 against 1, and max|dSigma| = 0.357 for both connected=False and connected=True. "python" DMRG (nsweeps=20, maxm=64) gives the same numbers, with sweep_vevs answering on both chains. On wilsonchain.anderson_chain(5, ed=-0.5, U=1, tD=0.3, Lambda=3) on ED, Sigma(1) is 0.039 against 0.656 and xi is 1 against 5. The built-in guard, the sum rule Sigma(L-1)=0, cannot catch this. The total sum_i S_d.S_i is invariant under a spin-conserving rotation of the lead, so sum_rule is about 1e-16 on both chains and the warning never fires. No test runs get_kondo_cloud on a chain with gaussian_basis set.

I reproduced the hunter's anderson_lead script on d22 against the frozen 6541732e tree (ED). The output matches the hunter's to every printed digit.

The anchor is independent of any backend comparison. I appended a measurement of gauss.vev(basis.rotate(_dot(gauss, 0, i))) on the Gaussian chain. It reproduces the site-basis SdSi to 4.4e-16. So the site-basis cloud is the right number for the original lead, and the unrotated Gaussian-chain number is that of the rotated orbitals.

The probe is not at fault. ED is exact at L=6, and the "python" runs pin nsweeps=20 and maxm=64. On "python", two runs with restart() in between reproduce the ED Sigma to 1e-5 on both chains, with connected=True and connected=False alike.

Attack on "intended or documented":
- kondocloud.py, tests/test_kondo_cloud.py and docs/guide/kondo.md never mention the Gaussian basis for the cloud.
- set_gaussian_basis's docstring, the guide paragraph on basis="gaussian" (kondo.md:437-447) and ROADMAP's gaussian.basis row all say that get_kondo_screening measures the original orbitals through the rotation. None of them says what the cloud does.
- The anderson_lead docstring says the stored layout is read by get_kondo_cloud and get_kondo_screening alike.
- The one partial mention is in wilsonchain.anderson_chain's docstring (wilsonchain.py:281-283): "fc.channels still lists the Wilson sites, which are now rotated orbitals, and get_kondo_screening measures the original ones through the basis". A careful reader of that docstring could infer the cloud's behaviour on the Wilson-chain path. Nothing documents it on the anderson_lead + set_gaussian_basis path, which is the cloud's home model (the real-space cloud of arXiv:0906.2933). The Wilson-chain cloud is a cloud over energy shells, not the paper's real-space one, so the anderson_lead case is the one that carries the severity.
- The finding is not in any known_issue, Left open or ROADMAP entry.

Sub-claim, reworded: "connected=True goes through correlator.sweep_vevs" holds only on "python". On ED, sweep_vevs returns None and the per-term vev loop answers. The defect is the same on both routes, so this is a rewording and not a strike.

Size: re-measured, unchanged. On ED, max|dSigma| is 0.357 on anderson_lead and 0.66 on the Wilson chain, and xi is 5 against 1 on both. I ran the Wilson-chain case myself in probe2.py: Sigma gauss is [1, 0.039, 0.02294, 0.00688, 0.00344, 0], against [1, 0.65582, 0.6835, 0.38759, 0.40399, 0] in the site basis.

Scripts: <scratch>/review/gaussian-1/repro.py and <scratch>/review/gaussian-1/probe2.py

Struck by the reviewer:

- Reworded, not struck: 'connected=True goes through correlator.sweep_vevs and fails in the same way' holds on "python", where sweep_vevs answered on both chains. On ED the per-term vev loop answers and fails the same way.

**Suggested fix** (hunter): Do in kondo_cloud what kondo_screening already does. When getattr(self, "gaussian_basis", None) is set, require imp to be in basis.fixed and raise otherwise. Then measure basis.rotate(_dot(self, imp, i)) for i in lead, and basis.rotate of Sz[i] for the connected form. S_d is on the fixed impurity and S_i is a bilinear of the rotated lead, so every term has at most two ladder operators on rotated modes and rotate_terms accepts it. The fast correlator.sweep_vevs path does not apply to the rotated, long-range terms, so the rotated case should take the per-term vev loop. A test should compare get_kondo_cloud on anderson_lead(chain="interleaved") with and without set_gaussian_basis on ED. The fix changes the returned numbers only on chains that carry a gaussian_basis, which are wrong today.

**Reviewer on the fix**: I agree with the fix. I checked its core directly: on the Gaussian chain, vev(basis.rotate(_dot(imp, i))) gives the site-basis S_d.S_i to 4e-16. I would add four refinements.

1. Branch on gaussian_basis explicitly, before the correlator.sweep_vevs call. Do not rely on _pieces returning None for the rotated long-range terms. Without the rotation, sweep_vevs did answer on the Gaussian chain on "python".
2. Put the step "the impurity must be in basis.fixed, then rotate the bath operator" in one helper shared with kondoscreening.kondo_screening. Then a third consumer of fc.channels does not repeat or forget it.
3. Read a user-passed lead= on a Gaussian chain as original orbitals and rotate it, the same way bath= is handled in kondo_screening. In the connected form only Sz[i] needs rotating, since Sz[imp] sits on a fixed orbital. mu and nd are on the impurity and stay as they are.
4. The regression test must compare against the site-basis chain, for example anderson_lead(chain="interleaved") with and without set_gaussian_basis on ED, and on "python" for the sweep route. It must not rely on the sum rule, which this case shows is blind to the rotation by construction.

The wilsonchain.anderson_chain docstring line "fc.channels still lists the Wilson sites, which are now rotated orbitals" should then also say that get_kondo_cloud measures the original sites. The guide paragraph of kondo.md:437-447 should say the same.

The numbers change only on chains that carry a gaussian_basis, so they need a docs/numerical_changes.md entry.

### 3. The ED vev(op, wf=x) does not normalize x while v3 and "python" do, so on any unnormalized state it returns <x|op|x> instead of <x|op|x>/<x|x>. For x = Sx_1|gs> this is a factor 4 low (0.011970 against 0.047880), and gs_energy_fluctuation(wf=2|gs>) gives 13.52 on ED for an exact eigenstate, against 1e-11 on v3.

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `backend-parity` &middot; cluster `edstate-1`

**Status**: FIXED in `8f54d199`, NUMBERS CHANGE. `vev.multi_vev` and `EDchain.vev` read an explicit `wf=` as `groundstate.unit_copy(wf)` on every backend, and a zero state raises `ValueError` on ED, v3 and `"python"` (it was 0j, NaN and ZeroDivisionError). On the 6-site XXZ chain with x = Sx_1|gs>, ED <Sz0> went from 0.011970 to 0.047880, equal to v3 and `"python"`, and the fluctuation of 2|gs> from 13.52 to 2e-15. Pinned by `tests/test_audit_2026_12_06_edstate.py`.

**Where**: src/dmrgpy/edtk/edchain.py:241-272 (EDchain.vev, braket_wAw(wf,op,wi=wf0) with no division by <wf|wf>); src/dmrgpy/manybodychain.py:1020-1023 (the ED branch of vev); src/dmrgpy/manybodychain.py:1474-1477 (ED branch of gs_energy_fluctuation, which builds on it); compare src/dmrgpy/mpscpp3/chain_session.h:1450 (psi /= sqrt(innerC(psi,psi))), src/dmrgpy/pyitensor/chain.py:885-886 (psi * (1/nrm)), src/dmrgpy/edtk/dynamics.py:86-90 (the ED correlator takes the ray x/||x|| via unit_copy); docs/numerical_changes.md:2538; tests/test_gaussian_mps.py:221

Expected: vev(op, wf=x) is the same number on every backend. Both session backends divide by the norm before they measure: v3 at chain_session.h:1450 and "python" at pyitensor/chain.py:885. The package rule is that a state becomes the chain's normalized, and the ED correlator follows it for an explicit wf0= (edtk/dynamics.py:86-90, unit_copy). So ED disagrees with itself as well as with DMRG.

What happens: EDchain.vev returns braket_wAw(wf, op, wi=wf0), which is the raw <x|op|x>. Its docstring says "unnormalized as on DMRG", and the ledger entry of caad52c3 (numerical_changes.md:2538, "The 2026-11-21 explicit state of the ED vev") says the same. That premise is false. caad52c3 came with the Gaussian-state work, but the defect is the ED-vs-session parity of vev, not anything inside the Gaussian code.

Anchor: dense numpy on the same 6-site XXZ chain. For x = Sx_1|gs>, <x|x> = 0.25 and <Sz0>_x = 0.047880. v3 and "python" give exactly that. ED gives 0.011970, which is the anchor times <x|x>. The same factor reaches get_magnetization(wf=x), vev(H, wf=x) (-0.293 against -1.174), and gs_energy_fluctuation(wf=x) (0.536 against 0.6125). On wf=2|gs>, an exact eigenstate, ED reports a fluctuation of 13.52 (= 6|E0|), against 1.3e-11 on v3 and 7e-9 on "python".

The worst case is a user who never asked for ED. A v3 chain of 2 sites is routed to ED by mode.py, and there vev(Sz0, wf=x) returns 0.003748 against the anchor 0.014993. The same call on 3 or more sites returns the normalized value.

Why the tests pass: test_gaussian_mps.py::test_ed_vev_reads_an_explicit_state asserts <N> = 2 for a two-fermion Gaussian state. That holds only because the state has unit norm, so the test cannot see the defect. Every ED state from get_gs or get_excited_states is normalized, and the conformance vev probe passes no wf=. Also, this is not the known item at numerical_changes.md:1217: that one is ED vs DMRG normalization in non-Hermitian real-time evolution.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/backend-parity/f1_vev_wf.py
```

```python
# vev(op, wf=x) and gs_energy_fluctuation(wf=x) for a state x that is not
# normalized: ED against v3 and "python", anchored on dense numpy
# <x|op|x>/<x|x>; plus a 2-site v3 chain, which mode.py routes to ED.
import numpy as np, warnings
warnings.simplefilter("ignore")
from dmrgpy import spinchain
N=6
def chain(b,n=N):
    sc=spinchain.Spin_Chain([2]*n)
    if b=="ED": sc.mode="ED"
    elif b=="python": sc.setup_python()
    else: sc.setup_cpp(version=3)
    sc.maxm=40; sc.nsweeps=12
    h=0
    for i in range(n-1):
        h=h+sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h=h+0.3*(1+0.1*i)*sc.Sz[i]
    sc.set_hamiltonian(h); return sc
def anchor(n):
    ref=chain("ED",n); ed=ref.get_ED_obj()
    H=np.array(ed.get_operator(ref.hamiltonian).todense())
    e,v=np.linalg.eigh(H); g=v[:,0]
    Sx1=np.array(ed.get_operator(ref.Sx[1]).todense()); Sz0=np.array(ed.get_operator(ref.Sz[0]).todense())
    x=Sx1@g; nx=np.vdot(x,x).real
    return nx,(np.vdot(x,Sz0@x)/nx).real,(np.vdot(x,H@x)/nx).real,np.sqrt(abs((np.vdot(H@x,H@x)/nx).real-((np.vdot(x,H@x)/nx).real)**2)),e[0]
nx,sz,hx,fl,e0=anchor(N)
print("anchor N=6: <x|x>=%.4f  <Sz0>_x=%.6f  <H>_x=%.6f  dE_x=%.6f  E0=%.6f"%(nx,sz,hx,fl,e0))
for b in ("ED",3,"python"):
    sc=chain(b); gs=sc.get_gs()
    x=sc.applyoperator(sc.Sx[1],gs)
    print("%-6s vev(Sz0,wf=x)=%+.6f  vev(H,wf=x)=%+.6f  magnetization(wf=x)[z][0]=%+.6f  fluct(wf=x)=%.6f  vev(H,wf=2|gs>)=%+.6f  fluct(wf=2|gs>)=%.3e"%(
        b,sc.vev(sc.Sz[0],wf=x).real,sc.vev(sc.hamiltonian,wf=x).real,
        sc.get_magnetization(wf=x)[2][0],sc.gs_energy_fluctuation(wf=x),
        sc.vev(sc.hamiltonian,wf=gs*2.0).real,sc.gs_energy_fluctuation(wf=gs*2.0)))
nx,sz,hx,fl,e0=anchor(2)
print("anchor N=2: <x|x>=%.4f  <Sz0>_x=%.6f"%(nx,sz))
sc=chain(3,n=2); gs=sc.get_gs(); x=sc.applyoperator(sc.Sx[1],gs)
print("v3 chain of 2 sites (mode.py routes it to ED): vev(Sz0,wf=x)=%+.6f"%sc.vev(sc.Sz[0],wf=x).real)
```

Observed:

```
anchor N=6: <x|x>=0.2500  <Sz0>_x=0.047880  <H>_x=-1.173915  dE_x=0.612534  E0=-2.254120
ED     vev(Sz0,wf=x)=+0.011970  vev(H,wf=x)=-0.293479  magnetization(wf=x)[z][0]=+0.011970  fluct(wf=x)=0.536275  vev(H,wf=2|gs>)=-9.016479  fluct(wf=2|gs>)=1.352e+01
3      vev(Sz0,wf=x)=+0.047880  vev(H,wf=x)=-1.173915  magnetization(wf=x)[z][0]=+0.047880  fluct(wf=x)=0.612534  vev(H,wf=2|gs>)=-2.254120  fluct(wf=2|gs>)=1.290e-11
python vev(Sz0,wf=x)=+0.047880  vev(H,wf=x)=-1.173915  magnetization(wf=x)[z][0]=+0.047880  fluct(wf=x)=0.612534  vev(H,wf=2|gs>)=-2.254120  fluct(wf=2|gs>)=7.113e-09
anchor N=2: <x|x>=0.2500  <Sz0>_x=0.014993
ITensor v3's two-site DMRG can't handle a chain this short (n=2 < 3 sites), using default ED routines
ITensor v3's two-site DMRG can't handle a chain this short (n=2 < 3 sites), using default ED routines
v3 chain of 2 sites (mode.py routes it to ED): vev(Sz0,wf=x)=+0.003748
```

**Reviewer (CONFIRMED)**: At 6541732e, `EDchain.vev(op, wf=x)` at T=0 returns the raw `<x|op^npow|x>` and does not divide by `<x|x>` (src/dmrgpy/edtk/edchain.py:241-272, `algebra.braket_wAw(wf,op,wi=wf0)`). Every other backend normalizes an explicit `wf=`: v3 in `Chain::vev` (mpscpp3/chain_session.h, `psi /= sqrt(innerC(psi,psi).real())`), `"python"` in `pyitensor/chain.py:884-886` at 6541732e, and julia_live by reading (`mpsjulialive/vev.py:25-26`, `groundstate.unit_copy(wf)`). The ED correlator's explicit `wf0=` is normalized too (edtk/dynamics.py, `unit_copy`). So on `mode="ED"`, any explicit state that is not of unit norm gives a result off by exactly the factor `<x|x>`, with no warning. This reaches `vev`, `get_magnetization(wf=)` and `gs_energy_fluctuation(wf=)`. It also reaches a v3 chain of 2 sites, which `mode.py` routes to ED without being asked.

Measured values. On a 6-site XXZ chain with x = Sx_1|gs> and <x|x> = 0.25, ED gives `<Sz0>` = 0.011970 against the dense anchor 0.047880. On a 6-site interacting spinless fermion chain with x = Cdag_2|gs> and <x|x> = 0.4968, ED gives `<N0>` = 0.246730 against the anchor 0.496613. On wf = 2|gs>, an exact eigenstate, ED gives `gs_energy_fluctuation` = 6|E0| (13.52 for spins, 17.70 for fermions), against 1e-11 on v3 and 3e-9 to 5e-8 on `"python"`. On a 2-site v3 chain routed to ED, the result is 0.003748 against 0.014993.

The defect came in with caad52c3 ("Read an explicit state in the ED vev instead of the ground state"), which lies inside the hunted range 3f73780..6541732e. Its docstring and its ledger entry (docs/numerical_changes.md, "The 2026-11-21 explicit state of the ED vev") call the result "unnormalized, as on DMRG", but no DMRG backend is unnormalized. caad52c3 therefore reopens, for the new `wf=` route, the rule set by finding 1 of the 2026-09-25b hunt: a state becomes the chain's normalized.

I wrote my own reproduction and ran it on d22 against the frozen tree at 6541732e. It uses pinned sweeps (nsweeps=14, maxm=40) and two seeds per DMRG backend. Each result is anchored on dense numpy `<x|op|x>/<x|x>` from the ED operators of the same chain. It covers a spin chain, a fermion chain and the 2-site v3 fallback.

All of the claim reproduces. ED equals the anchor times `<x|x>` exactly on both models. v3 and `"python"` match the anchor to 6 digits on both seeds. The ED fluctuation on 2|gs> equals 6|E0| exactly: e = 4E0, so <2g|(H-4E0)^2|2g> = 36 E0^2. I also ran `get_magnetization(wf=x)` myself: ED gives 0.011970 and v3 and `"python"` give 0.047880.

I attacked the claim in five ways, and none of them refuted it.
- (a) Intended or documented? The edchain docstring and the ledger entry do call the result unnormalized, but they justify it by "as on DMRG". That premise is false in the code of all three MPS backends, so the documentation records a mistake, not a design choice. Nothing in docs/known_issue_*.md, KNOWN_DISAGREEMENTS, ROADMAP or the "Left open" sections covers it. The numerical_changes.md item on non-Hermitian real-time evolution is a different route. The 2026-09-25b finding 1 fixed the injected states and left only the explicit `wf=` of `evolve_and_measure`/`evolution_ABA` raw, by name. The ED `vev(wf=)` did not exist then.
- (b) Wrong probe? `vev` of a given state involves no solver. The ground state is converged, as the 1e-11 v3 fluctuation shows, and the seeds do not change any digit.
- (c) Anchor? The anchor is dense numpy, independent of every backend, and julia_live's code agrees with it by reading.
- (d) Size? Re-measured: the factor is exactly `<x|x>`.
- (e) Sub-claims? Each one was run separately and each stands.

The existing tests pass through it because `test_gaussian_mps.py::test_ed_vev_reads_an_explicit_state` uses a unit-norm Gaussian state, and the conformance `vev` probe passes no `wf=`.

Line numbers are taken from 6541732e. The local tree is at 67238da2 with uncommitted edits, which is why `pyitensor/chain.py` `vev` sits at 977 there.

Severity stays HIGH. The result is a silent wrong number on the reference backend that every cross-check trusts. It also reaches the v3 short-chain fallback, where the user never asked for ED.

**Suggested fix** (hunter): In EDchain.vev at T=0, divide by <wf|wf> on both npow branches when wf= is given, as the session backends do, and raise ValueError on a zero state, for example by taking groundstate.unit_copy(wf) as edtk/dynamics.py already does. Correct the docstring, and correct the ledger entry "The 2026-11-21 explicit state of the ED vev", which says unnormalized. Add a regression test that passes an unnormalized x (Sx_1|gs> or 2|gs>) to vev and gs_energy_fluctuation on ED, v3 and "python" and compares them with dense <x|op|x>/<x|x>. Numbers change, on ED only, for every explicit wf= that is not of unit norm. That includes the v3 short-chain fallback and gs_energy_fluctuation(wf=) on ED.

**Reviewer on the fix**: I agree with the direction of the fix, normalizing an explicit `wf=` on ED, but I disagree with where the hunter puts it.

If `unit_copy` goes into `EDchain.vev` alone, ED raises `ValueError` on a zero state while v3 returns NaN and `"python"` raises `ZeroDivisionError`, as the new candidate below shows. That makes a fourth behaviour, where the package principle asks for one exception type.

The better fix is to normalize once at the dispatch layer with `groundstate.unit_copy`. That means `vev.multi_vev` for an explicit `wf=`, which covers `energy_variance` too, plus the ED branch of `Many_Body_Chain.vev`, which julia_live's `vev.py` already does. Every backend then measures the same ray, and a zero state raises the same `ValueError` everywhere.

On the ED side, wrap a bare `np.ndarray` in `State(wf, self)` before `unit_copy`. `State.dot` conjugates, but `ndarray.dot` on a complex vector does not, so a raw array would be normalized by the wrong number.

The fix should also correct three texts that carry the false premise "as on DMRG": the `EDchain.vev` docstring, the ledger entry "The 2026-11-21 explicit state of the ED vev", and the docstring of `tests/test_gaussian_mps.py::test_ed_vev_reads_an_explicit_state`. It needs a new `numerical_changes.md` entry: on ED only, every non-unit explicit `wf=` moves by 1/<x|x>, and that includes the v3 chain below 3 sites.

The regression test should compare against dense <x|op|x>/<x|x> with x = Sx_1|gs> and x = 2|gs> on ED, v3 and `"python"`, covering `vev`, `get_magnetization(wf=)` and `gs_energy_fluctuation(wf=)`, and it should include the zero-state case.

Other defects the reviewer met:

- vev(op, wf=0) answers differently on each backend at 6541732e. On a 6-site XXZ chain, `vev(Sz0, wf=0*gs)` returns 0j on ED, returns (nan+0j) silently on v3 (`Chain::vev` computes `psi /= sqrt(innerC(psi,psi).real())` with no guard), and raises ZeroDivisionError on "python" (`pyitensor/chain.py:885-886`, `psi * (1.0/nrm)`). julia_live, by reading, raises ValueError through `groundstate.unit_copy` (`mpsjulialive/vev.py:26`). The package principle asks for the same exception type on v3 and "python", and the session rule says a zero state raises (`unit_copy`'s ValueError). A zero state arises naturally as an operator applied to a state it annihilates, for example S+ on the fully polarized state. The same dispatch-layer `unit_copy` that fixes the main finding closes this one too. Evidence: the probe2.out lines `ED vev(Sz0,wf=0*gs) -> 0j`, `3 vev(Sz0,wf=0*gs) -> (nan+0j)` and `python vev(Sz0,wf=0*gs) raises ZeroDivisionError float division by zero`. Severity MEDIUM, since v3 returns a silent NaN.

### 4. submode="CVMimag" returns -Im<GS|B^dag (z-H)^-1 A^dag|GS>/pi for a pair that is not an adjoint pair, which is 0.40 of the peak away from the house density C_AB on a 6-site fermion chain and has no imaginary part

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `resolvent` &middot; cluster `resolvent-1`

**Status**: FIXED in `ae9f3076`, NUMBERS CHANGE. `CVMimag` continues the resolvent of B|GS> against A^dag|GS>, and a pair not proven adjoint takes the second continuation of (B^dag, A^dag), as TD and TDZ do; the output is complex. On (C0, Cdag2) of the 6-site fermion chain it went from 0.4009 to 7e-4 of the peak. Pinned by `tests/test_audit_2026_12_06_resolvent.py`.

**Where**: src/dmrgpy/cvm.py:580-608 (wfa = A^dag|GS> is the right-hand side at 587-592, wfb.dot(wfi) at 593, -out.imag/np.pi at 607)

Expected: every submode returns the complex Lehmann density C_AB(w) = sum_n <GS|A|n><n|B|GS> L(w-D_n) = i(G^R-G^A)/(2 pi) of the pair (A,B), as the module docstring of dynamics.py states and as CVM_explicit does since the 2026-09-25b finding 16. What happens: dynamical_correlator_analytic_continuation still inverts against A^dag|GS> and takes the overlap with B|GS>, so it continues G of the adjoint pair (B^dag, A^dag), and then returns -Im G/pi as a float64 array. For real Lehmann weights the two coincide. For complex weights it is another function: on (C0, Cdag2) with complex hoppings the output is 0.4009 of the peak from C_AB and 0.0037 from -Im G_(B^dag,A^dag)/pi, on "python" and on v3 alike, and the imaginary part of C_AB (0.399 of the peak) is absent. CVM_explicit on the same call agrees with C_AB to the printed digits. No warning. Why the tests pass: the only CVMimag test (tests/test_audit_2026_10_23.py:163) uses the adjoint pair (Sx0, Sx0), the convention test file does not list CVMimag, and the route could not run at all before 2026-10-23 (dmrgpy.padetk was missing), so the fix of finding 16 never reached it. This code is older than the window of this hunt; it is in cvm.py and not recorded in any audit file.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/resolvent/repro_cvmimag_pair.py
```

```python
"""submode="CVMimag" on a pair (A,B) that is not an adjoint pair, against
the exact Lehmann sums of a 6-site fermion chain with complex hoppings.
house   = sum_n <GS|A|n><n|B|GS> L(w-D_n), the convention of dynamics.py
swapped = -Im <GS|B^dag (w+i delta-H)^-1 A^dag|GS>/pi, what cvm.py's
          dynamical_correlator_analytic_continuation solves for"""
import warnings, io, contextlib
import numpy as np
from dmrgpy import fermionchain

def fermions(v, n=6):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=v)
    h = 0
    for i in range(n-1):
        h = h + np.exp(0.3j)*fc.Cdag[i]*fc.C[i+1] + 0.25*fc.N[i]*fc.N[i+1]
    for i in range(n-2):
        h = h + 0.4*fc.Cdag[i]*fc.C[i+2]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 0.2*(1+0.1*i)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 12
    return fc

def dense_refs(c, A, B, es, delta):
    ed = c.get_ED_obj()
    H = np.asarray(ed.get_hamiltonian().todense())
    E, V = np.linalg.eigh(H)
    g = V[:, 0]
    Am = np.asarray(ed.MO2matrix(A).todense()); Bm = np.asarray(ed.MO2matrix(B).todense())
    a = Am.conj().T @ g; b = Bm @ g
    M = (a.conj() @ V) * (V.conj().T @ b)       # <GS|A|n><n|B|GS>
    D = E - E[0]
    house = np.array([np.sum(M*delta/np.pi/((e-D)**2+delta**2)) for e in es])
    swapped = np.array([-np.imag(np.sum(np.conj(M)/(e+1j*delta-D)))/np.pi for e in es])
    return house, swapped

es = np.linspace(-2.5, 2.5, 41); delta = 0.1
for v, setup in (("python", {}), (3, dict(inverse_solver="sweep"))):
    c = fermions(v)
    for k, val in setup.items(): setattr(c, k, val)
    for (A, B), tag in (((c.C[1], c.Cdag[1]), "(C1,Cdag1), adjoint"), ((c.C[0], c.Cdag[2]), "(C0,Cdag2), general")):
        house, swapped = dense_refs(c, A, B, es, delta)
        pk = np.max(np.abs(house))
        out = {}
        for sub in ("CVMimag", "CVM_explicit"):
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                with contextlib.redirect_stdout(io.StringIO()):
                    _, y = c.get_dynamical_correlator(submode=sub, name=(A, B), es=es, delta=delta)
            y = np.asarray(y)
            print("v=%-6s %-20s %-12s dtype=%-10s max|y-house|/peak=%.4f  max|y-swapped|/peak=%.4f  warnings=%d" % (
                v, tag, sub, y.dtype, np.max(np.abs(y-house))/pk, np.max(np.abs(y-swapped))/pk, len(wl)))
        print("       exact: peak|C_AB|=%.4f  max|Im C_AB|/peak=%.3f  sum rule <A B>=%.4f%+.4fj" % (pk, np.max(np.abs(house.imag))/pk, np.trapezoid(house, es).real, np.trapezoid(house, es).imag))
```

Observed:

```
v=python (C1,Cdag1), adjoint  CVMimag      dtype=float64    max|y-house|/peak=0.0029  max|y-swapped|/peak=0.0029  warnings=0
v=python (C1,Cdag1), adjoint  CVM_explicit dtype=complex128 max|y-house|/peak=0.0000  max|y-swapped|/peak=0.0000  warnings=0
       exact: peak|C_AB|=0.7682  max|Im C_AB|/peak=0.000  sum rule <A B>=0.3092+0.0000j
v=python (C0,Cdag2), general  CVMimag      dtype=float64    max|y-house|/peak=0.4009  max|y-swapped|/peak=0.0037  warnings=0
v=python (C0,Cdag2), general  CVM_explicit dtype=complex128 max|y-house|/peak=0.0000  max|y-swapped|/peak=0.4009  warnings=0
       exact: peak|C_AB|=0.6541  max|Im C_AB|/peak=0.399  sum rule <A B>=-0.1018-0.0394j
v=3      (C1,Cdag1), adjoint  CVMimag      dtype=float64    max|y-house|/peak=0.0029  max|y-swapped|/peak=0.0029  warnings=0
v=3      (C1,Cdag1), adjoint  CVM_explicit dtype=complex128 max|y-house|/peak=0.0000  max|y-swapped|/peak=0.0000  warnings=0
       exact: peak|C_AB|=0.7682  max|Im C_AB|/peak=0.000  sum rule <A B>=0.3092+0.0000j
v=3      (C0,Cdag2), general  CVMimag      dtype=float64    max|y-house|/peak=0.4009  max|y-swapped|/peak=0.0037  warnings=0
v=3      (C0,Cdag2), general  CVM_explicit dtype=complex128 max|y-house|/peak=0.0000  max|y-swapped|/peak=0.4009  warnings=0
       exact: peak|C_AB|=0.6541  max|Im C_AB|/peak=0.399  sum rule <A B>=-0.1018-0.0394j
```

**Reviewer (CONFIRMED, NARROWED)**: submode="CVMimag" (src/dmrgpy/cvm.py:580-608, dynamical_correlator_analytic_continuation) continues <GS|B^dag (z-H)^-1 A^dag|GS>, the resolvent of the adjoint pair (B^dag, A^dag), and returns -Im/pi of it as a float64 array. For a pair with real Lehmann weights this is the house density C_AB. For a pair with complex weights it is another function: Re(M_n) times the Lorentzian plus a dispersive term in Im(M_n), with no imaginary part. On (C0, Cdag2) of a 6-site fermion chain with complex hoppings the output is 0.4009 of the peak from C_AB and 0.0037 from the swapped function, on "python" (three seeds, same digits) and on v3 with inverse_solver="sweep". There is no warning. CVM_explicit and mode="ED" submode="ED" on the same call agree with the dense Lehmann sum to the printed digits. Putting the two vectors the right way round is not enough by itself: -Im G_AB/pi is 0.4383 of the peak from C_AB on the same pair. The size 0.40 is the ratio max|Im M_n|/max|M_n| = 0.399 of this pair, so it is a number of this chain and not a general one. No test anchors CVMimag on a pair that is not an adjoint pair.

I ran my own probe on d22 against <d22-tree> (the import path is printed in the output), with maxm=40 and nsweeps=12 pinned and DMRG E0 equal to the dense E0 to 1e-15 in every run.

Reproduction. Fermion chain, pair (C0, Cdag2): "python" gives |y-house| = 0.4009 of the peak and |y-swapped| = 0.0037 on seeds 1, 2 and 3, dtype float64, 0 warnings. v3 with inverse_solver="sweep" gives the same two numbers. The adjoint pair (C1, Cdag1) is 0.0029 from the house density on "python" and 0.0030 on v3 with the sweeps, so the continuation's own error on this chain is 100 times below the defect. I added a third reference the hunter did not have, -Im G_AB/pi with the vectors the right way round: the output is 0.4383 from it, so the code is on the adjoint pair's resolvent and not on the pair's own.

Anchors. Three independent routes agree on what C_AB is: my dense Lehmann sum, dmrgpy's own mode="ED" submode="ED" (1.2e-14 of the peak from the dense sum), and CVM_explicit on "python" (0.0000). The sum rule holds for the reference: the integral of the dense house density over a wide window is 0.01475-0.00168j, equal to <C0 Cdag2> from the dense algebra and from the DMRG vev. The gap is 0.276, so there is no degenerate ground state behind the difference.

Attempts to refute that failed. (1) Documented or intended: no. The module docstring of dynamics.py says every submode returns the complex density and names -Im G^R_AB/pi as not the convention. The guide page says the returned array is complex in general. The 2026-10-23 comment at cvm.py:604 states the intent, "the Lehmann density of dynamics.py's convention". The ledger line that says CVMimag returns -Im G/pi does not name the pair, and the code is not even -Im G_AB/pi. (2) Already known: no. grep over docs/audit_*.md, docs/known_issue_*.md, KNOWN_DISAGREEMENTS and docs/nh_eigensolver_plan.md finds CVMimag only for the missing module, the factor of 2 and the ill-conditioned continuation. (3) Below the method's own error: no on this chain. ROADMAP gives about 0.1 of the peak for the continuation, the measured error here is 0.003, the defect is 0.40. (4) Unseeded start: three seeds on "python" give the same digits. git blame dates lines 585 to 603 to 2020-12-18, and cvm.py is identical at 6541732e and at HEAD.

What narrowed. On v3 at its default solver (BiCGSTAB) the picture is not clean: the output is 0.4129 and 0.4060 from C_AB in two runs, but 0.2588 and 0.1051 from the swapped function, and the adjoint pair itself is 0.3533 of the peak off. So "on v3 alike" holds only with inverse_solver="sweep", which the hunter's script sets and the description does not say. On a second model of mine, the 6-site Heisenberg chain in a field with the pair (Sx0, Sy0) (real H, purely imaginary weights), the output is 1.016 of the peak from C_AB, but the continuation itself is 0.215 off on the adjoint pair (Sx0, Sx0) and the right formula on exact resolvent values is still 0.648 off. So the defect is cleanly visible only where the continuation is good, and on a chain like that one the route does not give a usable curve for a general pair after the fix either.

Struck by the reviewer:

- "on python and on v3 alike": true on v3 only with inverse_solver="sweep", which the repro script sets. On v3's default BiCGSTAB the output is 0.41 from C_AB but 0.10 to 0.26 from the swapped function over two runs, because the continuation there is 0.35 of the peak off even on the adjoint pair (C1, Cdag1).
- "the only CVMimag test (tests/test_audit_2026_10_23.py:163) uses the adjoint pair": two more tests run CVMimag. tests/test_audit_2026_08_regressions.py::test_optional_submodes_return_instead_of_exiting uses (Sz0, Sz0) and checks the weight only. tests/test_julia_live_algebra.py::test_cvm_explicit_and_cvmimag runs it on (Sx0, Sy1), asserts only that the curve is finite, and compares the resolvent grid between backends through a helper that copies the same swapped order. The conclusion that no test anchors a non-adjoint pair stands.
- The label "sum rule <A B>=-0.1018-0.0394j" in the repro output is the integral of the exact density over the window [-2.5, 2.5], not <A B>. <C0 Cdag2> is 0.01475-0.00168j by the dense algebra, by the DMRG vev and by the integral over a wide window.
- The suggested fix's "an adjoint pair is byte-identical" holds only when A^dag|GS> and B|GS> are built from the same term list; not measured, and for a pair proven adjoint only after simplification the two products can differ at rounding level.
- 0.40 of the peak as a general size: it is max|Im M_n|/max|M_n| = 0.399 of this pair on this chain. A pair with purely imaginary weights is 1.02 of the peak off, but there the continuation's own error (0.22 to 0.65 of the peak) is of the same order.

**Suggested fix** (hunter): Put the two vectors the right way round, as CVM_explicit has them: invert against B|GS> and take the overlap with A^dag|GS>. Keep -Im G/pi only when canonical.is_dagger_pair(A,B) proves an adjoint pair. For any other pair return i(G^R_AB - conj(G^R_(B^dag,A^dag)))/(2 pi), which needs a second continuation from the same 20 points with the roles of the two vectors exchanged, or raise NotImplementedError naming CVM_explicit if the second continuation is not wanted. Numbers change only for pairs that are not adjoint pairs, which then come back complex; an adjoint pair is byte-identical.

**Reviewer on the fix**: I agree with the direction, and I measured the formula on exact resolvent values at CVMimag's own 20 points: i(P_AB - conj(P_(B^dag,A^dag)))/(2 pi) is 0.0004 of the peak from C_AB on the fermion pair, which is the continuation's own error on the adjoint pair (0.0004), against 0.4009 for the current formula. The cheaper variant, one continuation evaluated at w+i delta and at w-i delta, is 0.0007 there but 0.98 of the peak on the Heisenberg pair against 0.65 for two continuations, so the second set of 20 solves is needed and the shortcut should not be taken.

A better shape than a new branch in cvm.py: this is the same algebra as TD and TDZ. With F[(A,B)] = i P_AB(w+i delta)/pi, where P_AB continues <GS|A (z-H)^-1 B|GS> (invert against B|GS>, overlap with A^dag|GS>), the house density is (F[(A,B)] + conj(F[(B^dag,A^dag)]))/2. So the route can go through timedependent.lehmann_density_from_one_sided(self, name, transform), which already has the canonical.is_dagger_pair collapse to Re F = -Im G/pi (one set of solves, float output as now), the refusal to guess for a name with no known adjoint, and the name, i, j resolution. I did not run that wiring, only its formula.

Three more points. (1) Raising NotImplementedError for a non-adjoint pair is the weaker option, since the formula above works and the package principle prefers a correct route. (2) tests/test_julia_live_algebra.py::_continuation_inputs copies the swapped order (wfb.dot(applyinverse(..., wfa))) on the pair (Sx0, Sy1); it must follow the fix, or it pins the old order. (3) The regression test should use a chain where the continuation is good (the 6-site fermion chain here, 0.003) and "python" or v3 with inverse_solver="sweep" pinned, because v3 at its default solver is 0.35 of the peak off on the adjoint pair. It should not use a Heisenberg pair such as (Sx0, Sy0) in a field: the right formula is still 0.65 of the peak off there, limited by the continuation. Numbers change only for pairs that are not adjoint pairs (complex output, twice the solves), so the change needs a line in docs/numerical_changes.md, and CVMimag can then join the pointwise list of tests/test_audit_2026_09_correlator-conventions.py.

Other defects the reviewer met:

- submode="CVMimag" on v3 at its default solver is far off on an adjoint pair, with no warning. On the 6-site fermion chain of this probe, (C1, Cdag1) at delta=0.1 is 0.3533 of the peak from the exact Lehmann sum on v3 with inverse_solver=None (BiCGSTAB, resolve_inverse_solver in src/dmrgpy/mpsalgebra.py:301 gives the sweeps only to "python" and "julia_live"), against 0.0029 on "python" and 0.0030 on v3 with inverse_solver="sweep". On the 6-site Heisenberg chain in a field, (Sx0, Sx0) is 1.5898 of the peak off on v3 default against 0.2151 on "python" and 0.2574 on v3 with the sweeps. E0 agrees with ED to 1e-15 in all runs and maxm=40 truncates nothing, so the difference is the accuracy of the BiCGSTAB resolvent values (cvm_tol=1e-5) amplified by the Pade continuation. ROADMAP.md gives about 0.1 of the peak for this route, so 0.35 and 1.6 are outside what is documented. One run per number here, and the general pair on two v3 runs moved between 0.10 and 0.26 from its reference, so the size has a run-to-run spread I did not map. The hunter's folder holds repro_cvmimag_v3.py on the same subject, so this may already be a candidate of the lens. A possible fix: let resolve_inverse_solver take "sweep" on v3 too for an operator not proven Hermitian, since Chain::apply_inverse_sweep exists there since 2026-12-02.

### 5. submode="CVMimag" on v3 is 0.41 to 0.61 of the peak away from ED on 6 sites at default settings, against 0.06 to 0.10 on "python", because its 20 resolvent values are solved only to cvm_tol=1e-5 and the Pade continuation amplifies that error

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `resolvent` &middot; cluster `resolvent-2`

**Status**: FIXED in `ae9f3076`, NUMBERS CHANGE, with an open half. The 20 inputs come from the `CVM_explicit` sweeps at 1e-10, and a leave-one-out certificate warns above 0.1 of the peak: on the 6-site Heisenberg chain v3 went from 0.376 to 0.035 to 0.066 of the peak. On 10 sites at delta=0.05 the continuation is still 0.7 (python) to 7 (v3) of the peak off, now with a warning (see Left open). Pinned by `tests/test_audit_2026_12_06_resolvent.py`.

**Where**: src/dmrgpy/cvm.py:591-600 (applyinverse with no tolerance of its own, continuation from Im z = 40 delta); src/dmrgpy/mpsalgebra.py:373 (delta defaults to cvm_tol); src/dmrgpy/mpsalgebra.py:324-329 (the default solver is the sweeps on "python" and BiCGSTAB on v3, although v3 has the sweeps since 4c32f955)

Expected: v3 and "python" give the same curve, and the curve has the accuracy the guide states (the total weight and the peak positions right, the main peak 8% low). What happens: CVMimag calls applyinverse at 20 frequencies with Im z = 40 delta and no tolerance, so the solve stops at the relative residual cvm_tol = 1e-5. The continuation down to Im z = delta amplifies this by orders of magnitude. BiCGSTAB on v3 stops right at the tolerance, and the curve is 0.41 to 0.42 of the peak off ED on a Heisenberg chain and 0.61 on a fermion chain, over three fresh chains each, on 6 sites where maxm=40 truncates nothing, with no warning. "python" takes the two-site sweeps by default, which overshoot the tolerance, and is 0.06 to 0.10 off. With cvm_tol=1e-10 v3 gives 0.084 to 0.089 on the Heisenberg chain, the "python" number, so the solver tolerance is the cause and not the backend. inverse_solver="sweep" on v3 gives 0.04 on the fermion chain and 0.08 to 0.37 on the Heisenberg chain, since those sweeps also stop at 1e-5. Why the tests pass: test_cvmimag_has_the_weight_of_the_exact_spectrum compares the integrated weight to 2% and the peak position to 0.05 on v3, never the curve itself, and the 8% of the guide is the "python" number.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/resolvent/repro_cvmimag_v3.py
```

```python
"""submode="CVMimag" on an adjoint pair, where it is on the convention:
largest deviation from the exact Lehmann sum, in units of its peak, on
6 sites where maxm=40 truncates nothing. Three fresh chains per row."""
import warnings, io, contextlib, time
import numpy as np
from dmrgpy import spinchain, fermionchain

def fermions(v, n=6):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=v)
    h = 0
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + 0.25*fc.N[i]*fc.N[i+1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 0.2*(1+0.1*i)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 12
    return fc, (fc.C[1], fc.Cdag[1]), np.linspace(-2.5, 2.5, 41)

def heis(v, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 40, 12
    return sc, (sc.Sx[0], sc.Sx[0]), np.linspace(-0.5, 3.0, 36)

delta = 0.1
for model in (heis, fermions):
    for v, label, setup in (("python", "default (sweeps)", {}), (3, "default (BiCGSTAB)", {}),
                            (3, "inverse_solver='sweep'", dict(inverse_solver="sweep")),
                            (3, "cvm_tol=1e-10", dict(cvm_tol=1e-10))):
        devs, nw, ts = [], 0, []
        for run in range(3):
            c, name, es = model(v)
            for k, val in setup.items(): setattr(c, k, val)
            _, ref = c.get_dynamical_correlator(mode="ED", submode="ED", name=name, es=es, delta=delta)
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                with contextlib.redirect_stdout(io.StringIO()):
                    t0 = time.time()
                    _, y = c.get_dynamical_correlator(submode="CVMimag", name=name, es=es, delta=delta)
                    ts.append(time.time()-t0)
            devs.append(np.max(np.abs(np.asarray(y)-np.real(ref)))/np.max(np.abs(ref)))
            nw += len(wl)
        print("%-10s v=%-6s %-24s cvm_tol=%-6g max|CVMimag-ED|/peak over 3 chains: %s  warnings=%d  t=%.1fs" % (
            model.__name__, v, label, c.cvm_tol, " ".join("%.4f" % d for d in devs), nw, np.median(ts)), flush=True)
```

Observed:

```
heis       v=python default (sweeps)         cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.0751 0.0987 0.0888  warnings=0  t=0.2s
heis       v=3      default (BiCGSTAB)       cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.4229 0.4092 0.4237  warnings=0  t=0.3s
heis       v=3      inverse_solver='sweep'   cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.1787 0.0817 0.3689  warnings=0  t=0.1s
heis       v=3      cvm_tol=1e-10            cvm_tol=1e-10  max|CVMimag-ED|/peak over 3 chains: 0.0842 0.0879 0.0888  warnings=0  t=0.6s
fermions   v=python default (sweeps)         cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.0573 0.0780 0.0665  warnings=0  t=0.3s
fermions   v=3      default (BiCGSTAB)       cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.6093 0.6093 0.6093  warnings=0  t=0.5s
fermions   v=3      inverse_solver='sweep'   cvm_tol=1e-05  max|CVMimag-ED|/peak over 3 chains: 0.0400 0.0381 0.0421  warnings=0  t=0.1s
fermions   v=3      cvm_tol=1e-10            cvm_tol=1e-10  max|CVMimag-ED|/peak over 3 chains: 0.0961 0.0676 0.1267  warnings=60  t=0.9s
```

**Reviewer (CONFIRMED, NARROWED)**: submode="CVMimag" on itensor_version=3 at default settings is 0.41 to 0.44 of the peak away from the exact Lehmann curve on a 6-site Heisenberg chain (delta=0.1) and 0.61 on a 6-site interacting fermion chain, with no warning, where maxm=40 truncates nothing. "python" is 0.06 to 0.10 and 0.06 to 0.15 on the same chains, and the continuation of the exact (ED) resolvent values is 0.022 and 0.046. The cause is the solver route and not the backend: v3 takes BiCGSTAB, which stops at cvm_tol=1e-5 and leaves the 20 resolvent values 6e-6 (Heisenberg) and 1e-6 (fermions) off in units of max|f|, and "python" forced to inverse_solver="bicgstab" gives the same 0.41 to 0.45 and 0.60 to 0.68. The two-site sweeps, the default of "python" and available on v3 with inverse_solver="sweep", leave the values 3.5e-12 off on the Heisenberg chain on both backends. On v3 at delta=0.1 the weight is then 9 to 12% low and the tallest peak sits 0.6 away from the exact one on the Heisenberg chain, and on the fermion chain the peak is 0.46 of the exact one and 0.375 away, which contradicts the guide ("the total weight and the peak positions are right"). At the setting of the guide and of test_cvmimag_has_the_weight_of_the_exact_spectrum (delta=0.05, 200 points) v3 is 0.376 to 0.379 of the peak off pointwise with the weight (1.006) and the peak position right and the main peak at 0.923 to 0.925: the "8% lower" of the guide is this v3 solver error and not a smoothing by the continuation, since exact inputs and "python" both give a peak ratio of 1.000 there. Tightening cvm_tol is not a sufficient knob on v3: 1e-10 gives 0.04 to 0.11 on the Heisenberg chain, but on the fermion chain 1e-8 still gives 0.409 with no warning, and at 1e-10 BiCGSTAB misses its tolerance (20 warnings per call) and gives 0.11 to 0.13.

I ran the hunter's script unchanged on d22 against the frozen 6541732e tree and it reproduces: v3 default 0.4139 0.4380 0.4075 (Heisenberg) and 0.6094 0.6093 0.6093 (fermions), "python" 0.08 to 0.10 and 0.06 to 0.10, zero warnings.

Attempts to refute, and what each gave.

1. Is the anchor real? The ED Lehmann curve and the ED resolvent evaluated directly on the line es + i delta agree to 3e-14 of the peak on both chains. The ED resolvent values on the 20 grid points, put through the same Pade fit, are 0.022 (Heisenberg) and 0.046 (fermions) of the peak off at delta=0.1, and 0.028 at delta=0.05. So the method has an exact floor far below the v3 number, and the reference is the same quantity.

2. Is it the backend or the solver? "python" with inverse_solver="bicgstab" gives 0.4273 0.4537 0.4126 on the Heisenberg chain and 0.5965 0.6790 0.6116 on the fermion chain, the v3 numbers. v3 with inverse_solver="sweep" gives the "python" numbers. I measured the error of the 20 inputs against ED: BiCGSTAB at default 6.2e-6 (v3) and 6.1e-6 ("python") on the Heisenberg chain, 1.1e-6 on the fermion chain; sweeps 3.5e-12 on both backends on the Heisenberg chain. The mechanism of the hunter stands.

3. Is the probe a special setting? The hunter used delta=0.1, the default of the function, where the grid sits at Im z = 4. I repeated at the setting of the guide and of the test (delta=0.05, es=linspace(-0.5,3,200), grid at Im z = 2): v3 default is 0.3759 0.3785 0.3774 of the peak off, "python" 0.0429 0.0440 0.0408. The size survives.

4. Is it documented? padetk's docstring and the guide say the continuation is ill conditioned and smooths, a comment in tests/test_julia_live_algebra.py says it amplifies a 1e-10 input difference to several percent of the peak, and docs/development.md says of v3's sweeps "its default stays BiCGSTAB". None of these covers 0.4 to 0.6 of the peak at default on the default backend, and nothing in the Left open lists, docs/known_issue_*.md or KNOWN_DISAGREEMENTS names it. The guide's own numbers (weight and peak position right, peak 8% low) hold on v3 only at its own setting; at delta=0.1 the weight ratio is 0.875 to 0.910 and the tallest peak is displaced by +0.6 (Heisenberg), and the peak ratio is 0.456 with a shift of +0.375 (fermions).

5. Sub-claims. Two do not stand and one is narrowed, see struck_subclaims. The main reason for the narrowing is that the size of the input error does not predict the deviation: on the fermion chain v3 BiCGSTAB at cvm_tol=1e-8 and v3 sweeps both leave the inputs 5e-10 off, and give 0.409 against 0.037 to 0.039. Point-to-point solver noise is amplified, a smooth error of the state is not.

What I could not attack: v2 and julia_live were not run (out of scope on d22), and nothing above 6 sites was run, so the size at a truncating maxm is not measured.

Struck by the reviewer:

- "inverse_solver='sweep' on v3 gives ... 0.08 to 0.37 on the Heisenberg chain, since those sweeps also stop at 1e-5": struck. The v3 sweeps leave the 20 inputs 3.4e-12 to 3.5e-12 off, the same as "python" (3.5e-12). The spread (0.08 to 0.24 and 0.11 to 0.14 in my runs) is the continuation from Im z = 4 amplifying differences at the 1e-12 level: exact ED inputs with 1e-12 relative noise give a median of 0.09 to 0.10 and up to 0.33 to 1.16 of the peak over 30 seeds. "python" has the same spread (0.06 to 0.14).
- "the 8% of the guide is the 'python' number": struck, it is the opposite. At the guide's setting (6-site Heisenberg, delta=0.05) "python" and the exact inputs give a peak ratio of 1.000, and v3 at default gives 0.925 0.923 0.924. The 8% of docs/guide/correlator-methods.md and of docs/audit_2026_10_23_hole_hunt.md is the v3 BiCGSTAB error, recorded as smoothing by the continuation.
- "With cvm_tol=1e-10 v3 gives ... the 'python' number, so the solver tolerance is the cause": narrowed. It holds on the Heisenberg chain (0.04 to 0.11). On the fermion chain cvm_tol=1e-8 still gives 0.4088 0.4089 0.4089 with no warning although the inputs are 5e-10 off, and at 1e-10 BiCGSTAB does not reach the tolerance (20 warnings per call). The cause is the BiCGSTAB route at any tolerance it can reach, not the value 1e-5 alone.
- "0.06 to 0.10 on 'python'": widened to 0.06 to 0.15 (fermion chain, one of three chains at 0.1539), and it is a noise-limited number, not a converged one.

**Suggested fix** (hunter): Give the continuation a tolerance of its own instead of cvm_tol: the cleanest route is to take the 20 values from the direct sweeps of cvmexplicit (session.resolvent_correlator takes any list of complex z and applies B|GS> exactly) with a tight weight tolerance, on v3 and "python" alike, and to keep applyinverse with delta=1e-10 for the other backends and for a sector. Independently, resolve_inverse_solver could take "sweep" on v3 without a sector for an operator not proven Hermitian, as it does on "python", so the two backends take one route. The 0.08 to 0.37 spread of the v3 sweeps at 1e-5 shows the continuation is sensitive at the 1e-5 level on its own, so a check is worth adding: repeat the fit with 19 of the 20 points and warn when the curve moves by more than a tolerance. Numbers change on v3 (toward ED), and on "python" only at the level its own run-to-run spread already has.

**Reviewer on the fix**: I agree with the direction and disagree with two parts.

What is measured to work: the 20 values by two-site sweeps on v3. With inverse_solver="sweep" v3 gives 0.035 to 0.052 at the guide's setting, 0.037 to 0.039 on the fermion chain and 0.08 to 0.24 on the Heisenberg chain at delta=0.1, the "python" numbers, and it is the fastest row of the hunter's table (0.1 s against 0.3 to 0.5 s). Taking the values from cvmexplicit's resolvent_correlator would do the same and I did not measure it. The narrow version, CVMimag asking for the sweeps itself on v3 and "python" without a sector, is enough. Changing resolve_inverse_solver for v3 is a wider change: docs/development.md records "its default stays BiCGSTAB" for v3 as a choice of 2026-12-02, and it moves the non-Hermitian CVM and the non-Hermitian shift-invert too, so it is the author's pick and not a side effect of this fix.

What does not work: "keep applyinverse with delta=1e-10 for the other backends and for a sector". On the fermion chain v3 BiCGSTAB at 1e-8 is still 0.409 of the peak off with no warning, and at 1e-10 it misses its tolerance on every point (20 warnings per call) and gives 0.11 to 0.13. A tight tolerance on BiCGSTAB is not a fix where BiCGSTAB stays; there the route needs the check below.

What the fix leaves open: the grid at 40 delta is the reason for the ill conditioning, and the tolerance only moves along it. At Im z = 40 delta, exact inputs with 1e-12 noise are already 0.10 to 0.13 of the peak off (median of 30), so after the fix every backend at delta=0.1 stays noise limited (0.06 to 0.24 run to run). At 20 delta the same noise gives 0.011 and 0.076, at 5 delta noise of 1e-5 gives 0.008 and 0.034. A lower grid makes each solve harder, which is the price CVMimag exists to avoid, so the height is a design decision for the author; a certificate is needed either way. The leave-one-out check the hunter proposes is the right shape for it (I did not measure it), and it follows the principle that an uncertified result is returned and warned.

The fix also has to change two texts: docs/guide/correlator-methods.md ("the main peak is 8% lower") and the Status line of docs/audit_2026_10_23_hole_hunt.md, since the 8% is the v3 solver error and disappears (peak ratio 1.000 with sweeps). The regression should compare the curve itself with ED on v3 and "python" at the guide's setting, with a bound from the measured floor (0.028 exact, 0.035 to 0.052 measured), not only the weight and the peak position.

Other defects the reviewer met:

- The guide and the 2026-10-23 record attribute a solver error to the continuation. docs/guide/correlator-methods.md lines 59 to 62 say of CVMimag "the peaks are smoothed: on a 6-site Heisenberg chain the main peak is 8% lower than the exact one", and docs/audit_2026_10_23_hole_hunt.md says "The continuation from 20 points two units above the axis smooths the peaks, 8% low on that chain". Measured at that setting (delta=0.05, es=linspace(-0.5,3,200)): the continuation of the exact ED inputs has a peak ratio of 1.0000 and is 0.028 of the peak off, "python" has 1.000, and v3 at default has 0.925 0.923 0.924. The 8% is the BiCGSTAB tolerance of v3. Documentation defect, to be fixed together with this finding.
- CVMimag is noise limited at the 1e-12 level on every backend at its default delta=0.1, with no certificate. The grid sits at Im z = 40 delta = 4, above the 6-site bandwidth. Exact ED inputs with relative noise of 1e-12 give max|curve - ED|/peak with a median of 0.09 to 0.15 and a worst case of 0.33 to 1.72 over 30 seeds (two noise streams, two chains); "python" at default spreads from 0.06 to 0.15 over fresh chains and v3 with sweeps from 0.08 to 0.24, with inputs 3.5e-12 off. The ill conditioning is documented in words (padetk docstring, the guide's post-processing page, a comment in tests/test_julia_live_algebra.py), the size at the default delta and the absence of a warning are not. A lead rather than a separate finding: it is the part this candidate's fix does not remove.
- Read in the code, not executed: cvm.dynamical_correlator_analytic_continuation builds wfa = A^dagger|GS> and wfb = B|GS> and returns wfb.dot((z+E0-H)^-1 wfa), that is <GS|B^dagger G A^dagger|GS>, where the convention of dynamics.py is <GS|A G B|GS>. The two agree for an adjoint pair, which is why the hunter's repro is restricted to one. For a pair that is not an adjoint pair this is the correlator of (B^dagger, A^dagger). It needs a repro on a pair such as (Sx[0], Sy[1]) in a field against ED before it counts.
- Lead, measured in passing: on the 6-site fermion chain v3 BiCGSTAB cannot reach cvm_tol=1e-10 for z - H at Im z = 4, where maxm=40 truncates nothing (20 warnings of check_bicgstab per CVMimag call), while v3's sweeps reach inputs 5e-10 off ED in 0.1 s. The check warns, so this is not silent; it is one more measured case for the open item on the BiCGSTAB recurrence of v3.

### 6. The METTS collapse-basis guard detects a conserved Z2 parity only as prod_k 2O_k with (2O)^2 = 1, meaning spin 1/2 only. On spin 1, mixed spin chains and boson chains a frozen basis passes, and metts_vev returns <P> = +-1 at stderr 1e-16 for an exact 0.2255 (spin 1) and 0.0129 (bosons), with <H> off by up to 0.30 (6.6%)

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `nov21-fixes` &middot; cluster `metts-1`

**Status**: FIXED in `7f997338` and `442be413`. The collapse-basis guard finds every Z_m that H keeps of a charge it breaks, on any local dimension, by the gcd of the label changes read on pieces of H summed over supports (`mettsvev._shift_gcd`); the five frozen cases (spin 1 in two models, the ferrimagnet, bosons with a pair term, the spin-3/2 Z3 chain) now raise before sampling, and on chains without fermions the exact test replaces the random witness (30 spins 1: 11.4 s to 0.015 s). Pinned by `tests/test_audit_2026_12_06_metts.py` (22 of its tests fail on the old code).

**Where**: src/dmrgpy/vevtk/mettsvev.py:196-205 (parity loop, skipped unless (2O)^2 = 1 on every site), src/dmrgpy/vevtk/mettsvev.py:207-211 (the fermion-parity branch runs only on "Nf" sites, with no "Nb" analogue), src/dmrgpy/vevtk/mettsvev.py:107 (_check_basis, shared by metts_vev and metts_dynamical_correlator)

Expected: the rule of .claude/rules/thermal.md and of finding 7 of the 2026-11-21 record is that a collapse basis is refused when every basis name commutes, on each site, with a charge or a parity that H conserves. The parity part, though, is built only as p_k = 2 O_k and is skipped unless p_k^2 = 1 on every site, which holds only for S=1/2 spin operators.

What happens: the Z2 left over from a broken U(1) on sites with more than two levels is never tested. On spin 1, P = exp(i pi Sz_tot) = prod_k (1 - 2 Sz_k^2) is conserved by a rhombic anisotropy E(Sx^2 - Sy^2), which changes Sz by 2. A ("Sz",) basis gives product states of definite P, so the samples never leave the P sector of the first sample. Sz_tot is not conserved ([H,Sz_tot] = 11.76), so the charge loop does not fire, and (2Sz)^2 = diag(4,0,4) skips the parity loop.

Measured on 4 spins 1 (J=1, E=0.4, B=0.3, T=0.5) against dense ED by kron: <P> exact 0.225524, and METTS gives +1.000000 ("python", all three seeds) or -1.000000 / +1.000000 / -1.000000 (v3) at stderr 7e-17 to 2e-16. <H> exact is -4.590752. METTS gives -4.290 (v3, seed 1), a 6.6% error at 12 of its own stderr. The frozen <H> sits near the one-sector thermal values -4.689 (P=+1) and -4.435 (P=-1), not on them at 40 samples. The default basis ("Sz","Sx") on the same chain gives <P> = -0.14 +- 0.13, so the Markov chain itself is right.

Second instance, a boson chain: 3 sites, dimension 3, hopping, U, mu and a pair term g(AA + Adag Adag). It conserves (-1)^Ntot but not Ntot. basis_ops=("N",) gives <P> = +-1 at stderr 1e-16 for an exact 0.012857 on both backends. Here <H> does not discriminate, because the two sector values are only 0.03 apart (-3.742 and -3.773). pyitensor/sites/boson.py has no Hermitian non-diagonal name (N, N0..Nk are diagonal, A and Adag are not Hermitian). So on any boson chain with a pair term, every basis the guard accepts is frozen in the boson parity, and there is no mixing basis to recommend.

Guard verdicts with no sampling: the same XXZ chain (Delta=0.5) with ("Sx",) is refused at S=1/2 ("H conserves the parity prod_i 2Sx_i"). It PASSES at S=1 and on the S=1/2-S=1 ferrimagnet, on "python" and v3, for metts_vev and metts_dynamical_correlator alike. These chains conserve exp(i pi Sx_tot) and not Sx_tot.

Why the tests pass through it: every FROZEN case in tests/test_audit_2026_11_21_metts.py is S=1/2 or spinless fermions, where (2O)^2 = 1 or the "Nf" branch applies. No test uses an S>=1 site or a Bosonic_Chain with METTS. The suggested fix of finding 7 itself said "for spin-1/2 names also test the parity", and that scope was implemented literally. Not a duplicate: the record's Left open section and the docs/known_issue_*.md files do not mention larger spins or bosons for METTS.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nov21-fixes/metts_spin1.py  (then the same with metts_boson.py and metts_guard_cases.py; d22, frozen 6541732e tree, BLAS pinned, src first on the path)
```

```python
# ==== metts_spin1.py (the main repro) ====
"""Hypothesis: the METTS basis guard (mettsvev._check_basis) detects a
conserved Z2 parity only as prod_k 2O_k with (2O)^2 = 1, i.e. on spin 1/2.
On spin 1 the parity exp(i pi Sz_tot) = prod_k (1 - 2 Sz_k^2) is conserved
by a rhombic anisotropy E (Sx^2 - Sy^2) (it changes Sz by 2), and a ("Sz",)
collapse basis gives product states of definite parity, so the samples
freeze in one parity sector, and the guard does not refuse it."""
import time
import numpy as np
from dmrgpy import spinchain

n, T = 4, 0.5
E, B = 0.4, 0.3

def build(v):
    sc = spinchain.Spin_Chain(["S=1"]*n, itensor_version=v, maxm=30,
                              nsweeps=6, cutoff=1e-12)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + E*(sc.Sx[i]*sc.Sx[i] - sc.Sy[i]*sc.Sy[i]) + B*sc.Sz[i]
    sc.set_hamiltonian(h)
    P = 1
    for i in range(n):
        P = P*(1 - 2*sc.Sz[i]*sc.Sz[i])
    return sc, h, P

# independent reference: dense matrices by kron
sx = np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2)
sy = np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2)
sz = np.diag([1.,0.,-1.])
def op(m, i):
    out = np.eye(1)
    for k in range(n):
        out = np.kron(out, m if k == i else np.eye(3))
    return out
H = sum(op(sx,i)@op(sx,i+1)+op(sy,i)@op(sy,i+1)+op(sz,i)@op(sz,i+1) for i in range(n-1))
H = H + sum(E*(op(sx@sx,i)-op(sy@sy,i)) + B*op(sz,i) for i in range(n))
Pm = np.eye(3**n)
for i in range(n): Pm = Pm @ op(np.eye(3)-2*sz@sz, i)
print("[H,P] =", np.linalg.norm(H@Pm-Pm@H))
Sztot = sum(op(sz,i) for i in range(n))
print("[H,Sztot] =", np.linalg.norm(H@Sztot-Sztot@H))
e, U = np.linalg.eigh(H)
w = np.exp(-(e-e[0])/T); w /= w.sum()
def thermal(M): return float(np.real(np.sum(w*np.diag(U.conj().T@M@U))))
print("exact: <P> = %.6f  <H> = %.6f" % (thermal(Pm), thermal(H)))
def sector(M, sgn):
    pr = (np.eye(3**n) + sgn*Pm)/2
    pd = np.real(np.diag(U.conj().T@pr@U)); ww = w*pd
    return float(np.sum(ww*np.real(np.diag(U.conj().T@M@U)))/np.sum(ww))
print("exact in one parity sector: <H>|P=+1 = %.6f  <H>|P=-1 = %.6f" % (sector(H, 1), sector(H, -1)))

for v in ("python", 3):
    for seed in (1, 2, 3):
        sc, h, P = build(v)
        t0 = time.time()
        try:
            r = sc.metts_vev([P, h], T, nsamples=40, nwarmup=5,
                             basis_ops=("Sz",), seed=seed)
            print("%-6s seed %d basis ('Sz',): <P> = %.6f +- %.2e   <H> = %.6f +- %.2e  (%.1fs)"
                  % (v, seed, np.real(r[0][0]), r[0][1], np.real(r[1][0]), r[1][1], time.time()-t0))
        except Exception as ex:
            print(v, seed, "raised", type(ex).__name__, str(ex)[:200])
# control: the default basis
sc, h, P = build("python")
r = sc.metts_vev([P, h], T, nsamples=40, nwarmup=5, seed=1)
print("python default basis ('Sz','Sx'): <P> = %.6f +- %.2e  <H> = %.6f +- %.2e"
      % (np.real(r[0][0]), r[0][1], np.real(r[1][0]), r[1][1]))

# ==== metts_boson.py ====
"""Second instance: a boson chain with a pair term g (A A + Adag Adag)
conserves (-1)^Ntot but not Ntot; basis_ops=("N",) gives Fock states of
definite parity, so METTS freezes; the guard tests the fermion parity only
on "Nf" sites and the prod 2O parity only when (2O)^2 = 1. Also the
spin-1 case of metts_spin1.py, resolved by parity sector."""
import numpy as np
from dmrgpy import bosonchain, spinchain

T = 0.5
n, d = 3, 3
t, U, g, mu = 1.0, 1.0, 0.4, -0.2

def build(v):
    bc = bosonchain.Bosonic_Chain(n, maxnb=[d]*n, itensor_version=v,
                                  maxm=30, nsweeps=6, cutoff=1e-12)
    h = 0
    for i in range(n-1):
        h = h - t*(bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i])
    for i in range(n):
        h = h + U/2*(bc.N[i]*bc.N[i] - bc.N[i]) + mu*bc.N[i] \
              + g*(bc.A[i]*bc.A[i] + bc.Adag[i]*bc.Adag[i])
    bc.set_hamiltonian(h)
    P = 1
    for i in range(n): # (-1)^n on n = 0, 1, 2
        P = P*(1 - 4*bc.N[i] + 2*bc.N[i]*bc.N[i])
    return bc, h, P

a = np.diag(np.sqrt(np.arange(1, d)), 1); nn = a.T@a
def op(m, i):
    out = np.eye(1)
    for k in range(n): out = np.kron(out, m if k == i else np.eye(d))
    return out
H = sum(-t*(op(a.T,i)@op(a,i+1)+op(a.T,i+1)@op(a,i)) for i in range(n-1))
H = H + sum(U/2*(op(nn@nn,i)-op(nn,i)) + mu*op(nn,i) + g*(op(a@a,i)+op(a.T@a.T,i)) for i in range(n))
Pm = np.eye(d**n)
for i in range(n): Pm = Pm@op(np.diag((-1.0)**np.arange(d)), i)
Ntot = sum(op(nn,i) for i in range(n))
print("[H,P] = %.1e  [H,Ntot] = %.2f" % (np.linalg.norm(H@Pm-Pm@H), np.linalg.norm(H@Ntot-Ntot@H)))
e, Uv = np.linalg.eigh(H)
w = np.exp(-(e-e[0])/T); w /= w.sum()
def thermal(M, proj=None):
    diag = np.real(np.diag(Uv.conj().T@M@Uv))
    if proj is None: return float(np.sum(w*diag))
    pd = np.real(np.diag(Uv.conj().T@proj@Uv)); ww = w*pd
    return float(np.sum(ww*diag)/np.sum(ww))
print("exact: <P> = %.6f  <H> = %.6f  <H>|P=+1 = %.6f  <H>|P=-1 = %.6f"
      % (thermal(Pm), thermal(H), thermal(H, (np.eye(d**n)+Pm)/2),
         thermal(H, (np.eye(d**n)-Pm)/2)))
for v in ("python", 3):
    for seed in (1, 2, 3):
        bc, h, P = build(v)
        try:
            r = bc.metts_vev([P, h], T, nsamples=40, nwarmup=5,
                             basis_ops=("N",), seed=seed)
            print("%-6s seed %d basis ('N',): <P> = %.6f +- %.2e   <H> = %.6f +- %.2e"
                  % (v, seed, np.real(r[0][0]), r[0][1], np.real(r[1][0]), r[1][1]))
        except Exception as ex:
            print(v, seed, "raised", type(ex).__name__, str(ex)[:300])

# ==== metts_guard_cases.py (guard verdicts only, no sampling) ====
"""Guard verdicts only (no sampling) for more Z2 cases of the same family:
spin-1 XXZ with ("Sx",) (conserves exp(i pi Sx_tot), not Sx_tot), the
S=1/2-S=1 ferrimagnet XXZ with ("Sx",), and the S=1/2 control (caught)."""
import numpy as np
from dmrgpy import spinchain
from dmrgpy.vevtk import mettsvev

def xxz(sites, Dl=0.5, v="python"):
    sc = spinchain.Spin_Chain(sites, itensor_version=v, maxm=20, nsweeps=4)
    n = len(sites)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + Dl*sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h)
    return sc

for label, sites, basis in (("S=1/2 XXZ (control)", ["S=1/2"]*4, ("Sx",)),
                            ("S=1 XXZ", ["S=1"]*4, ("Sx",)),
                            ("S=1/2,S=1 ferrimagnet XXZ", ["S=1/2", "S=1"]*2, ("Sx",))):
    for v in ("python", 3):
        np.random.seed(0)
        sc = xxz(sites, v=v)
        for which in ("metts_vev", "metts_dynamical_correlator"):
            try:
                mettsvev._check_basis(sc, basis, caller=which)
                verdict = "PASSED (not refused)"
            except ValueError as ex:
                verdict = "refused: " + str(ex)[:60]
            print("%-28s %-6s %-27s %s" % (label, v, which, verdict))
```

Observed:

```
==== metts_spin1.py ====
[H,P] = 0.0
[H,Sztot] = 11.75755076535925
exact: <P> = 0.225524  <H> = -4.590752
exact in one parity sector: <H>|P=+1 = -4.688895  <H>|P=-1 = -4.435452
python seed 1 basis ('Sz',): <P> = 1.000000 +- 2.06e-16   <H> = -4.731561 +- 1.10e-02  (4.7s)
python seed 2 basis ('Sz',): <P> = 1.000000 +- 1.87e-16   <H> = -4.724024 +- 1.29e-02  (4.7s)
python seed 3 basis ('Sz',): <P> = 1.000000 +- 1.77e-16   <H> = -4.729768 +- 1.73e-02  (4.7s)
3      seed 1 basis ('Sz',): <P> = -1.000000 +- 7.32e-17   <H> = -4.289772 +- 2.54e-02  (1.6s)
3      seed 2 basis ('Sz',): <P> = 1.000000 +- 1.17e-16   <H> = -4.685639 +- 2.13e-02  (1.6s)
3      seed 3 basis ('Sz',): <P> = -1.000000 +- 6.04e-17   <H> = -4.367314 +- 2.94e-02  (1.6s)
python default basis ('Sz','Sx'): <P> = -0.142868 +- 1.25e-01  <H> = -4.516732 +- 3.74e-02

==== metts_boson.py ====
[H,P] = 0.0e+00  [H,Ntot] = 8.31
exact: <P> = 0.012857  <H> = -3.757543  <H>|P=+1 = -3.742458  <H>|P=-1 = -3.773022
python seed 1 basis ('N',): <P> = 1.000000 +- 1.55e-16   <H> = -3.751337 +- 1.09e-02
python seed 2 basis ('N',): <P> = 1.000000 +- 1.64e-16   <H> = -3.743731 +- 1.15e-02
python seed 3 basis ('N',): <P> = 1.000000 +- 1.49e-16   <H> = -3.740101 +- 1.14e-02
3      seed 1 basis ('N',): <P> = -1.000000 +- 1.20e-16   <H> = -3.757242 +- 1.75e-02
3      seed 2 basis ('N',): <P> = 1.000000 +- 7.07e-17   <H> = -3.771095 +- 9.11e-03
3      seed 3 basis ('N',): <P> = 1.000000 +- 7.79e-17   <H> = -3.719802 +- 1.50e-02

==== metts_guard_cases.py ====
S=1/2 XXZ (control)          python metts_vev                   refused: metts_vev: H conserves the parity prod_i 2Sx_i and every bas
S=1/2 XXZ (control)          python metts_dynamical_correlator  refused: metts_dynamical_correlator: H conserves the parity prod_i 2S
S=1/2 XXZ (control)          3      metts_vev                   refused: metts_vev: H conserves the parity prod_i 2Sx_i and every bas
S=1/2 XXZ (control)          3      metts_dynamical_correlator  refused: metts_dynamical_correlator: H conserves the parity prod_i 2S
S=1 XXZ                      python metts_vev                   PASSED (not refused)
S=1 XXZ                      python metts_dynamical_correlator  PASSED (not refused)
S=1 XXZ                      3      metts_vev                   PASSED (not refused)
S=1 XXZ                      3      metts_dynamical_correlator  PASSED (not refused)
S=1/2,S=1 ferrimagnet XXZ    python metts_vev                   PASSED (not refused)
S=1/2,S=1 ferrimagnet XXZ    python metts_dynamical_correlator  PASSED (not refused)
S=1/2,S=1 ferrimagnet XXZ    3      metts_vev                   PASSED (not refused)
S=1/2,S=1 ferrimagnet XXZ    3      metts_dynamical_correlator  PASSED (not refused)
```

**Reviewer (CONFIRMED, NARROWED)**: The METTS collapse-basis guard (src/dmrgpy/vevtk/mettsvev.py::_check_basis, shared by metts_vev and metts_dynamical_correlator) tests a Z2 parity only as prod_k 2O_k, and only for a name with (2O)^2 = 1 on every site, which means spin 1/2 only (lines 196-205). It tests the fermion parity only on "Nf" sites (lines 207-211). So a conserved parity left over from a broken U(1) is never tested on sites with more than two levels. On those chains a frozen basis passes on "python" and v3, and METTS returns a parity of +-1 at stderr about 1e-16 instead of the thermal value. Measured against dense ED by kron at T=0.5, on both backends:

(a) Four spins 1 with rhombic anisotropy E(Sx^2-Sy^2), E=0.4, B=0.3, basis ("Sz",). [H,P]=0 and ||[H,Sz_tot]||=11.76. The exact <P> is 0.2255, and METTS gives +-1 on every seed. The exact <H> is -4.5908. In 150 samples on v3, the two P=-1 seeds gave -4.407 and -4.367, which is 0.18 to 0.22 off (4.0 to 4.9%). The asymptotic bias of a frozen chain is the one-sector value: 0.155 (3.4%) in P=-1 and 0.098 (2.1%) in P=+1.

(b) Four spins 1, XXZ with Delta=0.5, basis ("Sx",). The chain conserves exp(i pi Sx_tot) but not Sx_tot (7.35). The guard passes, while the same chain at S=1/2 is refused. The exact <Px> is 0.2889 and METTS gives +-1. The exact <H> is -3.5466, and v3 gives -3.265 and -3.237 on two of three seeds at 60 samples (0.28 to 0.31 off, 8 to 9%).

(c) The S=1/2-S=1 ferrimagnet XXZ, basis ("Sx",). The guard passes, ||[H,Px]||=2e-15, and ||[H,Sx_tot]||=3.0. The exact <Px> is 0.189 and METTS gives +-1. The exact <H> is -1.721, and one v3 seed gave -1.341 at 60 samples.

(d) A 3-site boson chain (dim 3) with a pair term g(AA+AdagAdag), basis ("N",). The chain conserves (-1)^N but not N. The guard passes, the exact <P> is 0.0129, and METTS gives +-1 on both backends. Here <H> does not discriminate, since the two sector values are only 0.03 apart.

The boson site tables have no Hermitian non-diagonal name, so on a boson chain with a pair term every basis the guard accepts is frozen in the parity. The default basis ("Sz","Sx") mixes the parity on the spin chains, so the Markov chain itself is right. No test reaches these cases: every frozen case in tests/test_audit_2026_11_21_metts.py is spin 1/2 or spinless fermions.

I reproduced it on d22 against the frozen 6541732e tree, with my own scripts, BLAS pinned and the sweeps pinned (maxm=30, nsweeps=6), over two or three seeds on v3 and "python". The anchor is dense ED by kron in every case: the commutators [H,P]=0 to 1e-14, the U(1) charge not conserved, and the exact thermal <P> and <H>.

Spin-1 E-anisotropy with ("Sz",): <P> = +-1 at stderr 4e-17 to 1.7e-16 on all six runs, against 0.2255 exact. The default basis on the same chain gives -0.075 and +0.256 at stderr 0.066, so the Markov chain mixes when the basis allows it.

S=1 XXZ and the ferrimagnet with ("Sx",): the guard passes for both calls on both backends, while the S=1/2 control is refused. The sampled <Px> is +-1.

Boson pair term with ("N",): the guard passes on both backends, and <P> = +-1.

Attacks that failed:
- Documented boundary. The _check_basis docstring and the Status line of finding 7 do describe the (2O)^2=1 restriction. But there is no NotImplementedError and no "Left open" entry, and the durable rule in .claude/rules/thermal.md says generally "a charge or parity H conserves". So the implementation is narrower than the rule.
- Earlier records. The 2026-10-23 lead "METTS on the spinful fermion chain and on bosons ... was not probed; the guard of finding 1 covers them when the basis is all diagonal" covers only a conserved charge. It does not cover a parity left over when N is broken. No docs/known_issue_*.md file mentions METTS on spin S>1/2 or on bosons.
- Wrong probe. Seeds were varied, the backends agree, and the stderr of 1e-16 is the deterministic signature of freezing. It is not sampling noise.

Size (narrowed). The headline "off by up to 0.30 (6.6%)" came from a 40-sample v3 run. At 150 samples the same P=-1 seeds sit 0.18 to 0.22 off (4.0 to 4.9%). Part of that is ordinary METTS sampling error above the reported stderr: seed 3 is 4.5 sigma from the one-sector value -4.4355. The bias that the freezing itself causes is the one-sector offset, 0.098 to 0.155 (2.1 to 3.4%). Errors of 0.28 to 0.38 in <H> were measured on the S=1 XXZ and ferrimagnet instances, at 60 samples.

Nothing on d22 can be checked on v2 or julia_live, so the guard on julia_live was not run. It is the same Python function, so it should behave the same.

Struck by the reviewer:

- "<H> off by up to 0.30 (6.6%)" as the size of the defect on the spin-1 E-anisotropy chain: that figure came from 40 samples (v3 seed 1, -4.290). At 150 samples the same seed gives -4.407 (0.18 off, 4.0%). The part caused by the freezing is the one-sector offset, 0.098 to 0.155 (2.1 to 3.4%). The rest is sampling error above the reported stderr. Larger <H> errors (0.28 to 0.38) do occur, on the S=1 XXZ and ferrimagnet instances with ("Sx",).
- The suggested fix's claim that one rule exp(i pi (O_k - lambda_min)) "covers spin S, mixed spin chains and the boson N" in full: it misses a conserved Z_m with m>2. See the S=3/2 Z3 case in new_candidates.

**Suggested fix** (hunter): Build the parity of each basis name site by site from its spectrum rather than from 2O. When the eigenvalues of O_k are spaced by integers, take p_k = exp(i pi (O_k - lambda_min,k)), which is diagonal with entries +-1 in the eigenbasis of O_k. On spin 1/2 this is 2O up to a phase, so one rule covers spin S, mixed spin chains and the boson N. Use p_k = 1 on a site where O_k is a multiple of the identity, and skip the name when its spacing is not an integer. Feed p to the existing frozen_by and _parity_conserved (the factor-by-factor commute/anticommute proof works unchanged on these p_k). Also add the boson parity (-1)^Nb on "Nb" sites next to the "Nf" branch. Since every Hermitian boson name is diagonal, that refuses METTS on every boson chain whose H conserves (-1)^N but not N, with a message saying no boson basis mixes it, as the fermion branch does. No returned number of a correct call changes. A call that returned a frozen average now raises ValueError, which needs a ledger entry like finding 6's, and new FROZEN cases (S=1 E-anisotropy with ("Sz",), S=1 XXZ with ("Sx",), the ferrimagnet, a boson pair term with ("N",)) in tests/test_audit_2026_11_21_metts.py.

**Reviewer on the fix**: I agree with the direction: build the symmetry from the spectrum of each basis name and not from 2O. But the suggested Z2 rule is superseded, because it is still too narrow. With p_k = exp(i pi (O_k - lambda_min)), a conserved Z_m with m>2 is still missed. Example: spin 3/2 with a cubic term K(S+^3+S-^3) conserves exp(2 pi i Sz_tot/3) but not exp(i pi Sz_tot). There ("Sz",) passes the guard on both backends and freezes on v3 at <H> = -6.16, -7.41 and -6.14 for an exact -7.12; the default basis gives -7.08 and -7.23.

The better fix is one rule for U(1) and every Z_m:
1. For each basis name with an integer-spaced spectrum, work in its eigenbasis.
2. Split each one-site factor of every term of H into blocks that shift the eigenvalue by a definite integer.
3. Take m as the gcd of the total shifts the terms can produce.
4. m=0 is a conserved U(1), already caught by the charge loop. m>=2 is a conserved Z_m, so refuse. m=1 is fine.

This covers spin 1/2 (it reproduces today's parity loop), spin S, mixed chains, bosons (N with a pair term gives m=2) and the Z3 case, with no "Nb" special case. Check it on at least four cases: m=2 on the E-anisotropy with ("Sz",), m=3 on the cubic term, m=2 on the boson pair term, and m=1 (no refusal) on the default basis.

The suggested refusal of METTS on every boson chain whose H conserves (-1)^N but not N is a capability removal, not a mechanical consequence of the fix. The fermion refusal was the author's pick, so this one needs the author's pick too. One alternative to offer: add a Hermitian non-diagonal boson name (a quadrature, A+Adag) to the site tables on v3, "python" and julia_live. Then the refusal message can name a basis that mixes the parity, as the spin message does.

The ledger entry and the new FROZEN tests (S=1 E-anisotropy, S=1 XXZ ("Sx",), the ferrimagnet, the boson pair term, and the S=3/2 Z3 case) stand as suggested.

Other defects the reviewer met:

- The METTS guard also misses a conserved Z_m with m>2, which the suggested Z2 fix would miss too. A spin-3/2 chain (3 sites) with H = Heisenberg + 0.3(S+^3 + S-^3) + 0.2 Sz conserves exp(2 pi i Sz_tot/3) (||[H,Z3]|| = 1.1e-14) but not Sz_tot (||[H,Sztot]|| = 52.9). With basis_ops=("Sz",), mettsvev._check_basis passes for both callers on v3 and "python". On v3 at T=0.5 (60 samples, maxm=30, nsweeps=6) the three seeds gave <Sztot^2> = 1.624 +- 0.114, 2.787 +- 0.023 and 1.576 +- 0.103, and <H> = -6.160 +- 0.023, -7.411 +- 0.013 and -6.139 +- 0.025, against an exact <Sztot^2> = 2.5636 and <H> = -7.1211 from dense ED by kron. That is up to 0.98 (14%) off in <H>, at 40 of its own stderr. The default basis ("Sz","Sx") gives <H> = -7.079 +- 0.057 and -7.227 +- 0.033, so it mixes. Same root cause as this finding (src/dmrgpy/vevtk/mettsvev.py:196-205). It should go into the same fix as a gcd-of-shifts rule, and not into a separate record entry, unless the record wants the Z3 case visible as its own test. Scripts: <scratch>/review/nov21-fixes-1/r_z3.py and r_ferri.py.

### 7. An ED state carries the sector it was solved in (wf.MBO.conserved_sector), but neither the ED vev(wf=) nor chain.save_state() compares it with the chain's current sector. After set_conserved_sector() moves the chain to a sector of equal dimension (Sz=+2 to Sz=-2, 15 states each on 6 spins), the state is read silently in the wrong basis: <H> = -0.7996229654 against the state's own ED energy -1.5931124464 (50% off), and <Sz_tot> = -1 against +1.

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `session-state` &middot; cluster `edstate-3`

**Status**: FIXED in `8f54d199` and `b0c8b581`. `EDchain.state_vector` refuses an ED state of another sector in `vev`, `exponential`, `set_gs`, the correlator's `wf0=` and `EDOperator*State`; `State.dot` is exactly 0 between two sectors of the same charges (it was 0.439) and raises between a sector and the full space; `save_state` writes the state's own sector. Pinned by `tests/test_audit_2026_12_06_edstate.py`.

**Where**: src/dmrgpy/edtk/edchain.py:262-263 (EDchain.vev, the wf= branch: State(wf,self).v takes the vector without comparing wf.MBO.conserved_sector with self's); src/dmrgpy/statefile.py:106-110 (save_state: sector=_sector(chain if chain is not None else wf.MBO), and sites from the chain, so the header records the chain's current sector rather than the state's); src/dmrgpy/statefile.py:222-237 (_load_ed accepts it, because the dimension check is the only check on the vector itself)

Expected: a vector built in sector Sz=+2 is either measured as a Sz=+2 state or refused. The information is there, because the ED State keeps the ED object that built it, and p6 prints wf.MBO.conserved_sector == {'Sz': 2} after the chain moved. What happens: (1) sc.vev(op, wf=wf, mode='ED') on the moved chain restricts op to the Sz=-2 basis and contracts it with the Sz=+2 coefficients. Since both sectors have dimension 15, no shape error fires and the result is the energy of a different, unphysical state: -0.7996229654 instead of -1.5931124464, with <Sz_tot> = -1.0000. (2) sc.save_state(wf, name) writes header sector {'Sz': -2} for this vector. A fresh chain set to the header's sector loads it with no complaint and gives the same wrong -0.7996229654 and -1.0000. wf.save(name), which falls back to wf.MBO, writes {'Sz': 2} and loads back with the exact -1.5931124464 and +1.0000. So the defect is in using the chain where the state's own object is the authority. Equal dimensions are not exotic: Sz=+k and -k always match, and so do Nf=k and Nf=n-k. A loop over sectors on one chain that keeps the states and saves or measures them at the end hits this. The MPS side is not affected: on v3 and 'python' the saved arrays come back right (-1.5931124464, +1.0000 on every write/read pair), and only the informational MPS header records the wrong sector ({'Sz': -2}, or None after clearing), which _load_mps never reads. Why the tests pass: test_ed_state_round_trip and test_ed_state_of_a_sector_needs_the_same_sector, and the caad52c3 test of the ED vev(wf=), all solve, save and measure inside one sector. The dimension check in _load_ed catches a move between sectors of different dimension, so only the equal-dimension case is silent. Found by p7 (the root, in EDchain.vev) and p6 (the save_state consumer, with the wf.save() contrast and the MPS half).

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/session-state/p7_ed_vev_other_sector.py ; <scratch>/d22run.sh night <scratch>/hunt/session-state/p6_sector_after_switch.py   (d22, frozen 6541732e at <d22-tree>, BLAS pinned)
```

```python
# ---- p7_ed_vev_other_sector.py
# Does the ED vev of the chain read a state of another sector of equal
# dimension after set_conserved_sector() moved the chain?
import warnings, numpy as np
warnings.simplefilter("ignore")
from dmrgpy import spinchain
n = 6
sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
h = h + 0.4*sum(sc.Sz) + 0.3*sc.Sz[0]*sc.Sz[2]
sc.set_hamiltonian(h)
sc.set_conserved_sector(Sz=2); wf = sc.get_gs(mode="ED"); E2 = sc.gs_energy(mode="ED")
print("in Sz=+2: E0 = %.10f, vev(H, wf) = %.10f" % (E2, sc.vev(h, wf=wf, mode="ED").real))
sc.set_conserved_sector(Sz=-2)
for name, op in [("H", h), ("Sz_tot", sum(sc.Sz))]:
    try:
        print("after the move to Sz=-2: vev(%s, wf=old) =" % name, sc.vev(op, wf=wf, mode="ED"))
    except Exception as ex:
        print("after the move to Sz=-2: vev(%s, wf=old) raises %s: %s" % (name, type(ex).__name__, str(ex)[:200]))

# ---- p6_sector_after_switch.py
# A state solved in sector Sz=+2, saved after the chain moved to Sz=-2 (or
# cleared its sector). ED: chain.save_state vs wf.save. MPS: v3 and python.
import warnings, numpy as np
warnings.simplefilter("ignore")
from dmrgpy import spinchain, statefile
n = 6
def chain(iv="python"):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + 0.4*sum(sc.Sz) + 0.3*sc.Sz[0]*sc.Sz[2]
    sc.maxm, sc.nsweeps = 40, 20
    sc.set_hamiltonian(h)
    return sc, h
ref, _ = chain(); ref.set_conserved_sector(Sz=2); E2 = ref.gs_energy(mode="ED")
print("ED E0 in Sz=+2 (2*Sz units): %.10f" % E2)
# ED, the two writers
sc, h = chain()
sc.set_conserved_sector(Sz=2); wf = sc.get_gs(mode="ED")
sc.set_conserved_sector(Sz=-2)
sc.save_state(wf, "ed_chain"); wf.save("ed_bare")
for f in ["ed_chain", "ed_bare"]:
    hdr = statefile.read_header(f)["sector"]
    fr, hf = chain(); fr.set_conserved_sector(**hdr)
    b = fr.load_state(f)
    print("ED  %-8s header %s: <H> = %.10f, <Sz_tot> = %+.4f" % (f, hdr, fr.vev(hf, wf=b, mode="ED").real,
          fr.vev(sum(fr.Sz), wf=b, mode="ED").real))
# MPS
for iv in [3, "python"]:
    for after in [dict(Sz=-2), dict()]:
        sc, h = chain(iv)
        sc.set_conserved_sector(Sz=2); sc.gs_energy(); wf = sc.get_gs()
        sc.set_conserved_sector(**after)
        try:
            sc.save_state(wf, "mps")
        except Exception as ex:
            print("MPS iv=%-6s after %-10s: save raises %s: %s" % (iv, after, type(ex).__name__, str(ex)[:120])); continue
        hdr = statefile.read_header("mps")["sector"]
        for ivr in [3, "python"]:
            fr, hf = chain(ivr)
            b = fr.load_state("mps")
            nrm = b.dot(b).real
            print("MPS write=%-6s after %-10s header %s read=%-6s: <H> = %.10f, <Sz_tot> = %+.4f" % (
                iv, after, hdr, ivr, fr.vev(hf, wf=b).real/nrm, fr.vev(sum(fr.Sz), wf=b).real/nrm))
```

Observed:

```
# p7
in Sz=+2: E0 = -1.5931124464, vev(H, wf) = -1.5931124464
after the move to Sz=-2: vev(H, wf=old) = (-0.7996229653574787+0j)
after the move to Sz=-2: vev(Sz_tot, wf=old) = (-0.9999999999999998+0j)

# p6
ED E0 in Sz=+2 (2*Sz units): -1.5931124464
ED  ed_chain header {'Sz': -2}: <H> = -0.7996229654, <Sz_tot> = -1.0000
ED  ed_bare  header {'Sz': 2}: <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=3      after {'Sz': -2} header {'Sz': -2} read=3     : <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=3      after {'Sz': -2} header {'Sz': -2} read=python: <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=3      after {}         header None read=3     : <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=3      after {}         header None read=python: <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=python after {'Sz': -2} header {'Sz': -2} read=3     : <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=python after {'Sz': -2} header {'Sz': -2} read=python: <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=python after {}         header None read=3     : <H> = -1.5931124464, <Sz_tot> = +1.0000
MPS write=python after {}         header None read=python: <H> = -1.5931124464, <Sz_tot> = +1.0000

(p3, an earlier run of the same scenario as a loop over sectors that saves at the end, gave: wf(+2).MBO.conserved_sector after the loop: {'Sz': 2}; file gs_+2 header sector: {'Sz': -2}; load gs_+2 on a chain in {'Sz': -2}: <H> = -0.7996229654 (ED E0 of the state saved: -1.5931124464), <Sz_tot> = -1.0000 (should be +1.0))
```

**Reviewer (CONFIRMED, NARROWED)**: An ED State keeps the ED object it was solved on (wf.MBO), and so the sector it lives in, but EDchain.vev's wf= branch (src/dmrgpy/edtk/edchain.py:262-263, `State(wf,self).v`) takes only the vector and contracts it with the operator restricted to the chain's current sector. statefile.save_state (src/dmrgpy/statefile.py:106-110) also writes the chain's sector into the header of an ED file, not the state's. When set_conserved_sector() moves the chain to a sector of the same dimension (Sz=+k to Sz=-k, Nf=k to Nf=n-k), both paths read the vector in the wrong basis with no error. On 6 spins, the Sz=+2 ground state (exact E0 = -1.5931124464, <Sz_tot> = +1) is measured after the move to Sz=-2 as <H> = -0.7996229654 and <Sz_tot> = -1. On a 6-site spinless fermion chain, the Nf=2 ground state (E0 = -2.8729392985) is measured after the move to Nf=4 as <H> = +1.2270940407 and <N> = 4. sc.save_state(wf) after the move writes header {'Sz': -2}, and a fresh chain in that sector loads the file and gives the same wrong -0.7996229654 and -1. wf.save() takes the sector from wf.MBO, writes {'Sz': 2} and loads back exactly. The size of the error is not a property of the defect: the vector is reinterpreted as an unrelated state of the other sector, so any value in that sector's spectrum range can come out. The MPS path is not affected numerically. On v3 and "python" every write and read pair gives back -1.5931124464 and +1. Only the informational MPS header records the chain's sector, and _load_mps never reads it. A move between sectors of different dimension is not silent: it raises a raw ValueError from matmul ("dimension mismatch ... (k=20),(k=15,1?)").

I ran the hunter's p7 and p6 unchanged on d22 against the frozen 6541732e. I also ran my own r8, r9 and r10. Before that I checked with `git diff --stat 6541732e a5e907fd` that neither edtk/edchain.py nor statefile.py changed since the audited commit, so the line references hold. All numbers reproduce to the last digit.

The anchor is independent of the chain. wf.MBO.vev(H, wf=wf), the state's own ED object, gives -1.5931124464, equal to the Sz=+2 ED E0. The chain's vev gives -0.7996229654. r8 also prints that wf.MBO is a different object from the chain's ED object, with sector {'Sz': 2} against {'Sz': -2}, so the information needed for a check is there. The fermion case (Nf=2 read as Nf=4) confirms the Nf=k against Nf=n-k half of the claim.

Intended or documented? No. The guide (docs/guide/solver.md:169-171) says "An ED state loads on a chain with the same conserved sector", and _load_ed enforces that, but only against the header. The guide also points users to sc.save_state for ED states, which is the writer that records the wrong sector. Nothing in session.md, the known_issue files, the Left open sections or KNOWN_DISAGREEMENTS covers this. Both commits involved (caad52c3, the ED vev(wf=), and e7586aa4, statefile) are inside the hunt window.

Probe problems? None. This is ED, so there are no sweeps and no random start.

Internal inconsistency. EDchain.applyoperator and State.__rmul__ keep the state's own MBO, because State(State,...) keeps v.MBO, and they give the right -1.5931124464 (r9). Only the vev branch drops the MBO and keeps the bare vector.

Control (r10). If the Hamiltonian is replaced and the sector is kept, the ED object is rebuilt, so wf.MBO is not the chain's object. The chain's vev and wf.MBO.vev then agree, -1.5892721952 both times. So the defect is a sector mismatch, not a change of object.

Struck by the reviewer:

- _load_ed (statefile.py:222-237) as a defect site: it does the right thing. It compares the header's sector with the chain's and then the dimension. It only accepts a header that save_state wrote wrong, so the fix belongs in save_state and not in _load_ed.
- '50% off' as the size of the defect: the -0.7996 against -1.5931 is exact for this model, but the error is a reinterpretation of the vector in an unrelated basis, and its size depends on the model and the basis ordering (on the fermion chain the sign of the energy flips: +1.227 against -2.873). The size is arbitrary and not a measured property.
- The MPS header recording the chain's sector ({'Sz': -2}, or None after clearing) as part of the defect: this is cosmetic, because _load_mps never reads it and the guide says a sector MPS is saved in its dense form. Correcting it is optional and changes no number.

**Suggested fix** (hunter): Make the state's own ED object the authority for its sector. In EDchain.vev's wf= branch, and in every other place that turns a caller's State into a vector of the chain (State(wf,self)), compare the two sectors. When wf is a State whose MBO.conserved_sector differs from self.conserved_sector, raise ValueError naming both sectors. Only a bare ndarray, which has no sector of its own, should be taken by dimension alone. In statefile.save_state, for an ED state, take the sector from wf.MBO and refuse when the chain is given and its sector differs. Record the MPS header's sector from the state too, or drop it, since _load_mps does not read it. No correct call changes its numbers. A call that measured a state of another equal-dimension sector now raises instead of returning a wrong value.

**Reviewer on the fix**: I agree with the direction, the state's own ED object as the authority for its sector, with two corrections.

First, compare the sector dicts (statefile._same_sector, which treats None and {} as equal and compares as floats), never the object identity. set_hamiltonian() calls restart(), which rebuilds the ED object. r10 shows a state solved under H1 and measured under H2 in the same sector: wf.MBO is not the chain's object, and the answer is correct (-1.5892721952 both ways). An `is` check would refuse a correct call.

Second, raising is one of two correct options in EDchain.vev. The other is to measure in the state's own basis, with wf.MBO.MO2matrix(op), which is what applyoperator and State.__rmul__ already do and which gives the exact -1.5931124464. That is correct whenever op conserves the charge, and the chain's sector guard demands that anyway. Raising ValueError naming both sectors is the safer and simpler choice, and it is consistent with _load_ed's refusal. Either way, the different-dimension case should get the same clear message instead of the raw matmul ValueError it gives now. A bare ndarray, which has no sector, stays accepted by dimension.

For save_state on an ED state, the minimal fix is to always take the sector from wf.MBO, as wf.save() already does, with no refusal needed: the header then says the truth, and _load_ed's existing check does the rest. Refusing when the chain's sector differs is optional on top of that. The MPS header change is cosmetic and changes no number.

The fix as written ("every place that does State(wf,self)") covers vev and EDchain.overlap. It does not cover State.dot, which compares no sector at all (see new_candidates), so the sector check should sit in State itself (dot, and a helper that vev and overlap call), not only at the State(wf,self) call sites. A regression test: solve in Sz=+2, move to Sz=-2, then (a) vev(H, wf=old, mode="ED") raises, or equals the Sz=+2 energy if the measure-in-own-basis option is taken, (b) save_state then load on a chain in Sz=+2 gives E0, (c) the Nf=2 to Nf=n-2 version on a fermion chain. No correct call changes its numbers.

Other defects the reviewer met:

- State.dot (src/dmrgpy/edtk/edchain.py, class State), and so EDchain.overlap (edchain.py:339, `State(wf1,self).dot(State(wf2,self))`), contract two ED vectors without comparing their sectors. The ground states of two different sectors of equal dimension are orthogonal, so their exact overlap is 0. On 6 spins, the ground states of Sz=+2 and Sz=-2 (15 states each) give |wa.dot(wb)| = 0.439084 and |chain.get_ED_obj().overlap(wa,wb)| = 0.439084 (r9, d22, frozen 6541732e). This path involves no chain sector at all, so a fix placed only at State(wf,self) misses it. The correct answer across sectors is exactly 0, so the fix can return 0 when the two MBO sectors differ (compared by _same_sector), rather than raise. MEDIUM: a silent wrong number in a fidelity or orthogonality check across sectors. Same root as the main finding (the ED State's sector is never read), so it can go into the same fix and the same test.
- LOW, and probably a member of an already recorded class. sc.vev(h, wf=ed_state) without mode="ED", on an itensor_version="python" chain whose state came from get_gs(mode="ED"), fails with AttributeError: 'State' object has no attribute 'cpp_handle' (r8, d22). The dispatch follows the chain's mode instead of the kind of the wavefunction (the docs/development.md 4.10 pattern), and the exception type is not a ValueError or TypeError naming the problem. docs/audit_2026_09_hole_hunt.md:1080-1096 records the same AttributeError for get_rdm, overlap and aMb after the v3 ns<3 ED fallback, so this is a further instance of that class and not a new mechanism. A fix would dispatch vev(wf=) on mpsalgebra.wavefunction_mode(wf) when wf is given.

### 8. When MPSSum.norm2() falls back to the exact sum, it truncates the contracted state to the chain's maxm without checking what the truncation loses: a pair value accurate to 4e-9 to 2.6e-8 is replaced by one that is 3% to 23% wrong (10 spins, maxm=8, python and v3, 3 seeds each).

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `mps-sum-esr` &middot; cluster `mpssum-1`

**Status**: FIXED in `5c2efc15`, NUMBERS CHANGE. The fallback forms the exact sum with maxm lifted to the sum of the bond dimensions and cutoff 0 (`MPSBasis.exact_sum`), so nothing is truncated: on 10 spins at maxm=8 it is 2e-12 off on `"python"` and 8e-11 on v3, against 3e-2 to 2.3e-1 before; `info["truncation_error"]` is new. Pinned by `tests/test_audit_2026_12_06_mpssum.py`.

**Where**: src/dmrgpy/mpssum.py:632-663 (MPSSum._quadratic, the fallback branch), src/dmrgpy/mpssum.py:424-458 (MPSBasis.contract, method="exact" at c.maxm), src/dmrgpy/mpssum.py:42-44 (module docstring)

Expected: MPSSum promises that nothing is truncated to maxm. When the pair overlaps lose more than tol to cancellation, _quadratic switches to contract(method="exact") and warns that it did so, and the switch should give a better number. What happens: the switch is decided only by the cancellation estimate. The contraction sum_mps_weighted(method="exact") is truncated once to the chain's maxm and cutoff, and nobody measures what that discards. For a sum whose result needs a bond larger than maxm, which is the normal case for a sum of states that are each already at maxm, the fallback returns a strongly truncated norm. The repro builds x = (b - a)/eps with b = a + eps (c1 + c2), eps = 1e-4, from random MPS of bond 8 at maxm=8. The anchor is ||c1+c2||^2 from the exact overlaps of c1 and c2, which involve no cancellation. The pair route is 4.1e-9 to 2.8e-8 off with an estimate of 1.8e-7. The fallback is 3.2e-2 to 5.9e-2 off on python and 0.13 to 0.23 off on v3. The contracted state has bond 8, while the bond of b is 24. A control with sc.maxm=32 on the same sums gives errors of 3e-14 to 4e-11, which also validates b and the anchor, so the whole error comes from the truncation at maxm. The warning says "switched to the contracted exact sum ... truncated once to maxm", so the user is told the cancellation was repaired, and info['fallback']='exact sum' carries no truncation error. By reading, expectation() and matrix_element(ket=None) take the same branch; I measured only norm2(). Exposure is the public chain.mps_sum API only. A grep of src/ finds no internal caller of norm2/norm/expectation on an MPSSum, and the ESR route reads basis.matrix and gram, never _quadratic. Why the tests pass: test_norm_falls_back_to_the_exact_sum (tests/test_mpssum.py, _floor_case) builds bond-4 states on a chain with maxm=64, so its contraction never truncates.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/mps-sum-esr/fallback_trunc.py
```

```python
"""MPSSum.norm2 fallback: does the switch to contract(method="exact")
truncate to maxm, and is the result worse than the pair value it replaced?
x = (b - a)/eps with b = a + eps (c1 + c2), so x = c1 + c2 exactly.
Anchor: ||c1 + c2||^2 from the exact overlaps of c1 and c2 (no cancellation)."""
import warnings
import numpy as np
from dmrgpy import spinchain, mpssum
from dmrgpy.mps import MPS

def rnd(sc):
    s = sc._session
    w = MPS(sc, cpp_handle=s.random_mps()).copy()
    return w*(1./np.sqrt(abs(sc.overlap(w, w))))

for iv in ("python", 3):
    for seed in (1, 2, 3):
        np.random.seed(seed)
        n, m = 10, 8
        sc = spinchain.Spin_Chain([2]*n, itensor_version=iv)
        sc.set_hamiltonian(sum(sc.Sz))
        sc.maxm, sc.nsweeps, sc.cutoff = m, 4, 1e-14
        s = sc._session
        s.set_sweep_params(m, 4, 1e-14, 0.)
        a, c1, c2 = rnd(sc), rnd(sc), rnd(sc)
        eps = 1e-4
        # b formed exactly at a large maxm
        s.set_sweep_params(4*m, 4, 1e-16, 0.)
        b = MPS(sc, cpp_handle=s.sum_mps_weighted(
            [a.cpp_handle, c1.cpp_handle, c2.cpp_handle], [1., eps, eps],
            method="exact")).copy()
        s.set_sweep_params(m, 4, 1e-14, 0.)
        ref = np.real(sc.overlap(c1, c1) + sc.overlap(c2, c2)
                      + 2*np.real(sc.overlap(c1, c2)))
        # b - a - eps(c1+c2) residual of b itself (exact anchor of b)
        x = sc.mps_sum([b, a], [1/eps, -1/eps])
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            v, info = x.norm2(info=True)
        pair, pinfo = x.norm2(info=True, tol=1.0)
        print("iv=%s seed=%d ref=%.10f fallback=%.10f (rel err %.2e, %s) "
              "pair=%.10f (rel err %.2e, est %.2e) warned=%d"
              % (iv, seed, ref, v, abs(v-ref)/ref, info["fallback"], pair,
                 abs(pair-ref)/ref, pinfo["relative_error"], len(wl)))
        if wl:
            print("  warning:", str(wl[0].message)[:240])
        y = x.contract(method="exact")
        bonds = lambda w: max(np.asarray(A).shape[2] for A in s.mps_site_arrays(w.cpp_handle))
        print("  bonds: a %d c1 %d b %d contracted-at-maxm %d" % (bonds(a), bonds(c1), bonds(b), bonds(y)))
        # control: same sum, maxm=32 so the contraction truncates nothing
        sc.maxm = 32
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            v32, i32 = x.norm2(info=True)
        sc.maxm = m
        print("  control maxm=32: fallback=%.10f rel err %.2e (%s)" % (v32, abs(v32-ref)/ref, i32["fallback"]))
```

Observed:

```
iv=python seed=1 ref=1.9698218775 fallback=1.8528650039 (rel err 5.94e-02, exact sum) pair=1.9698219148 (rel err 1.89e-08, est 1.80e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.8e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=1.9698218775 rel err 2.43e-12 (exact sum)
iv=python seed=2 ref=2.0535632126 fallback=1.9884365593 (rel err 3.17e-02, exact sum) pair=2.0535632211 (rel err 4.13e-09, est 1.73e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.7e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=2.0535632126 rel err 4.82e-13 (exact sum)
iv=python seed=3 ref=1.9222688164 fallback=1.8094313760 (rel err 5.87e-02, exact sum) pair=1.9222687661 (rel err 2.62e-08, est 1.85e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.8e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=1.9222688164 rel err 3.08e-14 (exact sum)
iv=3 seed=1 ref=1.9704690748 fallback=1.6053209656 (rel err 1.85e-01, exact sum) pair=1.9704690203 (rel err 2.77e-08, est 1.80e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.8e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=1.9704690748 rel err 1.33e-11 (exact sum)
iv=3 seed=2 ref=2.0017725961 fallback=1.7457373687 (rel err 1.28e-01, exact sum) pair=2.0017726092 (rel err 6.56e-09, est 1.77e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.8e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=2.0017725961 rel err 2.99e-11 (exact sum)
iv=3 seed=3 ref=2.0711885121 fallback=1.5878437463 (rel err 2.33e-01, exact sum) pair=2.0711885554 (rel err 2.09e-08, est 1.72e-07) warned=1
  warning: MPSSum.norm2: the pair overlaps of this sum lose about 1.7e-07 of the result to the cancellation of its coefficients (estimate), above tol=1e-08; switched to the contracted exact sum, contract(method="exact"), truncated once to maxm
  bonds: a 8 c1 8 b 24 contracted-at-maxm 8
  control maxm=32: fallback=2.0711885122 rel err 3.65e-11 (exact sum)
```

**Reviewer (CONFIRMED, NARROWED)**: MPSSum._quadratic (src/dmrgpy/mpssum.py:632-663) switches to contract(method="exact") whenever the cancellation estimate of the pair route is above tol. It never checks whether the truncation of that contraction to the chain's maxm and cutoff loses more than the cancellation it replaces. The truncation error is not measured, not compared with the estimate, and not reported in info. When the summed state needs a bond above maxm, which is the normal case for a sum of states that are each already at maxm, the switch replaces a pair value that is good to 4e-9 to 4e-8 with one that is wrong by several percent. Measured on 10 spins with maxm=8, random bond-8 states and x=(b-a)/eps with b=a+eps(c1+c2), eps=1e-4, against the cancellation-free anchor ||c1+c2||^2 from exact overlaps: norm2() is 3.2e-2 to 5.9e-2 off on "python" and 0.15 to 0.18 off on v3 in my run (0.13 to 0.23 in the hunter's run, since v3's random start does not follow the numpy seed). expectation() goes through the same branch: <x|H|x>/<x|x> with H=sum Sz+0.7 sum Sx is 9e-4 to 4.2e-2 off in absolute terms, while the pair value is 4e-9 to 3e-8 off. The relative discarded weight of the truncated contraction equals the norm error, 3e-2 to 1.8e-1. With maxm=32 the same fallback is 1e-11 to 3e-14 off, so the whole error comes from the truncation at maxm. Exposure is the public chain.mps_sum API only. No internal caller of norm2, norm, expectation or matrix_element on an MPSSum exists in src/. The tests pass because tests/test_mpssum.py runs the fallback at maxm=64 on bond-4 states, where the contraction truncates nothing.

I reproduced it on d22 against the frozen 6541732e tree, with the hunter's script plus an expectation() check and a measurement of the discarded weight (<scratch>/review/mps-sum-esr-1/probe.py). The "python" numbers match the hunter's to every digit. The v3 numbers differ in size because v3's random_mps does not follow np.random.seed. The defect holds on all 3 seeds of both backends.

Then I tried to refute it. The truncation itself is documented. The module docstring says: "The contraction for the fallback is truncated once to the chain's maxm and cutoff, as every exact sum of the sessions is: it trades the cancellation for the truncation error of one SVD sweep." The warning text ends with "truncated once to maxm", and the guide (docs/guide/operators.md) says the method switches "to the contracted sum" and warns. So the bare fact that the fallback truncates is intended and not a hole. What is not documented, and not defensible, is that the trade is made blind: the switch is decided on the cancellation estimate alone, and the truncation error that is paid for it is neither measured nor reported. Here it is 6 orders of magnitude larger than the error the switch was meant to remove. This goes against the package principle that an uncertified result is returned and warned with its certificate. It is also the dispatch pattern of development.md 4.10: a decision taken before the information that should inform it.

The probe holds up. The anchor is independent of both routes, since it uses exact overlaps of c1 and c2 with no cancellation. The maxm=32 control reproduces the anchor to 1e-11 or better, which validates b and the anchor. maxm=8 is the guide's own example value ("a bond dimension that truncates"). The trigger itself is legitimate, because the pair error (4e-9 to 4e-8) is about at tol=1e-8 and the estimate is 1.8e-7. Only the replacement is wrong. No rule file, known_issue, Left open entry or KNOWN_DISAGREEMENTS entry covers this, and .claude/rules/mps-algebra.md does not mention MPSSum.

Struck by the reviewer:

- "MPSSum promises that nothing is truncated to maxm" read as a promise that the fallback breaks: the module docstring states explicitly that the fallback contraction is truncated once to maxm and cutoff, as a deliberate trade, so the truncation itself is documented behaviour. The defect is that the trade is never checked, not that it exists.
- "The user is told the cancellation was repaired": the warning literally says "truncated once to maxm". The real gaps are that nothing quantifies the truncation and info['fallback'] carries no truncation error. The message is incomplete, not false.
- The v3 range 0.13 to 0.23: v3's random start is not seeded by numpy, so this range is one draw. My run gives 0.15 to 0.18. The record should state 'roughly 0.1 to 0.2 on v3' rather than the exact range.

**Suggested fix** (hunter): Make the fallback contraction exact against truncation as well. Contract with maxm lifted to the sum of the bond dimensions of the states in the support, with cutoff 0, as check_bicgstab and vev.energy_variance already lift the cap. EXACT_SUM_MAX=16 already bounds that cost. If that is too expensive, measure the discarded weight of the one truncating sweep and keep the pair value, with a warning, whenever the truncation error exceeds the cancellation estimate it was meant to beat. Report the truncation in info either way. This changes returned numbers for every norm/expectation call that currently falls back while truncating (by 3% to 23% in the repro); calls whose contraction fits under maxm do not move.

**Reviewer on the fix**: I agree with the direction, and the order of the two options should be swapped. Lifting maxm to the sum of the bond dimensions with cutoff 0 makes the fallback exact. But EXACT_SUM_MAX=16 states at maxm=128 gives a bond of 2048, which is a heavy per-site SVD for a call that is supposed to be a cheap norm. The fix that should come first is to measure, and the second is to lift. Run the one truncating sweep at a lifted cap, for example min(sum of the bonds, a few times maxm), and get its discarded weight. Keep the contracted value only when that relative truncation loss is below the cancellation estimate it was meant to beat. Otherwise return the pair value and warn with both numbers. Put the truncation loss in info, for example info['truncation_error'], next to 'error'. The module docstring sentence "it trades the cancellation for the truncation error of one SVD sweep" then has to say the trade is checked. The regression test should run the fallback at a maxm that truncates, for example the 10-spin maxm=8 case above, and assert against the c1+c2 anchor. A note on the anchor: as a measured certificate, the discarded weight of the contraction matched the norm error here to all printed digits (5.94e-2 and 5.94e-2, 1.83e-1 and 1.83e-1). This changes returned numbers, so it needs an entry in docs/numerical_changes.md.

### 9. get_charge_gap() never terminates on ED when N+1 is out of reach (a chain in a conserved sector: 7336 penalty doublings in 80 s and still looping), and elsewhere it fails only after about 1020 solves with a different error on each backend. On v3 that error is an uncatchable SIGABRT that kills the process.

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `backend-parity` &middot; cluster `misc-1`

**Status**: FIXED in `81e0a759` and `032cc3e0`. `get_charge_gap` refuses a non-integer `d` and an N+d out of range with `ValueError` before any solve, solves the shifted sector directly when a sector is set (0.802445 on ED, v3 and `"python"` for the 7-site chain at Nf=3, where ED hung and v3 aborted), and bounds its penalty at 4 times the scale of H with a `RuntimeError`. Pinned by `tests/test_audit_2026_12_06_misc.py`.

**Where**: src/dmrgpy/gap.py:4-27 (sector_gap: `while True: ... lagrange *= 2`, no bound, no check that the target is reachable or that a sector fixes A); src/dmrgpy/fermionchain.py:75-77 and 459-461 (get_charge_gap, which passes the sector charge sum(N) as A)

Expected: on a chain whose conserved sector fixes N, get_charge_gap() either answers E0(N+1)-E0(N) by solving in the neighbouring sector, or refuses. When N+1 does not exist, for example a completely filled chain, it refuses. The answer and the refusal should be the same on every backend.

What happens: sector_gap copies the chain and adds lagrange*(A-<A>-d)^2 to H. While <A> is not within 0.1 of the target, it doubles lagrange with no bound. In a sector Nf=3 the penalty cannot move N, and with N=5 on 5 sites N=6 does not exist, so the test never passes. lagrange overflows to inf after about 1020 doublings.
- Case (a), sector Nf=3 on 7 sites: ED never ends (7336 solves in 80 s, still looping). v3 raises RuntimeError("Error condition in diagHermitian") after 1022 solves in this run, and in another run of the same script the v3 process was killed by SIGABRT ("Zero norm", mps/mps.cc), since its random start is not seeded. "python" raises RuntimeError after 48 solves, and its message advises raising the charge penalty, which cannot help.
- Case (b), filled chain without a sector: ED raises ValueError (infs or NaNs) after 1021 solves. "python" raises LinAlgError after 1019 solves. v3 aborts the process with SIGABRT "Zero norm".

The anchor is the same chain without the sector, which answers 0.802445 on ED in 2 solves. One input gives a hang, an abort and four different exception types, against the principle that v3 and "python" raise the same types and that an input out of reach falls back or refuses with a warning. There is no silent wrong number.

Why it survived: get_charge_gap is UNLISTED in capabilities.py, so no conformance probe runs it, and the existing uses (examples/fermion_models/charge_gap) call it on reachable targets without a sector. I found no record of the unbounded doubling in docs/audit_*.md. The 2026-09 hunt noted sector_gap's e1 (penalized H) but did not run it.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/backend-parity/f2_chargegap.py
```

```python
# get_charge_gap() when N+1 cannot be reached by gap.sector_gap's penalty:
# (a) a conserved sector Nf=3 fixes N; (b) a completely filled chain.
# The penalty is doubled with no bound; count the ground-state solves.
import numpy as np, warnings, sys, signal, time
sys.stdout.reconfigure(line_buffering=True)
warnings.simplefilter("ignore")
from dmrgpy import fermionchain
class Stop(Exception): pass
def alarm(*a): raise Stop()
signal.signal(signal.SIGALRM,alarm)
def build(b,N,mu,sector):
    fc=fermionchain.Fermionic_Chain(N)
    if b=="ED": fc.mode="ED"
    elif b=="python": fc.setup_python()
    else: fc.setup_cpp(version=3)
    fc.maxm=30; fc.nsweeps=8
    h=0
    for i in range(N-1): h=h+fc.Cdag[i]*fc.C[i+1]+0.6*fc.N[i]*fc.N[i+1]
    h=h+h.get_dagger()-mu*sum(fc.N)
    fc.set_hamiltonian(h)
    if sector: fc.set_conserved_sector(Nf=3)
    return fc
def run(label,b,N,mu,sector,limit):
    calls=[0]; orig=fermionchain.Fermionic_Chain.gs_energy
    def counted(self,*a,**k):
        calls[0]+=1; return orig(self,*a,**k)
    fermionchain.Fermionic_Chain.gs_energy=counted
    fc=build(b,N,mu,sector); t=time.time(); signal.alarm(limit)
    try:
        g=fc.get_charge_gap(); signal.alarm(0)
        print(label,b,"returned %.6f after %d solves"%(g,calls[0]))
    except Stop:
        print(label,b,"still looping after %.0f s and %d solves (penalty doubled %d times)"%(time.time()-t,calls[0],calls[0]-2))
    except Exception as e:
        signal.alarm(0); print(label,b,"%s after %d solves: %s"%(type(e).__name__,calls[0],str(e)[:120]))
    fermionchain.Fermionic_Chain.gs_energy=orig
import subprocess
CASES=[("reference, no sector, 7 sites:","ED",7,0.,False,30)]
CASES+=[("(a) sector Nf=3, 7 sites:",b,7,0.,True,80) for b in ("ED",3,"python")]
CASES+=[("(b) filled, mu=5, 5 sites:",b,5,5.,False,60) for b in ("ED",3,"python")]
if len(sys.argv)>1:
    run(*CASES[int(sys.argv[1])])
else:
    # each case in its own process, since ITensor v3 can abort the process
    for k,c in enumerate(CASES):
        r=subprocess.run([sys.executable,__file__,str(k)],capture_output=True,text=True)
        out=r.stdout.strip()
        if r.returncode!=0:
            err=" ".join(l for l in r.stderr.split("\n") if l.strip())[-90:]
            out+=("\n" if out else "")+"%s %s process killed, exit code %d: %s"%(c[0],c[1],r.returncode,err)
        print(out)
```

Observed:

```
reference, no sector, 7 sites: ED returned 0.802445 after 2 solves
(a) sector Nf=3, 7 sites: ED still looping after 80 s and 7336 solves (penalty doubled 7334 times)
(a) sector Nf=3, 7 sites: 3 RuntimeError after 1022 solves: Error condition in diagHermitian
(a) sector Nf=3, 7 sites: python RuntimeError after 48 solves: gs_energy: the converged state is not in the requested sector (<(Q-q)^2> = 1). Raise the charge penalty with set_sector_
(b) filled, mu=5, 5 sites: ED ValueError after 1021 solves: array must not contain infs or NaNs
Zero norm
(b) filled, mu=5, 5 sites: 3 process killed, exit code -6: From line 168, file mps/mps.cc Zero norm
(b) filled, mu=5, 5 sites: python LinAlgError after 1019 solves: SVD of a 1x4 matrix gave NaN or inf singular values

(An earlier run of the same script, before each case ran in its own process, ended with case (a) on v3 killed by SIGABRT, "From line 168, file mps/mps.cc / Zero norm", so the v3 outcome of (a) varies from run to run.)
```

**Reviewer (CONFIRMED, NARROWED)**: get_charge_gap() (gap.sector_gap) doubles its penalty `lagrange` with no bound and never checks whether the target <A>+d can be reached. On a chain that holds a conserved sector fixing N, it cannot answer on any backend. This applies to Fermionic_Chain, Spinful_Fermionic_Chain and Spinful_Fermionic_Chain_Native. In that case the penalty (A-<A>-d)^2 is a constant inside the sector.
- ED never ends. Past the overflow of `lagrange` to inf (about 1020 doublings) the loop keeps going: 2076 solves in 40 s on the 7-site spinless chain with Nf=3, 1766 and 2009 solves in 30 s on the two 3-site spinful classes with Nf=3.
- v3 raises RuntimeError("Error condition in diagHermitian") after 1022 solves (2 of 2 runs).
- "python" raises RuntimeError after 48 solves. Its message tells the user to raise set_sector_penalty(), which cannot help.

The exact answer is 0.802445, from ED in the Nf=3 and Nf=4 sectors. The same chain without a sector gives that value in 2 solves on ED, v3 and "python".

On a completely filled chain (no sector, mu=5, 5 sites), N+1 does not exist. ED raises ValueError (infs or NaNs) after 1021 solves. "python" raises LinAlgError after 1019 solves. v3 kills the process by SIGABRT ("Zero norm", mps/mps.cc, exit code -6).

So one input gives a hang or several different exception types, against the principle that v3 and "python" raise the same types and that a target out of reach is refused. No silent wrong number comes out.

I reproduced it on d22 against the frozen 6541732e tree. I ran each case in its own process and seeded numpy. That seed probably does not reach v3's ITensor RNG, so the two v3 seeds just mean two independent runs. The output below is verbatim.

Anchor: ED restricted to the Nf=3 and Nf=4 sectors gives E0(4)-E0(3) = 0.802445. All three backends return 0.802445 without a sector, so the target exists and the method works when it can be reached.

Case (a), the sector chain:
- ED still loops after 2076 solves in 40 s. That is far past the about 1022 doublings where `lagrange` becomes inf and inf*2 stays inf, so the loop has no exit. The hunter's figure of 7336 solves in 80 s is the same thing at a longer timeout.
- v3 gives RuntimeError after 1022 solves in both runs.
- "python" gives RuntimeError after 48 solves.

Case (b), the filled chain, reproduces exactly: ED ValueError after 1021 solves, v3 SIGABRT exit -6 "Zero norm", "python" LinAlgError after 1019 solves.

The spinful path is the same by execution, not only by reading the code. Spinful_Fermionic_Chain (through fermionchain.py:75) and Spinful_Fermionic_Chain_Native (fermionchain.py:459) both give 0.459363 in 2 solves without a sector. With Nf=3 they still loop on ED after 1766 and 2009 solves in 30 s.

Attacks that failed:
- Documented? No. Nothing in ROADMAP.md, in docs/known_issue_*.md or in docs/audit_*.md covers sector_gap's loop. The 2026-09 hunt only noted its e1 and did not run it.
- Wrong probe? No. Sweeps are pinned (maxm=30, nsweeps=8). The reference agrees on all backends. ED is exact.
- Size? The solve counts are just where overflow happens. The defect is the unbounded loop, and it survives.

Correction to "why it survived": the hunter says only examples use the method. In fact tests/test_docs_pass_2026_10_14.py::test_charge_gap_on_both_solvers pins get_charge_gap, but on a reachable target with no sector. get_charge_gap is in UNLISTED in capabilities.py (line 271), so no conformance probe runs it.

Struck by the reviewer:

- Case (a) on v3 'varies from run to run' between RuntimeError and SIGABRT: not reproduced. Two independent v3 runs both raised RuntimeError('Error condition in diagHermitian') after 1022 solves. The SIGABRT stands only for case (b), the filled chain, and the word 'uncatchable' applies only there.
- 'The existing uses call it only from examples/fermion_models/charge_gap': tests/test_docs_pass_2026_10_14.py::test_charge_gap_on_both_solvers also pins it, on a reachable target with no sector.
- The precise counts '7336 solves in 80 s' and 'penalty doubled 7334 times' are a timeout artefact. The record should say the ED loop has no exit once lagrange overflows to inf at about 1020 doublings, not quote a count.

**Suggested fix** (hunter): In sector_gap: when the copy holds a conserved sector whose charge is A (get_charge_gap's sum(N), or Sz), do not use the penalty at all. Solve the copy in the sector shifted by d, which is exact and is the route the sectors exist for. Before the loop, refuse with ValueError a target <A>+d outside the spectrum of A (0..ns for sum(N)). Bound the doublings (for example 60, far below the overflow at about 1020) and raise RuntimeError naming the reached <A> when the bound is hit, so that every backend raises the same type before ITensor can abort. Numbers do not change for any target that is reachable today, and the sector case moves from a hang or a crash to the exact sector gap.

**Reviewer on the fix**: I agree with the direction of the fix: use the sector route when a sector is set, refuse a target that cannot be reached, and bound the loop. Four parts of it should change.

1. Do the sector shift in get_charge_gap, not in sector_gap. get_charge_gap knows that A is the charge sum(N) or sum(Ntot). sector_gap(self, A) takes an arbitrary MultiOperator and cannot reliably tell whether A is the charge of the sector.

2. On a spinful chain with an (Nf, Sz) sector, adding one electron moves Sz by +1/2 or -1/2, so the shifted sector is not unique. The gap is the minimum of the solves at (Nf+d, Sz+1/2) and (Nf+d, Sz-1/2). Mind the Sz convention: Spinful_Fermionic_Chain's sector dict uses Nup-Ndn without the factor 1/2. The suggested fix does not cover this.

3. "Bound the doublings at 60" is an absolute count, which goes against .claude/rules/thresholds.md: every threshold is relative to a scale of the problem. When A commutes with H and has integer spectrum, a penalty a few times the bandwidth (or norm) of h0 already separates the sectors. Bound `lagrange` at a small multiple of that scale and raise RuntimeError there, naming the <A> reached. A penalty of 2^60 would also destroy the precision of e1, since e1 contains lagrange*<B^2>.

4. The reachability check before the loop must refuse with ValueError a target <A>+d outside 0..ns for sum(N), or outside 0..2n for sum(Ntot) on the spinful chains. It must also refuse a target that is not an eigenvalue of A, such as a non-integer d, which the 0.1 test can never accept.

Since "python" reports through its sector check, also reword the "python" message so it does not tell the user to raise set_sector_penalty() when the target is in a different sector. Finally, add get_charge_gap to the conformance probes (it is UNLISTED today) with one sector case and one filled-chain case, both expecting the same exception type on every backend.

Other defects the reviewer met:

- get_charge_gap(d=0.5) on a 7-site spinless chain with no sector (ED) is still looping after 30 s and 960 solves. The ground state of an H that commutes with N has integer <N>, so a non-integer target can never pass the |n1-n0-d|<0.1 test. This is the same unbounded-doubling mechanism as the main finding, reached from an ordinary keyword value instead of a sector or a filled chain. I did not run it past the overflow of `lagrange`, so whether it ends in an exception or loops forever is not measured. It belongs in the same fix: refuse a target that is not an eigenvalue of A.
- The 'python' sector check names the wrong remedy. Asked for a state outside its sector, gs_energy raises RuntimeError('the converged state is not in the requested sector (<(Q-q)^2> = 1). Raise the charge penalty with set_sector_penalty(), ...'). Here the penalty added to H, not the sector penalty, is what moves the state, and no sector penalty can reach N+1 inside Nf=3. LOW severity, measured in the probe above.

### 10. The ED readers keep **kwargs that nothing reads, so vev(op, wf0=x, mode="ED") silently returns the ground-state value (0.04788 against -0.31244 for x) where v3 and "python" raise TypeError. In the other direction, get_excited() returns 10 levels on ED against 2 on DMRG, and the DMRG keywords purify= and scale= raise TypeError on ED.

`interface` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `backend-parity` &middot; cluster `edstate-2`

**Status**: FIXED in `8f54d199`. The ED readers keep no `**kwargs` sink: `EDchain.vev` raises `TypeError` on an unknown keyword at T=0, and `get_excited`/`get_excited_states` take `(n=2, purify=True, method="penalty", **solver)` checked by `_check_excited_keywords`, so ED returns 2 levels by default as DMRG does (it returned 10). Pinned by `tests/test_audit_2026_12_06_edstate.py`.

**Where**: src/dmrgpy/edtk/edchain.py:241 (EDchain.vev(op,T,npow,wf,**kwargs): kwargs unread at T=0); src/dmrgpy/edtk/edchain.py:287-296 (get_excited takes lowest_eigenvalues(h,**kwargs), get_excited_states takes lowest_states(h,**kwargs), whose **kwargs at src/dmrgpy/algebra/algebra.py:327 is unread); src/dmrgpy/algebra/algebra.py:312 (lowest_eigenvalues(h,n=10)) against src/dmrgpy/excited.py:132 (n=2); src/dmrgpy/manybodychain.py:1351-1390; EDchain.applyinverse (the dleta= typo is accepted)

Expected: the documented way to cross-check a DMRG call is the same call with mode="ED", so one call should mean the same thing on both. An unknown keyword should raise on both, since the DMRG vev has had no **kwargs since the 2026-10-23 hunt ("an unknown keyword raises").

What happens:
- vev(Sz0, wf0=x) on ED returns the ground-state value 0.04788. The value for x, the first excited state, is -0.31244, which is what vev(Sz0, wf=x) gives on all three backends. v3 and "python" raise TypeError. This is the same shape as the wf= drop that caad52c3 fixed: wf= was made explicit, but the **kwargs that swallowed it was kept, so any other near-miss spelling (wf0=, state=, psi=) still answers for the ground state without a word.
- get_excited_states(n=3, nguard=2) and applyinverse(..., dleta=1e-3) are accepted on ED and raise TypeError on DMRG.
- get_excited() with no n returns 10 levels on ED and 2 on v3 and "python".
- get_excited(n=3, purify=False) and get_excited(n=3, scale=5.) work on DMRG and raise TypeError on ED, so the DMRG call cannot be repeated on ED as written.

This is the "**kwargs with no consumer" family of docs/development.md 4.10, left on the ED side after the DMRG side was closed.

Why it survived: the conformance probes call get_excited(n=3) and vev without keywords, and the earlier keyword audits fixed the DMRG entry points (multi_vev, gs_energy_single, get_excited_states_dmrg) and not the ED objects behind them.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/backend-parity/f3_ed_kwargs.py
```

```python
# One call, three backends: get_excited's default count, its DMRG keywords on
# ED, and misspelled keywords that ED swallows while v3/"python" raise
import numpy as np, warnings, sys
warnings.simplefilter("ignore")
from dmrgpy import spinchain
N=6
def spin(b):
    sc=spinchain.Spin_Chain([2]*N)
    if b=="ED": sc.mode="ED"
    elif b=="python": sc.setup_python()
    else: sc.setup_cpp(version=3)
    sc.maxm=30; sc.nsweeps=10
    h=0
    for i in range(N-1): h=h+sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(N): h=h+0.3*(1+0.1*i)*sc.Sz[i]
    sc.set_hamiltonian(h); return sc
C={
 "get_excited()": lambda c: c.get_excited(),
 "get_excited(n=3,purify=False)": lambda c: c.get_excited(n=3,purify=False),
 "get_excited_states(n=3,nguard=2)[0]": lambda c: c.get_excited_states(n=3,nguard=2)[0],
 "vev(Sz0) of the ground state": lambda c: c.vev(c.Sz[0]),
 "vev(Sz0,wf=x), x the first excited state": lambda c: c.vev(c.Sz[0],wf=c.get_excited_states(n=2)[1][1]),
 "vev(Sz0,wf0=x), the same x as wf0=": lambda c: c.vev(c.Sz[0],wf0=c.get_excited_states(n=2)[1][1]),
 "applyinverse(H+10,gs,dleta=1e-3)": lambda c: c.overlap(c.get_gs(),c.applyinverse(c.hamiltonian+10.,c.get_gs(),dleta=1e-3)),
}
for k,f in C.items():
    print(k)
    for b in ("ED",3,"python"):
        np.random.seed(0)
        try:
            r=np.real(np.array(f(spin(b)))).ravel()
            print("    %-6s returns %d value(s): %s"%(b,r.size,np.round(r,5)))
        except Exception as e:
            print("    %-6s %s: %s"%(b,type(e).__name__,str(e)[:80]))
```

Observed:

```
get_excited()
    ED     returns 10 value(s): [-2.25412 -2.22081 -1.74484 -1.69014 -1.47081 -1.45182 -1.31615 -1.2386
 -1.18014 -1.10258]
    3      returns 2 value(s): [-2.25412 -2.22081]
    python returns 2 value(s): [-2.25412 -2.22081]
get_excited(n=3,purify=False)
    ED     TypeError: lowest_eigenvalues() got an unexpected keyword argument 'purify'
    3      returns 3 value(s): [-2.25412 -2.22081 -1.74484]
    python returns 3 value(s): [-2.25412 -2.22081 -1.74484]
get_excited_states(n=3,nguard=2)[0]
    ED     returns 3 value(s): [-2.25412 -2.22081 -1.74484]
    3      TypeError: get_excited_states_dmrg() got an unexpected keyword argument 'nguard'
    python TypeError: get_excited_states_dmrg() got an unexpected keyword argument 'nguard'
vev(Sz0) of the ground state
    ED     returns 1 value(s): [0.04788]
    3      returns 1 value(s): [0.04788]
    python returns 1 value(s): [0.04788]
vev(Sz0,wf=x), x the first excited state
    ED     returns 1 value(s): [-0.31244]
    3      returns 1 value(s): [-0.31244]
    python returns 1 value(s): [-0.31244]
vev(Sz0,wf0=x), the same x as wf0=
    ED     returns 1 value(s): [0.04788]
    3      TypeError: multi_vev() got an unexpected keyword argument 'wf0'
    python TypeError: multi_vev() got an unexpected keyword argument 'wf0'
applyinverse(H+10,gs,dleta=1e-3)
    ED     returns 1 value(s): [0.1291]
    3      TypeError: applyinverse_dmrg() got an unexpected keyword argument 'dleta'
    python TypeError: applyinverse_dmrg() got an unexpected keyword argument 'dleta'
```

**Reviewer (CONFIRMED, NARROWED)**: The ED readers behind the public chain methods still carry a **kwargs with no consumer, and this is the ED half of the 2026-10-23 rule "the DMRG vev has no **kwargs". The one silent wrong number is in EDchain.vev at T=0 (src/dmrgpy/edtk/edchain.py:241). caad52c3 made wf= explicit there but kept the **kwargs, so a near-miss keyword is dropped and the call answers for the ground state. One example is wf0=, the spelling get_gs() and gs_energy() use for a state. On the 6-site XXZ chain, vev(Sz0, wf0=x, mode="ED") returns 0.04788, the ground-state value, where x, the first excited state, gives -0.31244 on all three backends through wf=. v3 and "python" raise TypeError on the same call. The same thing happens without the user asking for ED: a 2-site chain on itensor_version=3 falls back to ED automatically, and there vev(Sz0, wf0=x1) returns the ground-state -0.14367 against -0.5 for x1, where "python" raises TypeError. The rest is a parity gap of exception types and defaults. ED's answer is exact in all of these cases. (a) EDchain.get_excited goes to algebra.lowest_eigenvalues(h, n=10), which has no **kwargs, so get_excited(n=3, purify=False) and get_excited(n=2, scale=5.) raise TypeError on ED and on the v3 2-site fallback, while they run on v3 and "python". (b) EDchain.get_excited_states goes to algebra.lowest_states(h, n=10, **kwargs), which swallows everything, so ED is inconsistent with itself: get_excited_states(scale=5.) runs while get_excited(scale=5.) raises. (c) With no n, get_excited() returns 10 levels on ED, or the full spectrum below dimension 10, as with 4 levels on the v3 2-site fallback. v3 and "python" return 2. (d) get_excited_states(n=3, nguard=2) and applyinverse(..., dleta=1e-3) are accepted on ED and raise TypeError on DMRG.

I reran the hunter's script on d22 against the frozen 6541732e tree, copied to <scratch>/review/backend-parity-3/probe.py. Its output is identical to the hunter's, line by line.

Is it documented or already known? No. KNOWN_DISAGREEMENTS in tests/test_capability_conformance.py lists only kpm_energy_truncate. The rule in .claude/rules/session.md covers the DMRG vev only. Grepping the "Left open" and "New leads" sections of every docs/audit_*.md for edchain, lowest_states or ED kwargs finds nothing. audit_2026_08 notes in passing, in the Affects line of another finding, that ED swallows scale=, but it never records that as a finding or a lead. caad52c3 fixed only the wf= spelling and kept the sink.

Is the anchor real? Yes. vev(Sz0, wf=x) gives -0.31244 on ED, v3 and "python" alike, so the ED number for wf0=x (0.04788) is the ground-state value, independently of any backend comparison.

Is the probe sound? The DMRG runs pin nsweeps and maxm, and the ED numbers are exact. My second probe ran seeds 0 and 1 on a 2-site and a 3-site chain, and every result is the same for both seeds. It is <scratch>/review/backend-parity-3/probe2.py. It also shows that mode.py's automatic ED fallback for v3 at ns<3 carries the swallowed wf0= into a chain where the user never asked for ED.

What did not survive as a wrong-number defect? applyinverse's delta is only a BiCGSTAB tolerance (mpsalgebra.applyinverse_dmrg), and ED solves exactly, so dleta= changes no number on ED. nguard= is a valid DMRG keyword together with method="state_averaged", and ED's answer is exact anyway. The default count of 10 levels against 2 is an interface difference, and the first levels agree. These are parity items of low severity.

Severity: the vev item has the shape of 2026-09-24 finding 11 (Jrho= swallowed by the ED **kwargs of get_kondo_spectrum, MEDIUM). It also has the shape of the DMRG vev finding of 2026-10-23 (MEDIUM). It is at the low end of that, because a near-miss keyword is needed to reach the wrong number. That near-miss is realistic, since wf0= is the package's own name for a state on get_gs() and gs_energy().

Why the tests pass through it: the conformance probes call vev and get_excited(n=3) with no extra keywords. No test passes a DMRG keyword to get_excited on an ED chain or on a short v3 chain.

Struck by the reviewer:

- "ED returns no different number for any valid call" (in the suggested fix): it contradicts the fix itself, which changes get_excited() on ED from 10 levels to 2.
- applyinverse(dleta=) is not a wrong-number defect: delta is only a BiCGSTAB tolerance, and ED solves exactly, so swallowing it changes nothing on ED. It stays only as an exception-type parity item.
- get_excited_states(nguard=2) on ED is not a wrong number: nguard is a valid DMRG keyword together with method="state_averaged", and ED's answer is exact. It stays only as a parity item.

**Suggested fix** (hunter): Remove the unread **kwargs from EDchain.vev at T=0 (keep them only on the T>0 branch, which forwards them to thermal_vev_ex), and from lowest_states and EDchain.applyinverse, so that an unknown keyword raises TypeError as on DMRG. Make the ED get_excited/get_excited_states default n=2, as on DMRG, and let them accept and ignore by name the DMRG solver keywords that do not change an exact answer (purify=, scale=, noise=), so the same call runs on both. ED returns no different number for any valid call. The ED get_excited() with no n returns 2 levels instead of 10.

**Reviewer on the fix**: I agree with the direction, but not with where the hunter puts the cut. Removing **kwargs from algebra.lowest_states would break internal callers that pass DMRG keywords into get_excited_states and work on an ED chain, or on the v3 ns<3 fallback, only because lowest_states swallows those keywords:
- kondospectrumtk/kondomethod.py:65 and :598 pass purify=True.
- fidelity.py:23, :39 and :42 pass purify=.
- sectordc.py:297 passes purify=False.
- dcex.py:36 passes purify=False, scale=scale, **kwargs.

thermal_vev_ex also relies on lowest_states keeping its n=10 default. This is the same reason the 2026-09-24 lead on ED TD's evolution_DC sink was left open.

The better fix gates at the EDchain methods and leaves the signatures and defaults of the algebra helpers alone:
- EDchain.get_excited and EDchain.get_excited_states take named n=2, purify=True, scale=10.0, noise=0.0, method="penalty" and nguard=None, check method against excited.EXCITED_METHODS, and have no **kwargs. Then the valid DMRG call get_excited_states(n=3, method="state_averaged", nguard=2) still runs on ED, the internal callers keep working, and a typo raises.
- EDchain.vev raises TypeError naming the keyword when T==0 and kwargs is not empty. The T>0 branch keeps forwarding to thermal_vev_ex.
- State.applyinverse and EDchain.applyinverse take delta=None and maxn=None by name, mirroring applyinverse_dmrg, and drop **kwargs.

Also check pyfermion/mbfermion.py:103, which forwards **kwargs to lowest_eigenvalues on another ED route.

Strike the hunter's sentence "ED returns no different number for any valid call". get_excited() with no n changes from 10 levels to 2, and also from the full spectrum on chains below dimension 10, such as the v3 2-site fallback. That change goes into docs/numerical_changes.md. A grep of tests/ and examples/ found no ED get_excited call without n= that would move.

Other defects the reviewer met:

- The automatic ED fallback of mode.py, for itensor_version=3 at ns<3 (and "python" at ns<2), carries ED's keyword handling into calls the user made on DMRG. On a 2-site XXZ dimer with 0.3*Sz0 on v3, get_excited() returns 4 levels where "python" returns 2. get_excited(n=2, purify=False) and get_excited(n=2, scale=5.) raise TypeError from lowest_eigenvalues, where "python" returns [-0.69702, 0.025]. vev(Sz0, wf0=x1) returns the ground-state -0.14367, where "python" raises TypeError (x1 gives -0.5). The fallback is meant to be transparent, so the exception types and the default count should not change across it. The fix above closes this too. probe2.py above has the verbatim output, the same for seeds 0 and 1.

### 11. get_gs_degeneracy() of a non-Hermitian H on DMRG searches the levels nearest 1.2*e0 and misses the conjugate partner: it returns 1.21 to 1.28 against the ED value 2.2021 on the 6-site non-reciprocal chain, and 1.01 against 2.0102 at 4 sites once H is shifted by +3, with no warning about the count.

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `nh-eigensolver` &middot; cluster `nh-2`

**Status**: FIXED in `194208f8`, NUMBERS CHANGE. `get_gs_degeneracy` counts the lowest levels of `get_excited` for every mode and every H (`degeneracy.gs_degeneracy_simple`), so the DMRG branch takes `dmode=` and is shift invariant, and an unknown mode raises `ValueError`: 4 sites with H+3 went from 1.0085 to 1.0114 to 2.0102, the ED value. Pinned by `tests/test_audit_2026_12_06_nh.py`.

**Where**: src/dmrgpy/degeneracy.py:12-13 (e0 = gs_energy(); eigenvalue_degeneracy(self, H, 1.2*e0)), src/dmrgpy/degeneracy.py:60-73 (the n+2 levels nearest the target, counted by real part), src/dmrgpy/algebra/arpacktk.py:677-720 (shift_invert_excited_states)

Expected: the number of levels that share the smallest real part, the number mode="ED" returns, and the same number for H and H+c. What happens: the non-Hermitian DMRG branch takes the shift-invert target 1.2*e0. This assumes a real negative e0. For a complex e0 the target moves away from conj(e0) (distance 1.92 at 6 sites, against 0.47 to e0 itself), so the n+2 levels nearest the target are e0 and five other levels, and the partner of the complex-conjugate ground pair is not among them. For Re e0 > 0 the target lies above the ground level. The count then reads 1 where two levels share the real part. Measured: 6 sites, no shift, ED 2.2021, DMRG 1.2149, 1.2833, 1.2778 (v3, three seeds) and 1.2052 ("python"); 4 sites with H+3, ED 2.0102, DMRG 1.0085 to 1.0114 on both backends; 4 sites with no shift the answer is right (2.007 to 2.013), which is the accident of that geometry. The shift invariance alone refutes the route: the 4-site chain gives 2.01 for H and 1.01 for H+3. The count of the Hermitian route on the same DMRG chain, gs_degeneracy_simple() through get_excited() and the repaired Arnoldi search, gives 2.0102 and 2.2021 in every run, and it is faster (5 s against 17 to 20 s on v3 at 6 sites). Why the tests pass through it: no test and no example calls get_gs_degeneracy() on DMRG for a non-Hermitian H. The three examples under examples/non_hermitian pass mode="ED", and the tests call eigenvalue_degeneracy with a hand-picked target. The line is from 2022; the commits under audit (58acd679, f705ed09) repaired the search behind it and left the target. In an earlier probe two of three v3 seeds at 6 sites raised RuntimeError from the BiCGSTAB check instead, which is the known v3 divergence and not this finding.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nh-eigensolver/repro_degeneracy.py
```

```python
# get_gs_degeneracy() of a non-Hermitian H on DMRG searches the levels nearest 1.2*e0 (degeneracy.py line 13).
# Anchors: ED on the same chain, and the invariance of a degeneracy under H -> H + c.
import warnings, sys, time, io, contextlib
import numpy as np
from dmrgpy import fermionchain
from dmrgpy.degeneracy import gs_degeneracy_simple

def nonrec(n, version, offset=0.):
    fc = fermionchain.Fermionic_Chain(n)
    if version == "python": fc.setup_python()
    elif version == 3: fc.setup_cpp(version=3)
    else: fc.mode = "ED"
    h = 0
    for i in range(n - 1):
        h = h + 1.0 * fc.Cdag[i] * fc.C[i + 1] + 0.6 * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n):
        h = h + 1j * 0.7 * (-1)**i * fc.N[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    h = h + offset
    fc.maxm = 64; fc.nsweeps = 12
    fc.set_hamiltonian(h)
    return fc

def quiet(f):
    buf = io.StringIO()
    with warnings.catch_warnings(record=True) as rec, contextlib.redirect_stdout(buf):
        warnings.simplefilter("always")
        out = f()
    return out, rec

for n, offset in ((4, 0.), (4, 3.), (6, 0.)):
    ed = nonrec(n, None, offset)
    es = ed.get_excited(mode="ED", n=6)
    print("%d sites, H + %g.  ED levels: %s" % (n, offset, np.array2string(es, precision=4, suppress_small=True)))
    print("   ED      get_gs_degeneracy(mode='ED') = %.4f" % ed.get_gs_degeneracy(mode="ED"))
    for version in (3, "python"):
        for seed in ((0, 1, 2) if version == 3 else (0,)):
            np.random.seed(seed)
            ch = nonrec(n, version, offset)
            t0 = time.time()
            try:
                deg, rec = quiet(lambda: ch.get_gs_degeneracy())
                e0 = ch.e0
                print("   %-6s seed %d  get_gs_degeneracy() = %.4f   e0 = %s   target 1.2*e0 = %s   distance of the target to e0 %.2f, to conj(e0) %.2f   %.0fs"
                      % (version, seed, deg, np.array2string(np.asarray(e0), precision=4), np.array2string(np.asarray(1.2 * e0), precision=4),
                         abs(0.2 * e0), abs(1.2 * e0 - np.conj(e0)), time.time() - t0))
            except Exception as err:
                print("   %-6s seed %d  get_gs_degeneracy() raised %s: %s   %.0fs" % (version, seed, type(err).__name__, str(err)[:110], time.time() - t0))
            np.random.seed(seed)
            ch = nonrec(n, version, offset)
            t0 = time.time()
            deg2, rec = quiet(lambda: gs_degeneracy_simple(ch))
            print("   %-6s seed %d  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = %.4f   %.0fs" % (version, seed, deg2, time.time() - t0))
            sys.stdout.flush()
```

Observed:

```
4 sites, H + 0.  ED levels: [-1.2479-0.6403j -1.2479+0.6403j -1.0963-0.j     -1.0963+0.j
 -0.125 -0.j      0.057 -0.4852j]
   ED      get_gs_degeneracy(mode='ED') = 2.0102
   3      seed 0  get_gs_degeneracy() = 2.0128   e0 = -1.2479-0.6403j   target 1.2*e0 = -1.4974-0.7683j   distance of the target to e0 0.28, to conj(e0) 1.43   7s
   3      seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   0s
   3      seed 1  get_gs_degeneracy() = 2.0073   e0 = -1.2479+0.6403j   target 1.2*e0 = -1.4974+0.7683j   distance of the target to e0 0.28, to conj(e0) 1.43   5s
   3      seed 1  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   1s
   3      seed 2  get_gs_degeneracy() = 2.0071   e0 = -1.2479-0.6403j   target 1.2*e0 = -1.4974-0.7683j   distance of the target to e0 0.28, to conj(e0) 1.43   5s
   3      seed 2  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   0s
   python seed 0  get_gs_degeneracy() = 2.0112   e0 = -1.2479-0.6403j   target 1.2*e0 = -1.4974-0.7683j   distance of the target to e0 0.28, to conj(e0) 1.43   5s
   python seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   2s
4 sites, H + 3.  ED levels: [1.7521-0.6403j 1.7521+0.6403j 1.9037-0.j     1.9037+0.j
 2.875 -0.j     3.057 -0.4852j]
   ED      get_gs_degeneracy(mode='ED') = 2.0102
   3      seed 0  get_gs_degeneracy() = 1.0085   e0 = 1.7521-0.6403j   target 1.2*e0 = 2.1026-0.7683j   distance of the target to e0 0.37, to conj(e0) 1.45   5s
   3      seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   0s
   3      seed 1  get_gs_degeneracy() = 1.0114   e0 = 1.7521-0.6403j   target 1.2*e0 = 2.1026-0.7683j   distance of the target to e0 0.37, to conj(e0) 1.45   5s
   3      seed 1  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   1s
   3      seed 2  get_gs_degeneracy() = 1.0092   e0 = 1.7521+0.6403j   target 1.2*e0 = 2.1026+0.7683j   distance of the target to e0 0.37, to conj(e0) 1.45   5s
   3      seed 2  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   1s
   python seed 0  get_gs_degeneracy() = 1.0102   e0 = 1.7521+0.6403j   target 1.2*e0 = 2.1026+0.7683j   distance of the target to e0 0.37, to conj(e0) 1.45   9s
   python seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.0102   2s
6 sites, H + 0.  ED levels: [-2.1714-0.851j  -2.1714+0.851j  -2.0484-0.j     -2.0484-0.j
 -1.3941+0.j     -1.3056-0.6675j]
   ED      get_gs_degeneracy(mode='ED') = 2.2021
   3      seed 0  get_gs_degeneracy() = 1.2149   e0 = -2.1714-0.851j   target 1.2*e0 = -2.6057-1.0212j   distance of the target to e0 0.47, to conj(e0) 1.92   20s
   3      seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.2021   5s
   3      seed 1  get_gs_degeneracy() = 1.2833   e0 = -2.1714+0.851j   target 1.2*e0 = -2.6057+1.0212j   distance of the target to e0 0.47, to conj(e0) 1.92   20s
   3      seed 1  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.2021   5s
   3      seed 2  get_gs_degeneracy() = 1.2778   e0 = -2.1714+0.851j   target 1.2*e0 = -2.6057+1.0212j   distance of the target to e0 0.47, to conj(e0) 1.92   17s
   3      seed 2  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.2021   5s
   python seed 0  get_gs_degeneracy() = 1.2052   e0 = -2.1714-0.851j   target 1.2*e0 = -2.6057-1.0212j   distance of the target to e0 0.47, to conj(e0) 1.92   15s
   python seed 0  the count of the Hermitian route on the same chain, gs_degeneracy_simple() = 2.2021   16s
```

**Reviewer (CONFIRMED, NARROWED)**: get_gs_degeneracy() of a non-Hermitian H on DMRG (v3 and "python", default mode) does not count the levels of smallest real part. It counts, by real part, the 5 levels (n+2 with n=3) nearest the complex target 1.2*e0 (src/dmrgpy/degeneracy.py lines 12 to 13). The target is not invariant under H -> H + c and is not on the real line of the level, so the answer depends on an additive constant and on which member of the conjugate pair gs_energy() returned. On the non-reciprocal fermion chain (maxm=64, nsweeps=12): 4 sites, H gives 2.006 to 2.012 (ED 2.0102, right by geometry); 4 sites, H+3 gives 1.0095 to 1.0109 on v3 (three seeds) and 1.0102 on "python" (ED 2.0102); 6 sites, H gives 1.14 to 1.23 on v3 (three seeds, the hunter measured 1.21 to 1.28) and 1.2052 on "python" (ED 2.2021); 4 sites, H+10 gives 2.0000 on both backends, which is the degeneracy of a mid-spectrum level 10.057-0.485j, with e0 itself not among the levels the search returned. In every case the returned count equals the count of the 5 exact levels nearest 1.2*e0 (1.0102, 1.2021, 2.0000), to the tolerance of the search. No warning names the count: "python" emits none, v3 emits only applyinverse (BiCGSTAB) residual warnings. The line is from 2022 (90346fbb); no test and no example calls get_gs_degeneracy() on DMRG with a non-Hermitian H.

Reproduced on d22 against the frozen 6541732e tree (dmrgpy from <d22-tree>/src), sweeps pinned, three v3 seeds and one "python" run per case. I added a spy on arpacktk.shift_invert_excited_states that records the target and the levels the search returned, and an independent prediction: the full exact spectrum from scipy.linalg.eigvals of the ED matrix, its 5 levels nearest the target, counted with the same formula.

Attack 1, documented behaviour. The docstring of eigenvalue_degeneracy and tests/test_arpacktk_iram.py::test_eigenvalue_degeneracy_non_degenerate_target_ed do document that a complex-conjugate pair "can be undercounted", and attribute it to the Hermitian-inner-product deflation. That is not the mechanism here. Control (probe B): the same eigenvalue_degeneracy with a real target Re(e0)-0.3 returns 2.0097, 2.0116, 2.0104 at 4 sites H+3, 2.0082 and 2.0089 at H+10, and 2.1188, 2.2195, 2.1987 at 6 sites (ED 2.0102, 2.0102, 2.2021), with both members of the pair in the returned levels. So the deflation resolves the pair when the target is symmetric, and the miss is the target. The shift dependence is recorded nowhere: not in docs/nh_eigensolver_plan.md (it only says get_gs_degeneracy reads shift_invert_excited_states), not in docs/numerical_changes.md, not in any known_issue or Left open section, not in KNOWN_DISAGREEMENTS. The guide (docs/guide/excited-states.md, "Ground-state degeneracy") promises a count of the levels close to E_0 with no caveat.

Attack 2, wrong probe. e0 is right in every run (distance to the exact spectrum 1e-15 to 3e-14), so this is not an unconverged ground state. The returned levels are eigenvalues to the tolerance of the search (1e-4 to 3.5e-2 from the exact spectrum, delta=1e-2), and the level missing from them is conj(e0) in every wrong run. The prediction from the exact spectrum matches the returned count case by case, which fixes the mechanism quantitatively.

Attack 3, the anchor. Two independent anchors agree: mode="ED" and the count over the full dense spectrum (2.0102, 2.0102, 2.0102, 2.2021), and the exact invariance of a degeneracy under H -> H + c, which the DMRG route breaks (2.01, 1.01, 2.00 for c = 0, 3, 10 at 4 sites).

Attack 4, the size. It survives. The v3 numbers at 6 sites move run to run (mine 1.1735, 1.2276, 1.1402; the hunter 1.2149, 1.2833, 1.2778) because the search converges to delta=1e-2 only, so they should be quoted as "about 1.2 against 2.2", not to four digits.

Attack 5, the suggested fix on a ground level with an exactly degenerate member, where one Arnoldi search finds the copy by rounding only (excited.py docstring). PT-symmetric XX chain, g=0.3, exact count 4.0000: gs_degeneracy_simple() gives 4.0000 at 6 sites (v3 three seeds, "python") and at 8 sites (v3 three seeds). It did not break.

Struck by the reviewer:

- "e0 and five other levels": the search asks for n+2 = 5 levels with n=3, so it is e0 and four others (at 6 sites the two copies of -2.048 and the two copies of -1.306-0.667j).
- The four-digit v3 values at 6 sites (1.2149, 1.2833, 1.2778) are not reproducible numbers: my three seeds gave 1.1735, 1.2276, 1.1402. The search tolerance is delta=1e-2 and v3 warns that applyinverse residuals are 0.1 to 0.17. The claim that stands is about 1.2 against 2.2021.
- "For Re e0 > 0 the target lies above the ground level. The count then reads 1 where two levels share the real part" is too narrow: at H+10 the ground level is not among the returned levels at all and the count is 2.0000, the degeneracy of a mid-spectrum level, close to the right integer by coincidence. The wrong answer is not always an undercount.
- "the count of the Hermitian route": gs_degeneracy_simple() on this chain is not a Hermitian route, get_excited() dispatches to the non-Hermitian Arnoldi search. Wording only.
- "it is faster" holds on v3 only (5 to 6 s against 17 to 20 s at 6 sites, 24 to 38 s against 52 to 55 s on the 8-site PT chain). On "python" the two cost the same (16 to 18 s against 15 s at 6 sites, 27 s against 26 s on the 6-site PT chain).

**Suggested fix** (hunter): Send the non-Hermitian DMRG branch of gs_degeneracy to gs_degeneracy_simple, as the Hermitian branch and mode="ED" already go. get_excited() of a non-Hermitian H is the repaired Arnoldi search ordered by real part, which is the order the count is defined in, and it needs no target. In the repro it returns the ED value in all 15 runs and costs less. eigenvalue_degeneracy can stay as the tool for a level inside the spectrum, with a target the caller gives. If the shift-invert route is kept as the default, its target has to be shift invariant and on the real line of the level, for example Re(e0) minus a fraction of the spread of the spectrum, never a multiple of e0. This changes returned numbers: every non-Hermitian get_gs_degeneracy() on DMRG whose ground level is complex or has a positive real part.

**Reviewer on the fix**: I agree with the first option, sending the non-Hermitian DMRG branch of gs_degeneracy to gs_degeneracy_simple, and I tried to break it. On the hunter's chain it returned the ED value in all nine of my runs (2.0102 at 4 sites with H+3 and H+10, 2.2021 at 6 sites, v3 two seeds and "python"). On the PT-symmetric XX chain, whose ground level holds an exactly degenerate member that one Arnoldi search finds by rounding only, it returned 4.0000 at 6 sites (v3 three seeds, "python") and at 8 sites (v3 three seeds), with no warning in 9 of 10 runs. It also gives the DMRG branch the dmode= keyword that mode="ED" takes: get_gs_degeneracy(dmode="complex") raises TypeError on DMRG today and gs_degeneracy_simple(dmode="complex") returns the ED value 1.0000. It is two to three times cheaper on v3 and the same cost on "python".

Three things to settle with the fix. First, the degenerate copy by rounding was not measured above 8 sites here; the plan records three seeds of three at 10 sites, so a regression at 10 sites on the PT chain belongs in the test. Second, gs_degeneracy_simple calls get_excited(n+2) with growing n, and excited_states_non_hermitian raises ValueError naming mode="ED" when the space cannot hold n+2 states, so a 2-site "python" chain will raise where it answered before; that is a clear message and acceptable. Third, the test should pin the shift invariance (H against H+3 and H+10), which is what no existing test checks, and the docstring of eigenvalue_degeneracy should stop attributing the undercount of a conjugate pair to the deflation alone.

I disagree with the fallback option of keeping the shift-invert route with a real target. It is correct in principle and it worked in 8 of my 9 control runs, but it is the weaker route: its counts on v3 carry the 1e-2 tolerance of the search (2.1188 and 2.2195 against 2.2021), one v3 run of six raised RuntimeError from the BiCGSTAB check, and every v3 run emits applyinverse residual warnings of 0.1 to 0.17. The change moves numbers and needs an entry in docs/numerical_changes.md.

Other defects the reviewer met:

- get_gs_degeneracy(dmode="complex") of a non-Hermitian H raises TypeError on DMRG (v3 and "python": "eigenvalue_degeneracy() got an unexpected keyword argument 'dmode'"), after it has already paid for the gs_energy() solve, while mode="ED" accepts the keyword and returns 1.0000 on the 4-site non-reciprocal chain; examples/non_hermitian/non_hermitian_complex_degeneracy uses that keyword with mode="ED". The keyword is accepted on one mode and refused on the other for the same H. LOW, a clear exception, and it disappears with the suggested fix (gs_degeneracy_simple(dmode="complex") on the DMRG chain returns 1.0000 on both backends). Evidence: probeD.out in <scratch>/review/nh-eigensolver-2/.
- eigenvalue_degeneracy() returns a count from levels that are 1e-2 to 3.5e-2 away from the exact spectrum on v3, while the applyinverse behind it warns that its relative residual is 0.11 to 0.17 against a requested 1e-2 (4 to 58 RuntimeWarnings per call at maxm=64 on 4 to 8 sites, where maxm=64 holds the full space, so "raise maxm" in the message cannot help). The count window is 0.1 in energy at delta=1e-2, so a level error of 3.5e-2 moves a count by up to 0.08 (2.1188 against 2.2021 with a real target at 6 sites). "python" on the same calls is 1e-4 to 1e-3 from the spectrum with no warning. This is likely the recorded v3 BiCGSTAB behaviour under truncation and not a new defect; I did not separate the two. LOW, a lead. Evidence: probeA.out and probeB.out in the same folder.

### 12. On the open Hatano-Nelson chain (t_r/t_l = 0.05, 10 sites, maxm=64) the default non-Hermitian gs_energy() keeps the NH-DMRG pair, 0.47 to 0.71 from the exact -1.98018 and below the spectrum, over an imaginary-time pair that is 0.014 to 0.031 away, in 4 of 4 runs on v3 and "python".

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nh-eigensolver` &middot; cluster `nh-3`

**Status**: FIXED in `dfb315a8` and `ce482d73`, NUMBERS CHANGE. When both non-Hermitian routes miss the certificate, the pair of smaller backward error (`nhdmrg.backward_error`, the residual per unit norm) is kept; pass or fail stays the certificate, and an uncertified result is a RuntimeWarning, no longer a print. On the 10-site Hatano-Nelson chain at t_r/t_l=0.05 the distance from the exact E0 went from 0.38 to 0.71 to 0.016 to 0.018 on both backends, still warned. Pinned by `tests/test_audit_2026_12_06_nh.py`.

**Where**: src/dmrgpy/nhlevels.py:333-351 (resid from _certificate, NH-DMRG run, `if resid2 <= resid` keeps its pair), src/dmrgpy/nhdmrg.py:87-97 (_certificate takes the residual norms of states normalized to <psil|psir> = 1, not per unit norm)

Expected: when neither route passes the certificate, the pair that is closer to an eigenpair is kept, with the warning. What happens: the two pairs are compared by nhdmrg()'s certificate, max(||H psir - E psir||, ||H^dagger psil - E^* psil||) over the scale, on states with <psil|psir> = 1 and ||psil|| = ||psir||. This number is the residual per unit norm times sqrt(kappa), kappa the condition number of the pair. On a well-conditioned chain the factor is 1 to 5 and changes nothing. On the skin-effect chain the true ground pair has ||psil|| = ||psir|| = 1.3e3 (kappa 1.6e6), and the stalled NH-DMRG pair, which is near no eigenpair, has norms of 2.2. Measured at 10 sites: imaginary-time pair, residuals per unit norm 1.0e-3 to 1.5e-2, energy 0.014 to 0.031 from exact, certificate 1.6 to 16; NH-DMRG pair, residuals per unit norm 0.19 to 0.25, energy 0.47 to 0.60 from exact and below every level, certificate 0.42 to 0.57. The comparison keeps the second. gs_energy() of a fresh chain returned -2.682, -2.686, -2.454 and -2.643 against the exact -1.98018 (24 to 36% of |E0|), where the discarded pair was 30 times closer. The exact value is from the Hermitian twin of the open chain, hopping sqrt(t_r t_l), an exact similarity; the same repro at t_r/t_l = 0.3 agrees with it to 5e-15. At 8 sites the imaginary-time pair is kept (certificate 6e-4 to 7e-3 against 0.52) and is 1.1e-3 from exact. This is not silent in the strict sense: the result is marked unconverged and the solve prints the NH-DMRG warning (a print, as documented, and no Python warning). The defect is the choice between the two uncertified pairs, and that the comparison number depends on kappa. Why the tests pass through it: every test chain of this route (PT XX chain, non-reciprocal chain at t_l/t_r = 0.6) has kappa of 1 to 30, where the two orders agree; the Hatano-Nelson chain at 0.05 is tested only on ED vectors in the block Davidson tests. The 16-site PT record ("the better pair is kept with a warning") is the same rule on a chain where it picks right. In the repro the two candidate pairs are solved on one chain and gs_energy() on a fresh one, so the random starts differ; the pattern is the same in all four runs, and in six more runs of an earlier probe (0.47 to 0.71 off).

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nh-eigensolver/probe11.py
```

```python
# The two pairs gs_energy() chooses between on the open Hatano-Nelson chain, and what the certificate measures
import warnings, sys, time, io, contextlib
import numpy as np
import dmrgpy
from dmrgpy import fermionchain, nhlevels
from dmrgpy import nhdmrg as fnh

def build(fc, n, tr, tl, v=0.5):
    h = 0
    for i in range(n - 1):
        h = h + tr * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n - 1):
        h = h + v * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    return h

def exact(n, tr, tl=1.0):
    fc = fermionchain.Fermionic_Chain(n)
    t = np.sqrt(tr * tl)
    h = build(fc, n, t, t)
    fc.set_hamiltonian(h)
    m = fc.get_ED_obj().MO2matrix(h)
    m = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    return np.linalg.eigvalsh(m)

def describe(ch, H, name, E, psil, psir, ex):
    Hc, Hcd, up, rscale, e_id = fnh.certificate_scales(H)
    cert = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, psil, psir)
    nl, nr = np.sqrt(abs(psil.dot(psil))), np.sqrt(abs(psir.dot(psir)))
    sc = rscale + abs(E - e_id)
    r = H * psir - E * psir; l = H.get_dagger() * psil - np.conj(E) * psil
    rr, rl = np.sqrt(abs(r.dot(r))) / nr / sc, np.sqrt(abs(l.dot(l))) / nl / sc
    # the same pair with the factor of <psil|psir> = 1 split differently
    c = nl / nr
    cert2 = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, psil * (1. / np.sqrt(c)), psir * np.sqrt(c))
    cert3 = fnh._certificate(Hc, Hcd, up, rscale, e_id, E, psil * (1. / c) * nr, psir * (1. / nr))
    print("      %-15s E = %s  |E - exact E0| = %.2e   certificate %.2e   ||psil|| = %.2e ||psir|| = %.2e  <psil|psir> = %.3f"
          % (name, np.array2string(np.asarray(E), precision=6), abs(E - ex[0]), cert, nl, nr, abs(psil.dot(psir))))
    print("      %-15s residuals per unit norm: right %.2e, left %.2e;  certificate of the same pair rescaled to ||psil|| = ||psir||: %.2e, to ||psir|| = 1: %.2e"
          % ("", rr, rl, cert2, cert3))
    return cert

for n, tr in ((8, 0.05), (10, 0.05)):
    ex = exact(n, tr)
    print("%d sites, t_r/t_l = %g, maxm=64, exact E0 = %.8f, next %.8f" % (n, tr, ex[0], ex[1]))
    for version in (3, "python"):
        for seed in (0, 1):
            np.random.seed(seed)
            fc = fermionchain.Fermionic_Chain(n)
            if version == "python": fc.setup_python()
            else: fc.setup_cpp(version=3)
            H = build(fc, n, tr, 1.0)
            fc.maxm = 64; fc.nsweeps = 12
            fc.set_hamiltonian(H)
            print("   %s seed %d" % (version, seed))
            with contextlib.redirect_stdout(io.StringIO()):
                E1, l1, r1 = nhlevels.ground_pair(fc, H, cert_tol=1e-4)
                E2, l2, r2 = fc.nhdmrg()
            c1 = describe(fc, H, "imaginary time", E1, l1, r1, ex)
            c2 = describe(fc, H, "NH-DMRG", E2, l2, r2, ex)
            np.random.seed(seed)
            fc2 = fermionchain.Fermionic_Chain(n)
            if version == "python": fc2.setup_python()
            else: fc2.setup_cpp(version=3)
            fc2.maxm = 64; fc2.nsweeps = 12
            fc2.set_hamiltonian(build(fc2, n, tr, 1.0))
            with warnings.catch_warnings(record=True) as rec, contextlib.redirect_stdout(io.StringIO()):
                warnings.simplefilter("always")
                e = fc2.gs_energy()
            print("      gs_energy() of a fresh chain = %s  |E - exact E0| = %.2e  (Python warnings raised: %d)"
                  % (np.array2string(np.asarray(e), precision=6), abs(e - ex[0]), len(rec)))
            sys.stdout.flush()
```

Observed:

```
8 sites, t_r/t_l = 0.05, maxm=64, exact E0 = -1.56943303, next -1.39851825
   3 seed 0
      imaginary time  E = -1.568296+2.948294e-06j  |E - exact E0| = 1.14e-03   certificate 7.43e-03   ||psil|| = 1.04e+02 ||psir|| = 1.04e+02  <psil|psir> = 1.000
                      residuals per unit norm: right 6.72e-05, left 7.12e-05;  certificate of the same pair rescaled to ||psil|| = ||psir||: 7.43e-03, to ||psir|| = 1: 7.76e-01
      NH-DMRG         E = -1.828634+1.182815e-08j  |E - exact E0| = 2.59e-01   certificate 5.16e-01   ||psil|| = 2.21e+00 ||psir|| = 2.21e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 2.21e-01, left 2.34e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.16e-01, to ||psir|| = 1: 1.14e+00
      gs_energy() of a fresh chain = -1.568296+7.621805e-06j  |E - exact E0| = 1.14e-03  (Python warnings raised: 0)
   3 seed 1
      imaginary time  E = -1.568293-2.304666e-07j  |E - exact E0| = 1.14e-03   certificate 7.43e-03   ||psil|| = 1.04e+02 ||psir|| = 1.04e+02  <psil|psir> = 1.000
                      residuals per unit norm: right 6.06e-05, left 7.11e-05;  certificate of the same pair rescaled to ||psil|| = ||psir||: 7.43e-03, to ||psir|| = 1: 7.75e-01
      NH-DMRG         E = -1.828638+5.847582e-10j  |E - exact E0| = 2.59e-01   certificate 5.16e-01   ||psil|| = 2.21e+00 ||psir|| = 2.21e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 2.34e-01, left 2.21e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.16e-01, to ||psir|| = 1: 1.08e+00
      gs_energy() of a fresh chain = -1.568292-5.300856e-06j  |E - exact E0| = 1.14e-03  (Python warnings raised: 0)
   python seed 0
      imaginary time  E = -1.568322+8.577192e-07j  |E - exact E0| = 1.11e-03   certificate 5.94e-04   ||psil|| = 1.05e+02 ||psir|| = 1.05e+02  <psil|psir> = 1.000
                      residuals per unit norm: right 5.68e-06, left 3.18e-06;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.94e-04, to ||psir|| = 1: 3.48e-02
      NH-DMRG         E = -1.828638+1.797683e-10j  |E - exact E0| = 2.59e-01   certificate 5.16e-01   ||psil|| = 2.21e+00 ||psir|| = 2.21e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 2.34e-01, left 2.21e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.16e-01, to ||psir|| = 1: 1.08e+00
      gs_energy() of a fresh chain = -1.568313-5.493053e-07j  |E - exact E0| = 1.12e-03  (Python warnings raised: 0)
   python seed 1
      imaginary time  E = -1.568309+2.286583e-07j  |E - exact E0| = 1.12e-03   certificate 2.55e-03   ||psil|| = 1.05e+02 ||psir|| = 1.05e+02  <psil|psir> = 1.000
                      residuals per unit norm: right 2.20e-05, left 2.44e-05;  certificate of the same pair rescaled to ||psil|| = ||psir||: 2.55e-03, to ||psir|| = 1: 2.67e-01
      NH-DMRG         E = -1.828638-3.02393e-10j  |E - exact E0| = 2.59e-01   certificate 5.16e-01   ||psil|| = 2.21e+00 ||psir|| = 2.21e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 2.34e-01, left 2.21e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.16e-01, to ||psir|| = 1: 1.08e+00
      gs_energy() of a fresh chain = -1.568278+6.902374e-06j  |E - exact E0| = 1.15e-03  (Python warnings raised: 0)
10 sites, t_r/t_l = 0.05, maxm=64, exact E0 = -1.98018123, next -1.83841288
   3 seed 0
      imaginary time  E = -1.964305-0.000171j  |E - exact E0| = 1.59e-02   certificate 2.17e+00   ||psil|| = 1.28e+03 ||psir|| = 1.28e+03  <psil|psir> = 1.000
                      residuals per unit norm: right 1.69e-03, left 1.50e-03;  certificate of the same pair rescaled to ||psil|| = ||psir||: 2.17e+00, to ||psir|| = 1: 2.47e+03
      NH-DMRG         E = -2.447284+3.083118e-05j  |E - exact E0| = 4.67e-01   certificate 4.16e-01   ||psil|| = 2.19e+00 ||psir|| = 2.19e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 1.85e-01, left 1.90e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 4.16e-01, to ||psir|| = 1: 9.11e-01
      gs_energy() of a fresh chain = -2.681983+0.000505j  |E - exact E0| = 7.02e-01  (Python warnings raised: 0)
   3 seed 1
      imaginary time  E = -1.964851+0.000351j  |E - exact E0| = 1.53e-02   certificate 1.93e+00   ||psil|| = 1.29e+03 ||psir|| = 1.29e+03  <psil|psir> = 1.000
                      residuals per unit norm: right 1.33e-03, left 1.49e-03;  certificate of the same pair rescaled to ||psil|| = ||psir||: 1.93e+00, to ||psir|| = 1: 2.48e+03
      NH-DMRG         E = -2.561883+0.140209j  |E - exact E0| = 5.98e-01   certificate 5.69e-01   ||psil|| = 2.28e+00 ||psir|| = 2.28e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 2.49e-01, left 2.22e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 5.69e-01, to ||psir|| = 1: 1.15e+00
      gs_energy() of a fresh chain = -2.685689+0.000376j  |E - exact E0| = 7.06e-01  (Python warnings raised: 0)
   python seed 0
      imaginary time  E = -1.966066+0.000139j  |E - exact E0| = 1.41e-02   certificate 1.56e+00   ||psil|| = 1.29e+03 ||psir|| = 1.29e+03  <psil|psir> = 1.000
                      residuals per unit norm: right 1.05e-03, left 1.21e-03;  certificate of the same pair rescaled to ||psil|| = ||psir||: 1.56e+00, to ||psir|| = 1: 2.01e+03
      NH-DMRG         E = -2.449298-0.002643j  |E - exact E0| = 4.69e-01   certificate 4.43e-01   ||psil|| = 2.37e+00 ||psir|| = 2.37e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 1.87e-01, left 1.85e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 4.43e-01, to ||psir|| = 1: 1.04e+00
      gs_energy() of a fresh chain = -2.453834+0.002402j  |E - exact E0| = 4.74e-01  (Python warnings raised: 0)
   python seed 1
      imaginary time  E = -1.949236+0.000978j  |E - exact E0| = 3.10e-02   certificate 1.59e+01   ||psil|| = 1.08e+03 ||psir|| = 1.08e+03  <psil|psir> = 1.000
                      residuals per unit norm: right 1.17e-02, left 1.48e-02;  certificate of the same pair rescaled to ||psil|| = ||psir||: 1.59e+01, to ||psir|| = 1: 1.71e+04
      NH-DMRG         E = -2.462496-0.00047j  |E - exact E0| = 4.82e-01   certificate 4.83e-01   ||psil|| = 2.11e+00 ||psir|| = 2.11e+00  <psil|psir> = 1.000
                      residuals per unit norm: right 1.82e-01, left 2.28e-01;  certificate of the same pair rescaled to ||psil|| = ||psir||: 4.83e-01, to ||psir|| = 1: 1.02e+00
      gs_energy() of a fresh chain = -2.642751+0.082787j  |E - exact E0| = 6.68e-01  (Python warnings raised: 0)
```

**Reviewer (CONFIRMED)**: On the open interacting Hatano-Nelson chain at t_r/t_l = 0.05 with 10 sites, the default non-Hermitian gs_energy() on v3 and "python" keeps the stalled NH-DMRG pair over the imaginary-time pair, because nhlevels.gs_energy_imaginary_time compares the two by nhdmrg()'s certificate on states with <psil|psir> = 1, which is the residual per unit norm times sqrt(kappa) of the pair. The pair kept is 0.43 to 0.71 from the exact E0 = -1.98018123 (22 to 36% of |E0|) and below the whole spectrum. The pair dropped is 0.010 to 0.028 away. I measured this inside one gs_energy() call, 9 of 9 runs: 3 seeds on v3 and 3 on "python" at nsweeps=12 and maxm=64, one run per backend with the library defaults (nsweeps=15, maxm=30), and one "python" run at nsweeps=40. The result is marked unconverged and a warning is printed, so nothing is silent. The defect is the choice between two uncertified pairs. The window is narrow at this size: at 10 sites and t_r/t_l = 0.1 (kappa 1.0e4) and at 8 sites and 0.05 (kappa 1.1e4) the right pair is kept, with a margin of 12 to 200 in the certificate. The exact kappa of the ground level at 10 sites and 0.05 is 1.19e6 from ED, not 1.6e6, which is the squared norm of the approximate pair.

I could not refute it. I read the code with git show 6541732e (the local checkout has moved to 67238da2 with uncommitted pyitensor edits, so I did not read the working tree), and ran everything on the frozen tree on d22.

Reproduction. The hunter solved the two candidate pairs on one chain and gs_energy() on another, so the random starts differed. I removed this weakness: I wrapped nhlevels.ground_pair and nhdmrg.nhdmrg and captured both pairs inside one gs_energy() call. In 9 of 9 calls at 10 sites and t_r/t_l = 0.05 the returned energy is the NH-DMRG one. The imaginary-time pair has certificate 1.96 to 13.3, residual per unit norm 1.5e-3 to 1.2e-2, and energy 9.7e-3 to 2.8e-2 from E0. The NH-DMRG pair has certificate 0.355 to 0.950, residual per unit norm 0.18 to 0.25, and energy 0.43 to 0.705 from E0, with Re E between -2.40 and -2.68, below the lowest level.

Anchor. I checked the exact value two ways. The Hermitian twin with hopping sqrt(t_r t_l) gives E0 = -1.9801812313. scipy.linalg.eig of the non-Hermitian 1024 x 1024 matrix itself gives min Re E = -1.9801812311, 1.2e-10 apart. The same eig gives kappa = 1.186e6 for the ground level, so sqrt(kappa) = 1.09e3, which is the norm 1.1e3 to 1.3e3 of the imaginary-time pair. This confirms the mechanism: any pair near the true level carries a factor of about 1e3 in the certificate, and the stalled pair (norms 1.7 to 4.4) does not.

Probe attacks that failed. Sweeps: nsweeps=40 at maxm=64 stalls the same (0.463 off, certificate 0.889), and three single attempts at nsweeps=40 are 0.48 to 1.52 off. Bond dimension: maxm=64 holds the exact state of 10 sites, so this is not truncation. Inherited defaults: with the library defaults the result is the same (0.694 off on v3, 0.433 on "python"). Seeds: 6 seeds at the pinned schedule, all the same. Tolerance: the two candidates differ by a factor 17 to 70 in energy error, far above any solver noise.

Documented or known. The rule file and the guide state the rule as "keeps the pair of smaller residual" and "keeping the better of the two", and the comment in nhlevels.py says "the better of the two pairs is kept". The result contradicts this intent. The lead of docs/audit_2026_11_21_hole_hunt.md ("compares certificate residuals only, never real parts", read, not run) is a different mechanism: a converged NH-DMRG pair on a non-lowest level. docs/nh_eigensolver_plan.md knows kappa of 1e5 to 1e7 on this chain for the block Davidson solver, and says "What was not run: ... any ill-conditioned chain on MPS". So this is a new measurement and not a recorded item.

Extent. Control runs on "python", two seeds each: t_r/t_l = 0.3 passes the certificate (5.3e-7), 0.2 hands over to NH-DMRG which converges (5e-13 from E0), 0.1 keeps the imaginary-time pair (certificate 0.017 to 0.025 against 0.31, 1.2e-3 from E0), 8 sites at 0.05 keeps it too (2.4e-3 against 0.52). The defect appears between kappa 1e4 and 1e6 at this accuracy of the imaginary-time route. I did not run larger chains, where kappa grows.

The fix, checked on the measured pairs without running it in the code. The order by residual per unit norm picks the pair closer to E0 in all 9 failing calls, and picks the same pair as the present rule in the 4 control calls where both pairs exist and one is kept. So it would change no number in the controls.

What I did not check: the hunter's statement that the test chains have kappa of 1 to 30. I read tests/test_nh_levels.py and the tests of the choice use a 6-site chain with a faked NH-DMRG residual of 1.0, which is consistent with it.

Struck by the reviewer:

- kappa 1.6e6 of the true ground pair: the exact value from scipy.linalg.eig is 1.186e6 (sqrt 1.09e3). The 1.6e6 is the squared norm of the approximate imaginary-time pair. A correction of the number, the mechanism stands.
- The fix's support "this order agrees with the distance to the exact level in all eight comparisons" holds only for the choice between the two routes, where the residuals per unit norm are two decades apart. It is not a general order by energy error on this chain: among single NH-DMRG attempts the attempt with the smallest residual per unit norm (0.139, seed 46) is 0.40 from E0 while attempts at 0.153 are 0.165 away, and the imaginary-time route itself reports a Ritz value at relative residual 1.3e-4 that lies 0.045 below E0.
- "in 4 of 4 runs" came from a probe where gs_energy() and the two pairs were solved on different chains. It is replaced by 9 of 9 calls with both pairs captured inside the same gs_energy() call.

**Suggested fix** (hunter): When both pairs miss the tolerance, choose between them by the residual per unit norm of each state, max(||H r - E r||/||r||, ||H^dagger l - E^* l||/||l||) over the scale, which is the backward error and the number block_davidson_pairs already reports as its certificate. In the repro this order agrees with the distance to the exact level in all eight comparisons (1e-3 to 1.5e-2 against 0.19 to 0.25 at 10 sites). The pass or fail test can keep nhdmrg()'s certificate as it is, since at 8 sites its sqrt(kappa) factor refuses a pair whose energy is 1.1e-3 off, which is right; storing kappa = ||psil|| ||psir|| next to the residual would tell the caller why. A different design decision is whether the certificate itself should be per unit norm with kappa reported apart; that one is for the author. This changes returned numbers only on chains where both routes fail the certificate, that is ill-conditioned levels. I did not run the fix.

**Reviewer on the fix**: I agree with the fix for the choice at nhlevels.py lines 348 to 349: compare the two failing pairs by the residual per unit norm of each state. On the measured pairs it picks the pair closer to E0 in 9 of 9 failing calls, and the same pair as today in the 4 control calls (t_r/t_l = 0.1 and 0.2 at 10 sites, 0.05 at 8 sites), so it moves numbers only where the present rule is wrong. It is also the certificate the author already picked for the block Davidson solver on 2026-11-30 (r per unit norm, with kappa*r carried next to it), so it makes the two routes consistent. The fix was not run in the code, by the hunter or by me.

Three remarks. First, the comparison must recompute the NH-DMRG number per unit norm from psil2 and psir2, since self._nh_last_residual holds the biorthonormalized certificate; the norms are one dot product each. Second, the residual per unit norm should not be sold as an order by energy error on such a chain. It works here because the two routes are two decades apart (1.5e-3 to 1.2e-2 against 0.18 to 0.25). Among single NH-DMRG attempts it does not order well, and the imaginary-time route reports a Ritz value at relative residual 1.3e-4 that is 0.045 below E0. So the stored pair should carry kappa = ||psil|| ||psir|| / |<psil|psir>| next to the residual, as the hunter says. Third, the per-unit number loses what the present certificate does catch: a left and a right state that are good eigenvectors but pair badly. I would keep the pass or fail test on the present certificate for now, as the hunter proposes, and use the per-unit number only for the choice between two failures.

The fix as written leaves the same bias inside nhdmrg() itself, in the best-of-ntries line `if best is None or resid<best[0]` (first new candidate below). Whether the certificate itself becomes per unit norm with kappa reported apart is a design decision for the author. With the present certificate the true pair of this chain needs a residual per unit norm below 9e-8 to pass tol=1e-4, and the imaginary-time route reaches 1.2e-7 already on the well-conditioned chain at t_r/t_l = 0.3.

Other defects the reviewer met:

- nhdmrg()'s own best-of-ntries order has the same kappa bias (src/dmrgpy/nhdmrg.py, `if best is None or resid<best[0]`, the certificate on states with <psil|psir> = 1). Measured with single attempts (ntries=1) on the 10-site chain at t_r/t_l = 0.05, maxm=64, nsweeps=12, exact E0 = -1.98018123: on "python" 2 of 8 attempts (seeds 42 and 44) end at E = -2.14506, 0.165 from E0, with norms 48 to 55 and certificates 7.3 and 8.5, while the attempts the order ranks best (certificates 0.52 to 0.74, norms 2.3 to 3.5) are 0.47 to 0.63 from E0. So the attempt three times closer loses. The effect is modest, since every attempt is stalled, and the residual per unit norm does not order these attempts well either (0.139 for an attempt 0.40 off, 0.153 for the ones 0.165 off). It matters for nh_gs_method="nhdmrg", and for the routes that have no imaginary-time pair (v2, julia_live, a conserved sector). Low severity, no fix tested.
- The uncertified non-Hermitian ground state is reported by print() only, not by warnings.warn. In 13 gs_energy() calls that ended with chain._gs_unconverged set (9 at 10 sites and t_r/t_l = 0.05, 2 at 0.1, 2 at 8 sites), warnings.catch_warnings(record=True) with simplefilter("always") recorded 0 Python warnings, on v3 and "python". The messages come from print in nhdmrg.nhdmrg, nhlevels.gs_energy_imaginary_time and groundstate.warn_unconverged, whose docstring states the print as intended. The author's pick of 2026-12-01 in docs/nh_eigensolver_plan.md says an uncertified result is returned with its certificate and a RuntimeWarning that names it, on every method. A caller who filters or escalates warnings (pytest -W error, a batch job that logs warnings) does not see this one. I did not find it in the open lists I searched, but I only grepped the plan and the 2026-10-23 and 2026-11-21 records, so it may be known. Low severity.
- Lead, not confirmed as a defect: the printed advice "consider raising nsweeps, maxm or krylovdim" does not help on this chain. At maxm=64 the MPS of 10 sites is exact, and at nsweeps=40 one gs_energy() call and three single NH-DMRG attempts stall the same way (0.46 to 1.52 from E0). krylovdim and restarts were not varied.

### 13. submode="EX" on ED for a non-Hermitian H raises an opaque ValueError from pair_left_right when more than six levels beyond the kept ones share the real part at the cut: nex = 25 to 30 on the 6-site PT-symmetric XX chain (16 levels at Re E = 0), and nex = 1 and 2 on an 8-site ferromagnet in an imaginary field, whose levels are all distinct.

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `nh-eigensolver` &middot; cluster `nh-5`

**Status**: FIXED in `26593d4c` and `ce482d73`, NUMBERS CHANGE. EX on ED takes its left states by eigenvalue (`dcex._true_left_states`, every eigenvector of H^dagger in the tie window of a kept level, paired by `pair_left_right`), widening the ARPACK search above maxsize, and `blockdavidson._biorthogonal_coefficients` tests G^(1/2) M, never the formed M^dag G^+ M. On the 6-site PT chain nex=28 raised and now agrees with the dual-basis sum to 2.2e-13, nex=31 to 33 were wrong by up to 5.4e-2 of a peak of 0.619 and are now exact; the 8-site ferromagnet at nex=1 and 2 raised and is exact. Pinned by `tests/test_audit_2026_12_06_nh.py`.

**Where**: src/dmrgpy/dcex.py:251-252 (k = min(dim, n+6); lowest_states(dagger(h), n=k)), src/dmrgpy/algebra/blockdavidson.py:408-430 (_biorthogonal_coefficients raises), src/dmrgpy/algebra/algebra.py:445-467 (eigen_order: imaginary part ascending inside a tie, which reverses for H^dagger)

Expected: the EX sum over the nex lowest levels with their true left states, as the route gives at every other nex (I measured it against the exact sum with the dual basis: 2e-11 or less wherever it runs). What happens: _true_left_states takes the n+6 lowest states of H^dagger in eigen_order. The eigenvalues of H^dagger are the conjugates, so inside a set of levels that share a real part the order by imaginary part is reversed: the right basis holds the members of smallest Im E and the left basis the members of largest Im E. With a tied set of g levels of which m are kept, the left basis misses the partners as soon as g > m + 6. The assignment then pairs a right state with the left state of another level, their overlap is exactly zero, and pair_left_right raises "the left states of a group are (near) orthogonal to its right states". The message names neither nex nor the tie. Measured: the ferromagnetic Heisenberg chain of 8 sites with i 0.2 Sz_total has nine distinct levels -1.75 + 0.2 i m, and nex=1 and 2 raise while nex=3 to 10 run; the PT chain of the plan raises for six of the eleven nex between 20 and 30. This is a crash and not a wrong number: a wrong pairing has overlap zero, so I found no nex where it passes silently. It is the rule of .claude/rules/non-hermitian.md for biorthogonal_ground_state ("takes its left state by its eigenvalue, never by a sort of dagger(h)") not applied to this newer call. Why the tests pass through it: test_ex_on_a_truncated_basis_keeps_the_true_residues picks nex at "the first cut between two levels" on the non-reciprocal chain, whose tied sets are conjugate pairs, inside the margin of six.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nh-eigensolver/repro_ex_cut.py
```

```python
# submode="EX" on ED for a non-Hermitian H: which nex run and which raise, against the levels at the cut
import numpy as np
import scipy.linalg as dlg
from dmrgpy import spinchain
from dmrgpy.algebra import algebra

def pt(n=6, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
    for i in range(n):
        h = h + 1j * g * (-1)**i * sc.Sz[i]
    sc.mode = "ED"; sc.set_hamiltonian(h)
    return sc, h

def fm(n=8, g=0.2):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h - (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1])
    for i in range(n):
        h = h + 1j * g * sc.Sz[i]
    sc.mode = "ED"; sc.set_hamiltonian(h)
    return sc, h

es = np.linspace(-1., 6., 50)
for label, make, nexs in (("PT-symmetric XX chain, 6 sites, i 0.3 (-1)^i Sz_i", pt, range(20, 31)),
                          ("ferromagnetic Heisenberg chain, 8 sites, i 0.2 Sz_total", fm, range(1, 11))):
    ch, h = make()
    m = ch.get_ED_obj().MO2matrix(h)
    w = dlg.eigvals(m.toarray() if hasattr(m, "toarray") else np.asarray(m))
    w = w[algebra.eigen_order(w)]
    print(label)
    for nex in nexs:
        ch, h = make()
        tied = int(np.sum(np.abs(w.real - w[nex - 1].real) < 1e-9))
        same = int(np.sum(np.abs(w - w[nex - 1]) < 1e-9))
        try:
            ch.get_dynamical_correlator(submode="EX", name=(ch.Sz[0], ch.Sz[0]), es=es, delta=0.2, nex=nex)
            out = "runs"
        except Exception as err:
            out = "raises %s: %s" % (type(err).__name__, str(err))
        print("   nex=%2d  last kept level %s: %d levels with this value, %d with this real part  ->  %s"
              % (nex, np.array2string(w[nex - 1], precision=4, suppress_small=True), same, tied, out))
```

Observed:

```
PT-symmetric XX chain, 6 sites, i 0.3 (-1)^i Sz_i
   nex=20  last kept level -0.5466+0.2012j: 2 levels with this value, 8 with this real part  ->  runs
   nex=21  last kept level -0.303-0.2012j: 1 levels with this value, 4 with this real part  ->  runs
   nex=22  last kept level -0.303-0.j: 2 levels with this value, 4 with this real part  ->  runs
   nex=23  last kept level -0.303+0.j: 2 levels with this value, 4 with this real part  ->  runs
   nex=24  last kept level -0.303+0.2012j: 1 levels with this value, 4 with this real part  ->  runs
   nex=25  last kept level -0.-0.2012j: 4 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 0.0e+00
   nex=26  last kept level -0.-0.2012j: 4 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 0.0e+00
   nex=27  last kept level 0.-0.2012j: 4 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 1.1e-50
   nex=28  last kept level 0.-0.2012j: 4 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 3.7e-49
   nex=29  last kept level 0.-0.j: 8 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 6.2e-48
   nex=30  last kept level 0.-0.j: 8 levels with this value, 16 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 2.9e-47
ferromagnetic Heisenberg chain, 8 sites, i 0.2 Sz_total
   nex= 1  last kept level -1.75-0.8j: 1 levels with this value, 9 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 0.0e+00
   nex= 2  last kept level -1.75-0.6j: 1 levels with this value, 9 with this real part  ->  raises ValueError: pair_left_right: the left states of a group are (near) orthogonal to its right states, smallest singular value of M^dag G^+ M 0.0e+00
   nex= 3  last kept level -1.75-0.4j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 4  last kept level -1.75-0.2j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 5  last kept level -1.75+0.j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 6  last kept level -1.75+0.2j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 7  last kept level -1.75+0.4j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 8  last kept level -1.75+0.6j: 1 levels with this value, 9 with this real part  ->  runs
   nex= 9  last kept level -1.75+0.8j: 1 levels with this value, 9 with this real part  ->  runs
   nex=10  last kept level -1.6739-0.6j: 1 levels with this value, 9 with this real part  ->  runs
```

**Reviewer (CONFIRMED, NARROWED)**: submode="EX" on ED for a non-Hermitian H takes its left states from the n+6 lowest states of dagger(h) in eigen_order (src/dmrgpy/dcex.py:251-252). Inside a set of levels that share a real part this order is reversed with respect to H, so the left basis holds the members of largest Im E and the right basis the members of smallest Im E. When the tied set has g members, m of them kept, and g > m+6, the left states of some kept levels are missing. Two things then happen, and which one depends on how many left states of a kept level are among the n+6.

(a) No left state of a kept level is there: pair_left_right raises ValueError "the left states of a group are (near) orthogonal to its right states", which names neither nex nor the tie. Measured: nex=25 to 30 on the 6-site PT-symmetric XX chain (16 levels at Re E=0), and nex=1 and 2 on the 8-site ferromagnet with i 0.2 Sz_total (nine distinct levels -1.75+0.2im). The exact answer exists there: nex=28 on the PT chain is a clean cut, and the FM levels are all distinct.

(b) Some but not all left states of a degenerate kept level are there: the call RETURNS, with no warning, left states that are not left eigenvectors. Measured on the same PT chain at nex=31, 32 and 33: left residual ||H^dag L - conj(E) L||/||L|| = 0.2, |L^dag R - 1| up to 230, ||L|| up to 295, and the residue of the wholly kept 4-fold level E=-0.2012i is wrong (Sz0,Sz0: +0.0105+0.0070i, +0.0225+0.0074i, -0.0032+0.0274i against the exact +0.018787). The curve is off the exact sum by 1.7e-2, 1.3e-2 and 5.4e-2 against a peak of 0.619 for (Sz0,Sz0), and by 0.134 against a peak of 0.120 for (Sz0,Sz1) at nex=33. The same happens when nex cuts one exactly degenerate level of more than n+6 members: on a normal SU(2)-symmetric chain with a 9-fold ground level, nex=1 gives 2.87 times and nex=2 gives 0.63 times the value of the Hermitian convention (projector on the kept span, which the Hermitian route reproduces to 3e-17 at g=0).

The silent case passes because the guard of _biorthogonal_coefficients tests the smallest singular value of the product M^dag G^+ M against 1e-24, while the product is formed in floating point with a rounding of about 1e-16 of its largest value.

Everywhere else the route is exact: 2e-13 or less against the dual-basis sum at every clean cut that is not affected.

Reproduction. I ran my own scripts on d22 against <d22-tree> (6541732e; dcex.py and algebra/ are identical at the local HEAD 67238da2). All probes are ED, so there is no sweep schedule and no random start to pin. The raises of the candidate reproduce exactly: PT chain nex=25 to 30, FM chain nex=1 and 2, same message. The mechanism also reproduces: for the FM chain at nex=1 the right level is -1.75-0.8i and the 7 left values of dagger(h) have conjugates -1.75+0.8i down to -1.75-0.4i, all with overlap 0 with the right state; with 9 left values the last one has overlap 1.

Attacks that failed. (1) Documented or intended: no. docs/nh_eigensolver_plan.md says only "ED now takes the true left states"; the margin of six is nowhere recorded as a limit, and .claude/rules/non-hermitian.md states the opposite rule for biorthogonal_ground_state ("never by a sort of dagger(h)"). No known_issue file and no "Left open" entry covers it. (2) Wrong probe: the anchor is independent (scipy.linalg.eig and inv(VR) as the dual basis, cond(VR)=7.4 on the PT chain and 1.0 on the FM chain, so no level is defective). The runs that work agree with it to 2.7e-13 or better. (3) The exact answer exists where the call raises: peak 0.398 for the FM chain at nex=1 and 2, and a patch that takes the left states by eigenvalue returns it to 1.7e-16 and 4.5e-14 (PT nex=28).

What did not survive. The sub-claim "This is a crash and not a wrong number ... I found no nex where it passes silently" is false on the hunter's own PT chain. The hunter scanned nex=20 to 30; at nex=31, 32, 33 the call returns with zero warnings and wrong left states (probe3, probe4, probe5). At nex=31 the group of the four right states at -0.2012i gets one true left state and three left states of the E=0 level (conj left values Im [-2.8e-17, -1.1e-16, -0.2012, -9.6e-17]); M has singular values [0.76, 8.9e-16, 4.8e-16, 9.4e-17], and kappa comes out 14.7 to 295 instead of a raise. The reference for the curve is clean although nex=31 to 33 cut the 8-fold E=0 level: that level has zero residue for these pairs (sum of |residues| 4e-31), so the exact sum over the 28 lowest, all whole, levels is the unique answer. The hunter's rule "raises as soon as g > m+6" is also not exact: it predicts a raise at nex=31 to 33 and the call runs. The claim that the tests pass because the test picks a cut on a chain whose tied sets are conjugate pairs stands (I read tests/test_dcex_non_hermitian.py).

Why the guard is silent (probe6, part H). With four orthonormal right states and left states made of one vector of their span plus three vectors orthogonal to all four, M has singular values [1, 3e-16, 1e-16, 6e-17], the computed M^dag G^+ M has [1, 1.7e-16, 3.9e-17, 4.4e-18], the threshold is 1e-24, and the function returns L' with |L'^dag R - 1| of 2.6 to 7.1 on three seeds. It raises only when the true left state overlaps one right state alone (probe5 part F) or when every entry of M is rounding (nex=25 to 30).

Severity. Raised from LOW to MEDIUM: a silent wrong residue with no warning, on ED, up to 110% of the peak for one pair. It needs a tied real-part set of more than m+6 levels at the cut, which the default nex=20 does not meet on these two chains (PT nex=20 and FM nex=20 both run and are exact).

Not measured: the ARPACK branch above maxsize=2000 (11 sites or more), and pair_left_right inside block_davidson_pairs.

Struck by the reviewer:

- "This is a crash and not a wrong number: a wrong pairing has overlap zero, so I found no nex where it passes silently." Struck: nex=31, 32 and 33 on the same 6-site PT chain return silently with left residuals of 0.2, |L^dag R - 1| up to 230, and the curve off by up to 5.4e-2 of a peak of 0.619 (Sz0,Sz0) and 0.134 against a peak of 0.120 (Sz0,Sz1).
- "With a tied set of g levels of which m are kept, the left basis misses the partners as soon as g > m + 6 ... and pair_left_right raises." Narrowed: g > m+6 is necessary; the call raises only when a kept level has none of its left states among the n+6, and returns wrong left states when a degenerate kept level has some of them (PT nex=31 to 33: rule says raise, call runs).
- "numbers_change: false" and "The change turns a raise into a result and moves no number that is returned today." Struck: the fix changes the returned numbers at PT nex=31 to 33 (by 1.3e-2 to 5.4e-2) and at a cut inside a degenerate level of more than n+6 members (factor 2.87 and 0.63 on the SU(2) chain), so it needs an entry in docs/numerical_changes.md.
- Severity LOW. Raised to MEDIUM because of the silent case.

**Suggested fix** (hunter): Take the left states by eigenvalue and not by a sort of dagger(h), as biorthogonal_ground_state does. Below maxsize one scipy.linalg.eig(h, left=True, right=True), or the eigenvectors of dagger(h) for all eigenvalues, gives every left state, and the ones whose conjugate value is nearest each kept level are selected; this also removes the second diagonalization per call of the performance finding. Above maxsize, grow k until every kept level has a left value within the tie window of its conjugate, and raise a ValueError that names nex and the tied set when ARPACK cannot give it. For a cut inside an exactly degenerate level (nex=25 to 30 on the PT chain) the kept residue is not unique, so that case deserves its own message asking for a nex at the edge of the level. The change turns a raise into a result and moves no number that is returned today.

**Reviewer on the fix**: I agree with the direction, taking the left states by eigenvalue, and I tried it as a patch inside probe6 (dense case): every eigenvector of dagger(h) whose conjugate value is inside the tie window of a kept level goes to pair_left_right. It turns the raises into the exact sum (FM nex=1 and 2 at 1.7e-16, PT nex=28 at 4.5e-14), repairs the silent cases (PT nex=31 to 33 at 2e-14 to 4e-14, SU(2) nex=1 and 2 at 1e-17 of the Hermitian convention), and leaves the working nex unchanged to the printed digits. Below maxsize it costs nothing, since lowest_states(dagger(h)) already does a full scipy.linalg.eig and then throws the rest away.

Four corrections to the suggested fix.

1. numbers_change is true. The fix moves the returned curve at PT nex=31 to 33 and at every cut inside a degenerate level of more than n+6 members, so it needs an entry in docs/numerical_changes.md.

2. I disagree with a separate raise for a cut inside an exactly degenerate level. With all left states of the level present, the least-norm rotation of _biorthogonal_coefficients gives a defined answer, and for a normal H it is the projector on the kept span, which is what the Hermitian route returns silently for the same cut (2.8e-17 at g=0). Such cuts also run today (PT nex=19, 22, 34, 35), so a raise there would turn results into errors. A warning is the most it deserves.

3. The fix of the selection is not enough alone. The guard of _biorthogonal_coefficients (blockdavidson.py:424-428) should not test the smallest singular value of the formed product M^dag G^+ M against KAPPA_MAX^-2: the product carries a rounding of about 1e-16 of its largest value, so a rank-deficient group passes. Test the singular values of G^(+1/2) M instead, relative to the largest, with a threshold above rounding. KAPPA_MAX=1e12 cannot be resolved through the squared product in any case.

4. _true_left_states should measure what it returns, as the docstring of pair_left_right promises ("the final measurement shows it"): ||H^dag L - conj(E) L||/||L|| and |L^dag R - 1| are two cheap products on ED, and they read 0.2 and 230 in the silent case. A raise or a warning on them closes the hole whatever the selection does.

For the branch above maxsize, growing k until the left values cover the whole tied set at the cut is reasonable, but I did not run that branch (it needs 11 sites or more), so the ARPACK half of the fix is untested by me. One scipy.linalg.eig(h, left=True, right=True) also works for the dense case; its VL is not dual to VR inside a degenerate level, but the rotation of pair_left_right handles that.

Other defects the reviewer met:

- The singularity guard of _biorthogonal_coefficients (src/dmrgpy/algebra/blockdavidson.py:424-428) does not fire for a rank-deficient group when one left state overlaps several right states. It compares the smallest singular value of the computed product W = M^dag G^+ M with KAPPA_MAX^-2 * max(1, s0) = 1e-24, but W is formed in floating point with a rounding of about 1e-16 of s0, so its smallest singular value comes out at 1e-18 to 1e-16 and the function returns. Measured in probe6 part H on three seeds: M with singular values [1, 3e-16, 1e-16, 6e-17], computed W with [1, 1.7e-16, 3.9e-17, 4.4e-18], and a returned L' with |L'^dag R - 1| of 6.7, 2.6 and 7.1 and norms of 5 to 487, all below KAPPA_MAX so the kappa check passes too. It raises only when the true left state overlaps one right state alone (probe5 part F, s = 2.8e-33) or when all of M is rounding. This is what lets submode="EX" return wrong residues at nex=31 to 33 on the 6-site PT chain. pair_left_right is also called by block_davidson_pairs (blockdavidson.py:985) for the left states of the MPS solver; I did not measure a failure there, so that half is a lead. Fix: test the singular values of G^(+1/2) M relative to the largest, and check |L'^dag R - 1| after the rotation.
- Lead, not measured: the same n+6 selection above maxsize=2000 goes through ARPACK (algebra.lowest_states, which="SR", over-request and truncate), where the comment in lowest_states already says a degenerate level can lose copies. A degenerate kept level with part of its left states missing would take the silent path measured here. It needs a non-Hermitian ED chain of 11 sites or more to probe.

### 14. set_gaussian_basis rebinds basis.chain on a shared GaussianBasis, so after one basis is set on two chains (a U scan), the first chain's natural_basis() and original_correlation_matrix() measure the second chain: <n_imp,up> reads 0.6848 (the U=6 chain) against its own 0.5931 at U=0.5

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `gaussian` &middot; cluster `gaussian-3`

**Status**: FIXED in `37d3befe`. `set_gaussian_basis` copies a basis already bound to another chain, so the first chain of a scan keeps measuring itself: <n_imp,up> 0.6848 (the other chain) to 0.5931 (its own). Pinned by `tests/test_audit_2026_12_06_gaussian.py`.

**Where**: src/dmrgpy/fermionchain.py:71 (basis.chain = self), src/dmrgpy/gaussianbasis.py:170-215 (original_correlation_matrix / natural_basis read self.chain)

Expected: fc.gaussian_basis.natural_basis() and original_correlation_matrix() measure the state of fc, as their docstrings say ("a state of the chain written in this basis"). What happens: set_gaussian_basis does basis.chain = self on the object it receives, so every chain that was given that object shares it. The natural use is to build one reference basis and set it on several chains, for example a scan in U. That leaves every earlier chain's fc.gaussian_basis pointing at the last chain, and its natural_basis and original_correlation_matrix silently return the last chain's data. Measured on ED with 4 spinful orbitals: impurity at orbital 0, -0.3 Nup[0], chain a at U=0.5, chain b at U=6.0, one basis from h with nf=4 and fixed=[0]. After fb.set_gaussian_basis(b, Hb), fa.gaussian_basis.original_correlation_matrix(mode="ED") differs from fa's own matrix by up to 0.158. Its <n_imp,up> is 0.6848 against fa's 0.5931, a 15% excess. A plain site-basis chain at U=0.5 with no basis code gives exactly 0.5931161310, and at U=6.0 it gives 0.6848232072, so the value read off fa is chain b's. fa's natural_basis then equals fb's exactly, which is the wrong basis for a set_gaussian_basis(fc.gaussian_basis.natural_basis()) step on fa. Why it survived: test_a_copy_keeps_its_own_basis checks copy and deepcopy of a chain, not one basis object set on two chains. anderson_chain builds a new basis per chain, so the library's own routes never share one.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/gaussian/p5_shared.py ; same runner with .../hunt/gaussian/p5b_anchor.py
```

```python
# One GaussianBasis set on two chains (a U scan): set_gaussian_basis rebinds
# basis.chain, so the first chain's natural_basis measures the second chain.
import numpy as np
from dmrgpy import fermionchain
n = 4
h = -np.eye(n, k=1)-np.eye(n, k=-1)
def chain(U):
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    H = sum(h[i, j]*(fc.Cdagup[i]*fc.Cup[j]+fc.Cdagdn[i]*fc.Cdn[j])
            for i in range(n) for j in range(n) if h[i, j] != 0)
    H = H + U*(fc.Nup[0]-0.5)*(fc.Ndn[0]-0.5) - 0.3*fc.Nup[0]
    return fc, H
fa, Ha = chain(0.5)
fb, Hb = chain(6.0)
b = fa.get_gaussian_basis(h=h, nf=n, fixed=[0])
fa.set_gaussian_basis(b, Ha)
na_alone = fa.gaussian_basis.natural_basis(mode="ED")
fb.set_gaussian_basis(b, Hb)
na_after = fa.gaussian_basis.natural_basis(mode="ED")
nb = fb.gaussian_basis.natural_basis(mode="ED")
print("fa.gaussian_basis is fb.gaussian_basis:", fa.gaussian_basis is fb.gaussian_basis)
print("fa.gaussian_basis.chain is fb:", fa.gaussian_basis.chain is fb)
print("|V(fa natural, before) - V(fa natural, after fb set)| =", np.max(np.abs(na_alone.V-na_after.V)))
print("|V(fa natural, after) - V(fb natural)| =", np.max(np.abs(na_after.V-nb.V)))
cm_a = fa.gaussian_basis.original_correlation_matrix(mode="ED")
cm_true = b.V.conj().T @ np.array(fa.get_correlation_matrix(mode="ED")) @ b.V
print("original_correlation_matrix of fa vs fa's own state: max diff", np.max(np.abs(cm_a-cm_true)))
print("<n_imp,up> fa from basis:", cm_a[0,0].real, " true:", cm_true[0,0].real)

# ---- anchor, p5b_anchor.py: no Gaussian-basis code at all ----
import numpy as np
from dmrgpy import fermionchain
n = 4
h = -np.eye(n, k=1)-np.eye(n, k=-1)
for U in (0.5, 6.0):
    fc = fermionchain.Spinful_Fermionic_Chain(n)
    H = sum(h[i, j]*(fc.Cdagup[i]*fc.Cup[j]+fc.Cdagdn[i]*fc.Cdn[j])
            for i in range(n) for j in range(n) if h[i, j] != 0)
    H = H + U*(fc.Nup[0]-0.5)*(fc.Ndn[0]-0.5) - 0.3*fc.Nup[0]
    fc.set_hamiltonian(H)
    print("U=%.1f site basis <Nup[0]> = %.10f" % (U, fc.vev(fc.Nup[0], mode="ED").real))
```

Observed:

```
p5_shared.py:
fa.gaussian_basis is fb.gaussian_basis: True
fa.gaussian_basis.chain is fb: True
|V(fa natural, before) - V(fa natural, after fb set)| = 1.4078809291813714
|V(fa natural, after) - V(fb natural)| = 0.0
original_correlation_matrix of fa vs fa's own state: max diff 0.1579237357590662
<n_imp,up> fa from basis: 0.6848232072487201  true: 0.5931161309871866

p5b_anchor.py:
U=0.5 site basis <Nup[0]> = 0.5931161310
U=6.0 site basis <Nup[0]> = 0.6848232072
```

**Reviewer (CONFIRMED, NARROWED)**: Fermionic_Chain.set_gaussian_basis (src/dmrgpy/fermionchain.py:71) does `basis.chain = self` on the caller's GaussianBasis object and stores that same object as self.gaussian_basis. When one basis is set on two chains (a U scan with one reference basis), every earlier chain's fc.gaussian_basis points at the last chain. Its original_correlation_matrix() and natural_basis() (src/dmrgpy/gaussianbasis.py:170-215, both read self.chain) then silently measure the last chain. Measured on ED, 4 spinful orbitals, impurity at orbital 0 with -0.3 Nup[0], chain a at U=0.5 and chain b at U=6.0: after fb.set_gaussian_basis(b, Hb), fa.gaussian_basis.original_correlation_matrix(mode="ED") differs from fa's site-basis ED matrix by 0.158 and equals fb's to 7e-16. Its <n_imp,up> reads 0.6848232072 (the U=6 value) against fa's own 0.5931161310. fa's natural_basis is identical to fb's (max |dV| = 0). The energy of fa, its rotated Hamiltonian and get_kondo_screening are not affected, since they go through the chain itself and basis.rotate only. A natural-basis step on fa built this way uses the natural orbitals of fb's state: the rotation stays exact, so the energies stay right, and only the entanglement, and so the bond dimension needed, is worse.

I reproduced it on d22 against the frozen 6541732e tree with ED. ED is exact here, so there is no sweep schedule or random start to question. The anchor is independent: a plain site-basis chain with no Gaussian code gives <Nup0> = 0.5931161310 at U=0.5 and 0.6848232072 at U=6.0. Before fb takes the basis, fa's basis reproduces its own anchor to 2e-16. After fb takes it, fa's basis matrix is 0.158 from fa's anchor and 7e-16 from fb's. It is not intended or documented: the docstrings say "a state of the chain written in this basis", and the comment on line 71 says "its natural_basis measures this chain". It is not in the known issues, ROADMAP, the Left-open lists or the rule files. The existing test test_a_copy_keeps_its_own_basis covers clone and deepcopy only, and anderson_chain builds a new basis for each chain. I narrowed the consequence. In the same run, fa's energy (-4.6408694756) is untouched, and get_kondo_screening on the shared-basis fa gives M_imp 0.5381232861, identical to a fresh chain. The wrong number is the measurement through the basis object. A natural_basis built from it is the wrong basis, not a wrong energy, because any unitary V gives an exact rotation. The shallow-copy fix, simulated with copy.copy before the call, gives both chains their own anchors to 1e-15.

Struck by the reviewer:

- Implied downstream wrong results: a set_gaussian_basis(fa.gaussian_basis.natural_basis()) step on fa does not give a wrong energy. The rotation is exact for any V, so only the quality of the basis (the entanglement, the maxm it needs) suffers. Energies and get_kondo_screening of the shared-basis chain are unaffected (measured equal to a fresh chain to 1e-10).

**Suggested fix** (hunter): In Fermionic_Chain.set_gaussian_basis, bind a shallow copy instead of mutating the caller's object: basis = copy.copy(basis); basis.chain = self; self.gaussian_basis = basis. V and the reference are never mutated, so they can stay shared. Equivalently, GaussianBasis could take the chain as an argument of natural_basis and original_correlation_matrix and not store it. A test should set one basis on two chains with different U and check each chain's original_correlation_matrix against its own site-basis ED value. This changes numbers only in the shared-basis case, which is wrong today.

**Reviewer on the fix**: I agree with the shallow copy in set_gaussian_basis (`basis = copy.copy(basis); basis.chain = self`), and I measured it to close the defect: each chain reproduces its own anchor to 1e-15. V and the reference are never mutated, so sharing them is safe. Chain.__deepcopy__ still maps the copy's chain through memo. One residual remains. After the copy, the caller's own `basis` object stays bound to whichever chain built it. So `b.original_correlation_matrix()` or `b.natural_basis()` called on the caller's variable after `fb.set_gaussian_basis(b)` measures fa, which is the same class of silent error. The guide uses the caller's `basis` only for `rotate`, which does not read the chain, so the copy fix is enough for the documented routes. The cleaner fix is the hunter's alternative: GaussianBasis stores no chain for measurement. original_correlation_matrix and natural_basis then take the chain as an argument, or move to chain methods (for example `fc.get_natural_basis()`), and mixes_spins reads the spinful flag from V's shape or a stored flag. The regression test the hunter proposes is right: set one basis on two chains with different U and check each chain's original_correlation_matrix against its own site-basis ED matrix.

### 15. submode="CVM_explicit" runs two solves per frequency for every pair that is not an adjoint pair, and for a real H with real operators the second one returns the conjugate of the first to 1.9e-11, so it is 50% of the call for S^zz_ij(w) with i != j

`performance` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `resolvent` &middot; cluster `resolvent-3`

**Status**: FIXED in `ae9f3076`. `CVM_explicit` takes one solve per frequency when conjugation maps the problem onto itself (`canonical.conjugation_sign`, a state real up to a phase), with the stop kept on the complex G: the numbers move by at most 1.1e-10 and the time halves. Pinned by `tests/test_audit_2026_12_06_resolvent.py`.

**Where**: src/dmrgpy/cvmexplicit.py:72-82 (one = hermitian and adjoint; the z - i delta list is appended whenever one is False)

Expected: one solve per frequency whenever G^A follows from G^R. What happens: the single solve is taken only for a Hermitian H with a proven adjoint pair. For a Hermitian H that is real in the site basis, with a ground state that is real up to a phase and operators with real matrices, complex conjugation K gives G(z*) = conj(G(z)) for any pair, so C_AB = -Im G^R/pi from one solve. This is the case of every off-diagonal element S^zz_ij(w) or G_ij(w) of a real model, which is what a momentum-resolved spectrum is built from. Measured on a 12-site Heisenberg chain at cvm_maxm=32, 5 frequencies, median of 3 calls: (Sz5,Sz5) takes 5.01 s on "python" and 6.37 s on v3, (Sz3,Sz7) takes 10.15 s and 12.96 s, with twice the products with H_eff. Read from the session one by one, the z - i delta solves are 50% of the sweep time, and G(z-) differs from conj(G(z+)) by 1.9e-11 on "python" and by 0 on v3; the correlator from one solve differs from the one from two by 3.0e-12. Tests compare numbers only, so the cost is not seen.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/resolvent/repro_two_solves.py
```

```python
"""CVM_explicit takes two solves per frequency for every pair that is not
an adjoint pair. For a real H and real operators G^A = conj(G^R), so the
second solve repeats the first: measured on S^zz_ij(omega), i != j."""
import warnings, time, io, contextlib
import numpy as np
from dmrgpy import spinchain

def heis(v, n=12):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.2*sc.Sz[0])
    sc.maxm, sc.nsweeps, sc.cutoff = 32, 16, 1e-10
    return sc

es = np.linspace(0.3, 2.7, 5); delta = 0.1
for v in ("python", 3):
    sc = heis(v)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        e0 = sc.gs_energy(); wf = sc.get_gs()
    sc.cvm_maxm = 32
    out = {}
    for tag, (A, B) in (("(Sz5,Sz5)", (sc.Sz[5], sc.Sz[5])), ("(Sz3,Sz7)", (sc.Sz[3], sc.Sz[7]))):
        ts = []
        for rep_ in range(3):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                t0 = time.time()
                _, y, rep = sc.get_dynamical_correlator(submode="CVM_explicit", name=(A, B), es=es, delta=delta, info=True)
                ts.append(time.time()-t0)
        out[tag] = (np.median(ts), rep["solves_per_frequency"], sum(rep["matvecs"]), y)
        print("v=%s %s: solves per frequency=%d  median time of 3 = %.2f s  products with H_eff=%d" % (v, tag, rep["solves_per_frequency"], np.median(ts), sum(rep["matvecs"])))
    # the two resolvent elements of the general pair, one by one
    A, B = sc.Sz[3], sc.Sz[7]
    zs = [complex(e0 + e + 1j*delta) for e in es] + [complex(e0 + e - 1j*delta) for e in es]
    t0 = time.time()
    recs = [dict(r) for r in sc._session.resolvent_correlator(sc.hamiltonian.to_terms(), B.to_terms(), A.get_dagger().to_terms(), wf.cpp_handle, zs, 32, 10, 1e-2, True, "complex")]
    gp = np.array([r["G"] for r in recs[:len(es)]]); gm = np.array([r["G"] for r in recs[len(es):]])
    tp = sum(sum(r["seconds"]) for r in recs[:len(es)]); tm = sum(sum(r["seconds"]) for r in recs[len(es):])
    one = -np.imag(gp)/np.pi
    two = 0.5j*(gp-gm)/np.pi
    print("v=%s (Sz3,Sz7): max|G(z-) - conj(G(z+))| = %.1e of max|G| = %.3f;  max|C from one solve - C from two| = %.1e;  seconds in the z+ solves %.2f, in the z- solves %.2f (%.0f%% of the sweeps)" % (
        v, np.max(np.abs(gm-np.conj(gp))), np.max(np.abs(gp)), np.max(np.abs(one-two)), tp, tm, 100*tm/(tp+tm)))
```

Observed:

```
v=python (Sz5,Sz5): solves per frequency=1  median time of 3 = 5.01 s  products with H_eff=22208
v=python (Sz3,Sz7): solves per frequency=2  median time of 3 = 10.15 s  products with H_eff=43836
v=python (Sz3,Sz7): max|G(z-) - conj(G(z+))| = 1.9e-11 of max|G| = 0.460;  max|C from one solve - C from two| = 3.0e-12;  seconds in the z+ solves 5.08, in the z- solves 5.14 (50% of the sweeps)
v=3 (Sz5,Sz5): solves per frequency=1  median time of 3 = 6.37 s  products with H_eff=22788
v=3 (Sz3,Sz7): solves per frequency=2  median time of 3 = 12.96 s  products with H_eff=45176
v=3 (Sz3,Sz7): max|G(z-) - conj(G(z+))| = 0.0e+00 of max|G| = 0.460;  max|C from one solve - C from two| = 0.0e+00;  seconds in the z+ solves 6.45, in the z- solves 6.46 (50% of the sweeps)
```

**Reviewer (CONFIRMED, NARROWED)**: Performance, no wrong number. On v3 and "python", submode="CVM_explicit" (src/dmrgpy/cvmexplicit.py:72-82) takes two solves per frequency for every pair that canonical.is_dagger_pair does not prove adjoint. When H is real in the site basis, the chain's state is real up to a phase, and A and B are each real or imaginary under complex conjugation K (K A K = sA A, K B K = sB B), the z - i delta solve returns sA sB conj(G(z + i delta)) to rounding, so it is redundant and it is 50% of the call. Measured by me on the 12-site Heisenberg chain with 0.2 Sz_0, maxm=32, nsweeps=16, cvm_maxm=32, 5 frequencies, delta=0.1: (Sz5,Sz5) takes 5.05 s on "python" and 6.37 s on v3 with one solve, (Sz3,Sz7) takes 10.23 s and 13.06 s with two; the sweeps are 99 to 100% of the call, and the z - i delta sweeps are 50% of them; max|G(z-) - conj(G(z+))| is 1.7e-12 on "python" and 0 on v3 for max|G| = 0.460; the one-solve and the two-solve correlators differ by 2.7e-13 and 3.5e-18, and both are 1.2e-6 away from an independent sparse ED solve (max|ED| = 0.144). The relation also holds for (Sx3,Sy7) with sign -1 (1.2e-12 and 9.1e-13), for a fermion pair (C2,Cdag6) on 10 interacting sites (1.8e-13 and 0), and where the correction vector is heavily truncated (cvm_maxm=8, 100*discarded = 6.7, 5.8e-12 and 0). Narrowed in two places. (1) "Real H with real operators" is not enough: the state must be real up to a phase. A "python" ground state that is not converged (maxm=6, nsweeps=1) has 1-|&lt;K gs|gs&gt;| = 6.1e-3 and 4.5e-4 on two starts, and there one solve would be 1.7e-2 and 1.0e-2 of max|C| away from the two solves; v3 keeps an exactly real state on the same settings. With no antiunitary symmetry (fields along x, y and z on three sites) the relation fails by 1.8e-2 of max|G| = 0.21 and one solve would be 9.1e-2 off, on both backends. So the saving needs a measured guard, and it applies to converged states of real models, not to "every" off-diagonal pair. (2) "Returned numbers do not change" holds only if the single solve keeps the stop on the complex G; see the struck sub-claim.

Reproduction (probe1, d22, frozen tree <d22-tree>, threads pinned, sweep schedule pinned): solves_per_frequency is 1 for (Sz5,Sz5) and 2 for (Sz3,Sz7); time and products with H_eff double (22128 to 43756 on "python", 22768 to 45376 on v3); the z- solves are 50% of the sweep time; G(z-) = conj(G(z+)) to 1.7e-12 ("python") and exactly (v3). The hunter's sizes survive within 2%.

Attacks that failed. (a) Documented or intended: the module docstring of cvmexplicit.py, docs/development.md 4.14, ROADMAP.md and .claude/rules/dynamics.md all state "one solve for a Hermitian H and an adjoint pair, any other case two solves", and tests/test_direct_correction_vector.py::test_heisenberg_adjoint_and_general_pair_match_ed asserts solves_per_frequency == 2 for (Sx0,Sy1) on a real Heisenberg chain. This describes the mechanism; no rule says "do NOT" use the conjugation symmetry, no record lists it as rejected or left open, and the package already takes the same shortcut elsewhere (2026-11 finding 8, the leading-log flow in real arithmetic; taskdmrg.real_gauge_state). So it is a missed saving, not a decision. (b) Probe wrong: sweeps pinned, both backends, and the ED anchor is my own sparse solve of (z - H) y = b on the ED matrices, not the package's correlator code; both DMRG numbers sit 8.5e-6 of max|ED| from it, far below cvm_weight_tol = 1e-2. (c) Tautology: the measure is not trivially zero. It is 1.8e-2 of 0.21 on the control with fields along x, y, z (no antiunitary symmetry, 1-|&lt;K gs|gs&gt;| = 0.14), and 1.5e-3 and 1.1e-3 on an unconverged "python" state. (d) Truncation: at cvm_maxm=8, where the sweeps hit the cap and the certificate is 6.7, the z+ and z- solves take the same sweeps ([3,10] both) and stay conjugate to 5.8e-12, so the symmetry is a property of the algorithm, not of the converged answer.

What narrowed. The state must be real up to a phase (probe2 case B, probe3 control). One side fact for the record: my first control, a DM term 0.3(SxSy - SySx), has a complex H and a state with 1-|&lt;K gs|gs&gt;| = 0.62, and G(z-) = conj(G(z+)) still holds to 2.9e-13 for (Sz3,Sz7), since a site-dependent rotation about z maps it to a real model and leaves Sz alone. A guard on K in the site basis keeps two solves there, which is safe and only loses the saving.

Severity stays MEDIUM as a performance item on the working resolvent route, where one frequency costs seconds to minutes. No in-package caller loops over off-diagonal pairs with this submode, so the "momentum-resolved spectrum" sentence is a statement about what a caller would do, not about a method of the package.

Struck by the reviewer:

- "Returned numbers do not change above the 1e-11 measured here" (numbers_change: false) is struck as stated. It holds only if the single solve keeps monitor="complex". cvmexplicit.py passes "imag" if one else "complex", so making `one` true for these pairs changes the stop to Im G alone. Measured on the z+ solve of (Sz3,Sz7) at cvm_maxm=16, same solve otherwise, both backends identical: at omega=2.15198 (the zero of Im G from ED) 7 sweeps against 6 and Im G -4.8493e-3 against -4.8504e-3 (2.3e-4 relative), 2.30 s against 1.99 s on "python"; at omega=1.7, 5 sweeps against 4 and Im G -1.0401e-2 against -1.0409e-2 (7.7e-4 relative), 1.13 s against 0.90 s. At cvm_maxm=32 both monitors stop at 2 sweeps and the numbers are the same.
- "For a real H with real operators the second one returns the conjugate of the first" is narrowed: it also needs the chain's state real up to a phase. On "python" with maxm=6, nsweeps=1 the state has 1-|<K gs|gs>| = 6.1e-3 and 4.5e-4 and one solve would be 1.7e-2 and 1.0e-2 of max|C| off.
- The suggested acceptance "modulus equal to <b|b> to 1e-12" does not bound the change at 1e-11: the defect 1-|<K b|b>|/<b|b> is second order in the imaginary part eps of the state (about 2 eps^2) and the error of C is first order, so 1e-12 admits eps of about 7e-7 and a change of C of about 1e-6 relative. Measured scaling: defect 4.5e-4 gives 1.0e-2, defect 6.1e-3 gives 1.7e-2.

**Suggested fix** (hunter): Add a second condition for the single solve in cvmexplicit.dynamical_correlator. With K the complex conjugation in the site basis, if K H K = H, K b = e^{i beta} b and K a = e^{i alpha} a, then G(z*) = e^{i(alpha-beta)} conj(G(z)), so the z - i delta list is not needed. The three facts can be measured once per call and cheaply: H real by task.real_mpo's test (or symbolically, real coefficients and an even number of Sy per term), and the two phases from the overlaps <conj(b)|b> and <conj(a)|a> through the session's conjugate, accepted when their modulus is <b|b> and <a|a> to 1e-12. A pair with Sy on one side then comes out with its sign from the phases, and a complex mixture of a degenerate level or a complex H keeps the two solves. Returned numbers do not change above the 1e-11 measured here; the call is 2 times faster for every such pair.

**Reviewer on the fix**: I agree with the direction (a second condition for the single solve, from K H K = H and the phases of the two states), and the identity G(z*) = e^{i(alpha-beta)} conj(G(z)) is right. Four corrections, the first two change what the fix returns.

1. Keep the stop on the complex G. cvmexplicit.py ties the monitor to `one` ("imag" if one else "complex"). For these pairs Im G has zeros (ED puts one at omega=2.15198 for (Sz3,Sz7)), and the stop on Im G alone took one sweep more at cvm_maxm=16 and moved Im G by 2.3e-4 and 7.7e-4 relative. Introduce a separate flag for "one solve by conjugation" and pass monitor="complex" for it, then form C = 0.5j (G - s conj(G))/pi. Only then is the result the z+ half of today's result to rounding, with the same sweeps and the same certificate.

2. Tie the guard to cvm_weight_tol, not to 1e-12 on the modulus. The defect 1 - |&lt;K b|b&gt;|/&lt;b|b&gt; is about 2 eps^2 for an imaginary part eps, and C moves by about eps (measured: defect 4.5e-4 gives 1.0e-2, defect 6.1e-3 gives 1.7e-2 on an unconverged "python" state). A threshold of 1e-12 admits a change of about 1e-6, which is above the cvm_weight_tol=1e-7 the tests of this route use. Accept when sqrt(2*defect) is below a small fraction of cvm_weight_tol, and note that the overlap resolves eps only down to about 1e-8 (the same floor taskdmrg.real_gauge_state documents), so below that tolerance the route keeps two solves.

3. The phases of b and a cannot be read from Python today: B|GS&gt; and A^dagger|GS&gt; are applied exactly inside resolvent_correlator on both backends and are not returned. Two ways without that. Either measure inside the session and return the two overlaps in the record, which needs the v3 extension rebuilt, or use what is already bound on both backends (session.conjugate and overlap, mps.get_conjugate): test the ground state once, |&lt;K gs|gs&gt;| = &lt;gs|gs&gt;, and take K H K = H, K A K = sA A, K B K = sB B from the canonical form (real coefficients, parity of the number of Sy factors per term, the same on every term; a name with no known real matrix, parafermions for example, keeps two solves). The second is a Python-only change. It is a little more conservative, and conservative is what the control asks for: the relation fails by 9.1e-2 of max|C| with fields along x, y and z.

4. tests/test_direct_correction_vector.py::test_heisenberg_adjoint_and_general_pair_match_ed asserts solves_per_frequency == 2 for (Sx0,Sy1) on a real Heisenberg chain, so it will fail and must become 1 with sign -1. The fix needs three new pins: a control with no antiunitary symmetry that keeps 2 and matches ED, a "python" state that is not real (maxm=6, nsweeps=1) that keeps 2, and the docstring of cvmexplicit.py, docs/development.md 4.14, ROADMAP.md and .claude/rules/dynamics.md updated, since all four state "any other case takes the two solves". info["solves_per_frequency"] changes from 2 to 1 for these pairs, which is a visible change even when the weights are not.

Nothing can be saved for a Hermitian H with a general pair and no conjugation symmetry: G^A = conj(&lt;b|(z-H)^-1|a&gt;) needs the solve with the other right-hand side, so two solves stay there.

### 16. submode="EX" on ED rebuilds the sparse matrix of A, B and H for each of its 3*nex^2 matrix elements: 1200 builds are 89 to 100% of a call (5.3 s at 9 sites with nex=20 and the basis cached), and with each matrix built once the identical spectrum takes 0.013 s for a Hermitian H and 0.33 s for a non-Hermitian one.

`performance` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nh-eigensolver` &middot; cluster `nh-4`

**Status**: FIXED in `26593d4c`; no number moves. `submode="EX"` on ED builds each operator matrix once per call and caches the left states with the basis: 5.87 s to 0.026 s at 9 sites, 1202 builds to 3. Pinned by `tests/test_audit_2026_12_06_nh.py::test_ex_on_ed_builds_each_operator_once`.

**Where**: src/dmrgpy/dcex.py:91-93 (Aop, Bop, Hop by wsex[a].aMb(Op, wsex[b])), src/dmrgpy/edtk/edchain.py:461 and 399-405 (State.aMb -> State.__rmul__ -> MBO.MO2matrix(a) on every call), src/dmrgpy/dcex.py:251-252 (_true_left_states diagonalizes H^dagger again on every call)

What the code does: dcex.dynamical_correlator fills the nex x nex matrices of A, B and H in the basis of excited states with wsex[a].aMb(Op, wsex[b]). On MPS this is a sandwich. On ED vectors State.aMb multiplies the MultiOperator into the vector, and that product converts the MultiOperator to a sparse matrix from its terms each time. So one call builds the three matrices 400 times each. Measured with threads pinned, median of 3 calls after a first call that fills the basis cache: 9 sites, 5.52 s (non-Hermitian) and 5.25 s (Hermitian); 10 sites, 8.14 s and 6.32 s. The profile gives 1200 aMb calls, 1201 or 1202 MO2matrix builds, and 97%, 100%, 89% and 100% of the call inside them. With a memo on EDchain.MO2matrix, so that each operator is built once, the same calls take 0.327 s, 0.013 s, 1.83 s and 0.016 s, and the spectra are identical (maximum difference 0.0). This is a factor 410 and 406 for the Hermitian H, and 17 and 4 for the non-Hermitian one. What is left on the non-Hermitian route is the second hot spot: _true_left_states calls lowest_states(dagger(h)) at every call, a dense diagonalization that the basis cache does not cover (0.33 s at dimension 512, 1.7 to 1.8 s at 1024, measured in a separate probe as 5 to 19% of the uncached call). A loop over operator pairs or sites, which is what the cache of the basis was written for, pays both for every pair. Why it survived: the result is exact, the tests use 4 sites where a build takes a millisecond, and on MPS the same line is the right thing to do. It is shared by the Hermitian and the non-Hermitian EX route; I report it here because dcex.py is in this lens and the left-state part is new in 5b27e597.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/nh-eigensolver/repro_ex_cost.py
```

```python
# submode="EX" on ED: where the time of a call goes once the basis of nex states is cached,
# and the same call with the matrix of each operator built once (a memo on EDchain.MO2matrix).
import time, cProfile, pstats, io
import numpy as np
from dmrgpy import fermionchain
from dmrgpy.edtk import edchain

def chain(n, tl):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + 1.0 * fc.Cdag[i] * fc.C[i + 1] + tl * fc.Cdag[i + 1] * fc.C[i]
    for i in range(n - 1):
        h = h + 0.5 * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    fc.mode = "ED"; fc.set_hamiltonian(h)
    return fc

es = np.linspace(-1., 6., 200)
def call(ch, j): return ch.get_dynamical_correlator(submode="EX", name=(ch.C[0], ch.Cdag[j]), es=es, delta=0.2, nex=20)[1]

orig = edchain.EDchain.MO2matrix
def memo(self, m):
    cache = self.__dict__.setdefault("_probe_memo", {})
    if id(m) not in cache: cache[id(m)] = (m, orig(self, m))
    return cache[id(m)][1]

for n in (9, 10):
    for label, tl in (("non-Hermitian, t_l=0.6", 0.6), ("Hermitian, t_l=1", 1.0)):
        ch = chain(n, tl)
        t0 = time.perf_counter(); call(ch, 0); first = time.perf_counter() - t0
        ts, ys = [], []
        for rep in range(3):
            t0 = time.perf_counter(); ys.append(call(ch, 1)); ts.append(time.perf_counter() - t0)
        pr = cProfile.Profile(); pr.enable(); call(ch, 1); pr.disable()
        st = pstats.Stats(pr)
        tot = max(v[3] for v in st.stats.values())
        amb = [v for k, v in st.stats.items() if k[2] == "aMb"][0]
        mo = [v for k, v in st.stats.items() if k[2] == "MO2matrix" and "edchain" in k[0]][0]
        edchain.EDchain.MO2matrix = memo
        tm = []
        for rep in range(3):
            t0 = time.perf_counter(); ym = call(ch, 1); tm.append(time.perf_counter() - t0)
        edchain.EDchain.MO2matrix = orig
        print("%2d sites (dim %4d), %-22s first call %.2f s; cached basis: median %.2f s; profile: %d aMb calls, %d MO2matrix builds, %.0f%% of the call"
              % (n, 2**n, label + ":", first, np.median(ts), amb[0], mo[0], 100 * mo[3] / tot))
        print("      with each operator matrix built once: median %.3f s (%.0f times faster), max |difference of the spectra| %.1e"
              % (np.median(tm), np.median(ts) / np.median(tm), np.abs(ym - ys[0]).max()))
```

Observed:

```
 9 sites (dim  512), non-Hermitian, t_l=0.6: first call 6.15 s; cached basis: median 5.52 s; profile: 1200 aMb calls, 1202 MO2matrix builds, 97% of the call
      with each operator matrix built once: median 0.327 s (17 times faster), max |difference of the spectra| 0.0e+00
 9 sites (dim  512), Hermitian, t_l=1:      first call 5.53 s; cached basis: median 5.25 s; profile: 1200 aMb calls, 1201 MO2matrix builds, 100% of the call
      with each operator matrix built once: median 0.013 s (410 times faster), max |difference of the spectra| 0.0e+00
10 sites (dim 1024), non-Hermitian, t_l=0.6: first call 11.58 s; cached basis: median 8.14 s; profile: 1200 aMb calls, 1202 MO2matrix builds, 89% of the call
      with each operator matrix built once: median 1.831 s (4 times faster), max |difference of the spectra| 0.0e+00
10 sites (dim 1024), Hermitian, t_l=1:      first call 7.89 s; cached basis: median 6.32 s; profile: 1200 aMb calls, 1201 MO2matrix builds, 100% of the call
      with each operator matrix built once: median 0.016 s (406 times faster), max |difference of the spectra| 0.0e+00
```

**Reviewer (CONFIRMED, NARROWED)**: submode="EX" on mode="ED" (src/dmrgpy/dcex.py:91-93) fills its three nex x nex matrices with State.aMb, and on ED vectors each aMb converts the MultiOperator to a sparse matrix again (src/dmrgpy/edtk/edchain.py:461 and 399-405). With nex=20 one call makes 401 builds of H and 800 or 801 builds of A and B. The cost is the 400 builds of H, a matrix the EDchain already holds in EDHamiltonian: 13 to 16 ms each on the t-V fermion chain, 91 to 96% of a call with the basis cached (5.5 s at 9 sites, 6.6 s at 10 sites, Hermitian). The builds of A and B are 0.2 s, 3 to 7% of the call. On a Heisenberg chain of 10 sites the call is 2.86 s with 91% in the builds of H, and at 12 sites of the fermion chain the first call is 13.2 s with 85% in the builds. With one build of each operator per call the same call takes 0.027 s (9 sites) and 0.032 s (10 sites), about 200 times faster, and the spectrum is identical to the bit. The factor 400 of the candidate holds only when H is not built at all, which is reachable by reading self.get_hamiltonian(). For a non-Hermitian H there is a second hot spot: _true_left_states (dcex.py:249-252) diagonalizes H^dagger densely at every call, 0.32 s at dimension 512 and 2.1 s at 1024, which is 5% and 24% of the cached call and 91% and 98% of what is left once the builds are gone. No returned number changes. This is a performance finding only.

I ran the hunter's script unchanged on d22 against the frozen 6541732e tree, and it reproduces: 5.76 s and 5.48 s at 9 sites, 8.43 s and 6.88 s at 10 sites, 1200 aMb calls, 1201 or 1202 builds, spectra identical with the memo.

Then I tried to break it with my own probe (wall-clock timers around EDchain.MO2matrix and dcex._true_left_states, no cProfile).

Is it documented or intended? No. The comment at dcex.py:80-89 explains aMb as the right choice on MPS (no intermediate compressed MPS). Nothing says the ED cost is accepted. grep of docs/audit_*.md, docs/known_issue_*.md, docs/nh_eigensolver_plan.md and ROADMAP.md finds no entry on it. The same module already avoids this elsewhere: blockdavidson.py:958-962 keeps one ED operator per MultiOperator in a dict, so the pattern of the fix is the author's own.

Is the probe wrong? The profile fraction could be inflated by cProfile, so I timed the builds directly. For the Hermitian H the builds are 96%+4% (9 sites) and 96%+3% (10 sites) of the call, so the claim stands. For the non-Hermitian H at 10 sites the builds are 75% and the left states 24%, so the hunter's 88 to 89% is too high there. The three repeats are tight (5.78, 5.82, 5.88 s), one outlier of 11.83 s at 10 sites under load, which the median removes.

Does the size survive? Partly. The hunter's memo is not emptied between calls and self.hamiltonian is the same object, so the median call of 0.013 s built nothing. With a memo emptied at every call (one build of H, A and B) I get 0.027 s and 0.032 s, a factor 206 and 204, not 410 and 406. The larger factor is reachable only if the fix reads the chain's cached matrix of H.

Is it specific to this model or size? No. Heisenberg, 10 sites: 2.86 s against 0.023 s. Fermions, 12 sites (basis from ARPACK): one build of H is 25.7 ms, the call is 13.22 s with 11.19 s in the builds, against 0.060 s. Note that my line of 12 sites prints "with the basis cached", which is wrong: that call was the first one through EX, so its 13.22 s include the 1.8 s of the basis.

Does the suggested fix give the same numbers? I formed Aop and Hop as V^dag (M V) on the cached basis: 0.6 ms against 5.4 to 5.5 s, with differences of 1.7e-16 and 2.7e-15 (max |Hop| 4.6 to 5.8). So that form is equal at roundoff, not to the bit; the memo form is equal to the bit.

Anchor of the numbers: an independently written Lehmann sum over the 20 lowest levels from a numpy diagonalization agrees with EX to 1.6e-13 (Hermitian) and 6.2e-14 (non-Hermitian) at 10 sites. This anchor is weak at one point: the cut at nex=20 falls inside a degenerate level (gap 9e-16 and 2e-14), and my reference uses the same LAPACK on the same matrix, so it takes the same vector of the level. It is enough for a cost finding, since the claim that no number changes rests on the bitwise identity.

Why the tests pass through it: tests/test_dcex_non_hermitian.py uses 4 sites with nex up to 16, and the other EX tests are mode="DMRG", where aMb is a sandwich.

I lowered the severity to LOW: the result is exact, the route is mode="ED" only, and the cost is seconds per call up to 12 sites. It is still worth the fix, since it is a few lines and a loop over pairs pays it for each pair.

Struck by the reviewer:

- The size 'with each matrix built once the identical spectrum takes 0.013 s (410 and 406 times faster)': the memo of the repro lives across calls, so that median call builds no matrix at all. With one build of H, A and B per call the call takes 0.027 s and 0.032 s, a factor 206 and 204. The factor 400 needs H read from the chain's cache.
- '1200 builds are 89 to 100% of a call': for the non-Hermitian H at 10 sites the wall-clock share of the builds is 75%, with 24% in the left states; the 88 to 89% came from cProfile. The range is 75 to 100%.
- The framing that A, B and H cost alike: 91 to 96% of the call is the 400 builds of H, and the 800 builds of A and B are 3 to 7% (0.24 ms each against 13 to 16 ms).
- Severity MEDIUM: lowered to LOW, since no number changes, the route is mode='ED' only and the cost is seconds per call.
- 'the spectra are identical to the bit, so no returned number changes' as a statement about the suggested fix: it holds for the memo, and the V^dag (M V) form the fix proposes differs at 1.7e-16 (Aop) and 2.7e-15 (Hop). No number changes above roundoff.

**Suggested fix** (hunter): In dcex.dynamical_correlator, when the basis states are ED vectors (isinstance(wsex[0], State), the test _non_hermitian already makes), build the matrix of A, B and H once with self.MO2matrix and form the three nex x nex matrices as V^dagger (M V), with V the basis as columns. The MPS branch keeps aMb. For the non-Hermitian route, store the left states with the cached basis (the key of _dcex_excited_cache already identifies them), or take them from one scipy.linalg.eig(h, left=True, right=True) below maxsize, so that a second pair costs no diagonalization. The memo of the repro is the measurement of the first part: the spectra are identical to the bit, so no returned number changes.

**Reviewer on the fix**: I agree with the direction, and I would change three details.

First, H needs no build at all on ED. The EDchain already holds its matrix (get_hamiltonian(), cached in EDHamiltonian), and 91 to 96% of the cost is rebuilding exactly that matrix. So Hop is V^dag (self.get_hamiltonian() V), and the Hermiticity test at dcex.py:119 can read the same matrix (algebra.is_hermitian) instead of building H a 401st time.

Second, there are two ways to form the matrices, and they differ in what they promise. V^dag (M V), as suggested, costs 0.6 ms and agrees with the present matrices at 1.7e-16 and 2.7e-15, so the spectrum moves at roundoff. Wrapping A, B and h once in an EDOperator and keeping the three aMb lines does the same arithmetic as today, so the spectrum stays identical to the bit (this is what my per-call memo measures: 0.027 s, difference 0.0). blockdavidson.py:958-962 already uses this pattern. Both are fine; the second is the smaller change and needs no entry in docs/numerical_changes.md. Do not put a memo keyed by id() on EDchain.MO2matrix itself, as the repro does for its measurement: a MultiOperator is mutable and an id is reused after the object dies.

Third, for the left states I agree with storing them with the cached basis and I disagree with the alternative. esex and YR come from Hred, which depends on the basis and H only, so L does not depend on A, B or the reference state, and keeping it in the same tuple as _dcex_excited_cache gives the right invalidation for free. Replacing _true_left_states by one scipy.linalg.eig(h, left=True, right=True) is a different thing: LAPACK's left vectors are not biorthonormal inside a degenerate level, which pair_left_right repairs today, so that change can move numbers and would need its own check against tests/test_dcex_non_hermitian.py.

A regression for this is a count, not a timing: one call of EX on ED with nex=8 should make at most a few MO2matrix builds.

Other defects the reviewer met:

- Lead, not measured: the same pattern is in src/dmrgpy/algebra/arpacktk.py:183-194 (rayleigh_ritz fills S, A and the constraint matrix with wfs[i].aMb(Op, wfs[j]), nb^2 calls per operator), in src/dmrgpy/algebra/krylov.py:13-20 and 117, and in src/dmrgpy/vevtk/thermalvev.py:44 (one aMb(Op) per excited state). When these run on ED State vectors each aMb builds the sparse matrix of the operator again, at 13 to 26 ms per build of H at 9 to 12 sites by my measurement of the builds above. I did not run these routes, so I do not know which of them reach ED vectors in a public call, nor their share of a call.
- Lead from my anchor: in the hunter's repro systems the default nex=20 cuts inside a degenerate level (gap between level 20 and 21 of 8.9e-16 for the Hermitian t-V chain of 10 sites and 2.1e-14 for the non-Hermitian one, the N and 10-N sectors being degenerate). EX then keeps one vector of the level, the one LAPACK returns, and nothing warns. My reference used the same LAPACK on the same matrix, so its agreement at 1e-13 does not test this. The hunter's folder has repro_ex_cut.py and repro_degeneracy.py, so this may already be a candidate of the same lens; I did not measure the size of the effect.

### 17. get_gaussian_state drops the circuit's own error: with maxblocksize=2 the 12-site half-filled Fermi sea comes back 8.0% above the exact energy (-6.7094 against -7.2962) on python and v3 with no warning, while mode="ED" ignores maxblocksize and eigval_cutoff and returns the exact state for the same call

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `gaussian` &middot; cluster `gaussian-2`

**Status**: FIXED in `37d3befe` and `cc845e5a`, as a warning; no number moves. `_gaussian_state_dmrg` warns when `maxblocksize` binds and the circuit error exceeds `eigval_cutoff` (maxblocksize=2 on the 12-site sea: error 0.106, energy 8% high). On ED the two keywords do not apply, which the docstring and the guide now say. Pinned by `tests/test_audit_2026_12_06_gaussian.py`.

**Where**: src/dmrgpy/gaussianmps.py:276-287 (_gaussian_state_dmrg: ns, rotations, err = ...; err unused), src/dmrgpy/gaussianmps.py:394-404 (gaussian_state: ED branch never receives eigval_cutoff/maxblocksize), src/dmrgpy/gaussianmps.py:336-359 (_gaussian_state_ed)

Expected: under the package rule that an uncertified result is returned and warned, a state built by a circuit that did not decouple its modes should come with a warning naming the keyword. That is what DISCARDED_WARNING already does for maxm truncation. The ED route should also be the same state as the DMRG route, since the guide says mode="ED" is "the same state as an exact vector". What happens: circuit.correlation_matrix_to_circuit returns err, the largest distance to 0 or 1 of a decoupled occupation. _gaussian_state_dmrg discards it, rounds the occupations with np.rint and returns the state silently. On a 12-site uniform chain at nf=6, maxblocksize=2 gives err=0.106 and E=-6.70940645 against the exact -7.29622981, 8.0% off. maxblocksize=3 gives err=8.2e-3 and 0.55% off. eigval_cutoff=1e-2 gives err=7.8e-3 and 1.1% off. The numbers are the same on python and on v3, <N>=6 holds exactly, and nothing warns. The same call with mode="ED" returns the exact -7.29622981, because _gaussian_state_ed builds the determinant directly and never sees either keyword. So one call answers two different states depending on mode, and the ED cross-check that the tests and guide recommend cannot detect the DMRG error. Why it survived: the docstring and guide say a smaller maxblocksize gives a less accurate state, so the inaccuracy is documented, but not its size, and there is no warning. The tests use maxblocksize only on a direct circuit call with eigval_cutoff=1e-12 (test_circuit_is_the_slater_determinant, which checks against 10*err), never through get_gaussian_state, and never compare ED and DMRG with these keywords set.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/gaussian/p2b_ed.py ; same runner with .../hunt/gaussian/p2_block.py
```

```python
# The same get_gaussian_state call with maxblocksize / eigval_cutoff on ED
# and on DMRG ("python"): ED ignores both keywords.
import warnings
import numpy as np
from dmrgpy import fermionchain
n, nf = 12, 6
h = -np.eye(n, k=1)-np.eye(n, k=-1)
e = np.linalg.eigvalsh(h); exact = np.sum(e[:nf])
fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
fc.maxm = 64
H = sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(n) for j in range(n) if h[i, j] != 0)
fc.set_hamiltonian(H)
for kw in [dict(maxblocksize=2), dict(eigval_cutoff=1e-2)]:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        we = fc.get_gaussian_state(h=h, nf=nf, mode="ED", **kw)
        wd = fc.get_gaussian_state(h=h, nf=nf, **kw)
    Ee = fc.vev(H, wf=we, mode="ED").real
    Ed = fc.vev(H, wf=wd).real
    print(kw, "ED: E=%.8f  DMRG(python): E=%.8f  exact=%.8f  warnings=%s"
          % (Ee, Ed, exact, [str(x.message)[:60] for x in w]))

# ---- second script, p2_block.py (python and v3, with the circuit error) ----
import warnings
import numpy as np
from dmrgpy import fermionchain
from dmrgpy.gaussianmpstk import circuit
n, nf = 12, 6
h = -np.eye(n, k=1)-np.eye(n, k=-1)
e, u = np.linalg.eigh(h)
cm = u[:, :nf].conj() @ u[:, :nf].T
exact = np.sum(e[:nf])
for be in ["python", 3]:
    fc = fermionchain.Fermionic_Chain(n, itensor_version=be)
    fc.maxm = 64
    H = sum(h[i, j]*fc.Cdag[i]*fc.C[j] for i in range(n) for j in range(n) if h[i, j] != 0)
    fc.set_hamiltonian(H)
    for kw in [dict(), dict(maxblocksize=2), dict(maxblocksize=3), dict(eigval_cutoff=1e-2)]:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            wf = fc.get_gaussian_state(h=h, nf=nf, **kw)
        E = fc.vev(H, wf=wf).real
        Nt = fc.vev(sum(fc.N), wf=wf).real
        ns, rots, err = circuit.correlation_matrix_to_circuit(cm, **({"eigval_cutoff": 1e-8} | kw))
        print(be, kw, "E=%.8f exact=%.8f rel.err=%.2e  <N>=%.6f circuit err=%.3e warnings=%s"
              % (E, exact, abs(E-exact)/abs(exact), Nt, err, [str(x.message)[:60] for x in w]))
```

Observed:

```
p2b_ed.py:
{'maxblocksize': 2} ED: E=-7.29622981  DMRG(python): E=-6.70940645  exact=-7.29622981  warnings=[]
{'eigval_cutoff': 0.01} ED: E=-7.29622981  DMRG(python): E=-7.21776853  exact=-7.29622981  warnings=[]

p2_block.py:
python {} E=-7.29622981 exact=-7.29622981 rel.err=1.56e-12  <N>=6.000000 circuit err=5.551e-16 warnings=[]
python {'maxblocksize': 2} E=-6.70940645 exact=-7.29622981 rel.err=8.04e-02  <N>=6.000000 circuit err=1.058e-01 warnings=[]
python {'maxblocksize': 3} E=-7.25608236 exact=-7.29622981 rel.err=5.50e-03  <N>=6.000000 circuit err=8.196e-03 warnings=[]
python {'eigval_cutoff': 0.01} E=-7.21776853 exact=-7.29622981 rel.err=1.08e-02  <N>=6.000000 circuit err=7.813e-03 warnings=[]
3 {} E=-7.29622981 exact=-7.29622981 rel.err=1.56e-12  <N>=6.000000 circuit err=5.551e-16 warnings=[]
3 {'maxblocksize': 2} E=-6.70940645 exact=-7.29622981 rel.err=8.04e-02  <N>=6.000000 circuit err=1.058e-01 warnings=[]
3 {'maxblocksize': 3} E=-7.25608236 exact=-7.29622981 rel.err=5.50e-03  <N>=6.000000 circuit err=8.196e-03 warnings=[]
3 {'eigval_cutoff': 0.01} E=-7.21776853 exact=-7.29622981 rel.err=1.08e-02  <N>=6.000000 circuit err=7.813e-03 warnings=[]
```

**Reviewer (CONFIRMED, NARROWED)**: With an explicit maxblocksize that binds, get_gaussian_state on DMRG (itensor_version=3 and "python", same kernel) returns a state that is not the requested Gaussian state, with no warning and no certificate. correlation_matrix_to_circuit then decouples modes whose occupation is further from 0 or 1 than eigval_cutoff. Its own docstring states that contract: the error is "at most eigval_cutoff unless a block reached maxblocksize". It returns that error as err, and _gaussian_state_dmrg (src/dmrgpy/gaussianmps.py:276-287) throws it away and rounds the occupations with np.rint. On a 12-site open uniform chain at nf=6 (maxm=64), maxblocksize=2 gives err=0.106 and E=-6.70940645 against the exact -7.29622981, 8.0% too high. maxblocksize=4 gives err=2.2e-4 and 1.5e-4 relative. Both backends give identical numbers, <N>=6 exactly, and nothing warns. The BdG route behaves the same way: a 10-site Kitaev chain at maxblocksize=2 gives -9.5746 against -9.6910. The default (maxblocksize=None) is never affected. The guide documents maxblocksize only as "a less accurate state", with no size and no check, while eigval_cutoff gets a quantified accuracy statement and maxm gets a warning (DISCARDED_WARNING).

I reproduced it on d22 against the frozen 6541732e tree (<d22-tree>/src/dmrgpy/gaussianmps.py). The probe is <scratch>/review/gaussian-2/probe.py. The 8.04e-2 error at maxblocksize=2 and the 1.08e-2 error at eigval_cutoff=1e-2 come out to the digit on python and v3, so the hunter's numbers hold. The state is built by deterministic gates with no sweep and no random start, so there is no schedule or seed to attack, and the anchor is the exact free-fermion sum of the lowest 6 single-particle levels.

What I struck, and why:
(1) eigval_cutoff=1e-2 is not an uncertified result. The returned err=7.8e-3 lies below the eigval_cutoff the caller asked for, so the circuit kept its contract. The guide (docs/guide/solver.md:206-211) also quantifies this keyword: the error is roughly sqrt(eigval_cutoff). A 1.1% energy error at 1e-2 is consistent with that. At the default cutoffs err stays at or below eigval_cutoff (9.99e-9 at 1e-8 and 9.96e-6 at 1e-5 on 40- and 60-site chains), so err exceeds eigval_cutoff exactly when maxblocksize forced a decoupling. The defect is that case only.
(2) "mode=ED ignores the keywords, so one call answers two different states" is by design. The module docstring says ED "builds the determinant directly ... with no circuit, which makes it an independent reference", and ROADMAP calls it "the reference". The guide line "mode=ED: the same state as an exact vector" means the exact Gaussian state. That ED accepts eigval_cutoff and maxblocksize and does not read them is at most a cosmetic keyword-not-read issue.
(3) "the ED cross-check that the tests and guide recommend cannot detect the DMRG error" is backwards. Because ED stays exact, comparing ED with DMRG shows the whole 0.587 energy difference, as my output shows (E=-6.709 against E_ED=-7.296).

Why the tests pass through it: test_gaussian_mps.py uses maxblocksize only in a direct circuit call with eigval_cutoff=1e-12, checked against 10*err. No test sets maxblocksize through get_gaussian_state.

Severity is LOW rather than MEDIUM. The defect needs an explicit opt-in to an approximation knob that is documented as making the state less accurate. ITensorGaussianMPS, which the code follows, behaves the same way. It is still a breach of the package rule that an uncertified result is returned and warned with its certificate, and the knob's error can be large (8% at maxblocksize=2).

Struck by the reviewer:

- eigval_cutoff=1e-2 giving 1.1% is part of the defect: struck. err=7.8e-3 is within the requested eigval_cutoff, so the circuit met its contract, and the guide quantifies this keyword (roughly sqrt(eigval_cutoff)).
- mode="ED" ignoring maxblocksize/eigval_cutoff means one call answers two different states: struck as a defect. ED is the documented independent reference (gaussianmps.py module docstring, ROADMAP 'as the reference'), and 'the same state as an exact vector' means the exact Gaussian state. What remains is a cosmetic keyword-not-read issue.
- The ED cross-check cannot detect the DMRG error: struck. It is the reverse, because ED stays exact and the ED-against-DMRG comparison shows the full -7.296 against -6.709 difference.

**Suggested fix** (hunter): In _gaussian_state_dmrg, keep err from both circuit builders. When err exceeds a tolerance, warn and name maxblocksize and eigval_cutoff. A natural tolerance is the larger of eigval_cutoff and PURITY_TOLERANCE, or the same 1e-6 scale as DISCARDED_WARNING. Return err, with st.discarded, as the state's certificate, for instance in an info dict under the package's info=True rule. On ED, either build the circuit with the same keywords and apply it to the vector, so that both routes return the same approximate state, or refuse non-default eigval_cutoff/maxblocksize with mode="ED" and say the ED state is exact. The warning moves no number. Making ED follow the keywords changes the ED numbers for calls that pass them, which return the exact state today.

**Reviewer on the fix**: I agree with keeping err and warning. The threshold should be err > eigval_cutoff, the breach of the circuit's own documented contract, and not a fixed 1e-6 or max(eigval_cutoff, PURITY_TOLERANCE) chosen independently. My measurement shows err stays at or below eigval_cutoff whenever maxblocksize does not bind, so this warning fires only when maxblocksize forced a decoupling and never at the defaults. The message should name maxblocksize and give err. Returning err beside st.discarded under info=True fits the package rule. I disagree with the ED half of the fix. Making mode="ED" apply the circuit with the same keywords would destroy the one independent exact reference the module docstring and ROADMAP promise, and it is exactly that exactness that lets an ED-against-DMRG check catch this error. At most, ED should ignore the two keywords with a one-line note in the docstring and guide, or warn when a non-default maxblocksize is passed with mode="ED". The warning moves no number, so no entry in docs/numerical_changes.md is needed.

### 18. On itensor_version=3, the ground-state sweep check warns 'did not converge ... Raise maxm' on every converged solve of a Hamiltonian set as an MPO whose ground energy is about 0. energy_scale() falls back to |e0| (floored at 1e-300), so the tolerance becomes about 1e-24. In 3 of 3 runs, S^2_total as an MPO (ED minimum exactly 0, DMRG E0 at -3e-15) warned with dE from 2e-17 to 4e-16.

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `session-state` &middot; cluster `misc-2`

**Status**: FIXED in `81e0a759`. A `StaticOperator` carries the coefficient scale of its MultiOperators through its algebra, and `groundstate.energy_scale` reads it, |e0| only when the origin is unknown: the MPO-set S^2_total no longer warns (scale 1e-15 to 108). Pinned by `tests/test_audit_2026_12_06_misc.py`.

**Where**: src/dmrgpy/groundstate.py:248-260 (energy_scale: an H with no .op, i.e. a StaticOperator, takes max(|e0|,1e-300) as the scale); src/dmrgpy/groundstate.py:263-291 (sweep_certificate compares dE with GS_SWEEP_TOL*scale); src/dmrgpy/groundstate.py:329-350 (check_gs_convergence warns, and marks the state so that every reuse warns again through warn_unconverged)

Expected: a solve whose sweeps have converged to machine precision is silent. The rule (development.md 'The ground-state solve checks its own sweeps', the Thresholds rule) is that the threshold is relative to a scale of the operator. What happens: for an H set as an already-built MPO (set_hamiltonian(StaticOperator), the route the set_hamiltonian docstring recommends for the S^2_total penalty, and v3 only, since 'python' refuses it with NotImplementedError), the scale is |E0|. For an operator whose minimum is 0 (S^2_total, H - E0, a sum of projectors, a frustration-free model), |E0| is roundoff, 3e-16 to 4e-15. Any dE above zero then fails the test. 3 of 3 v3 runs of S^2_total on 6 spins at maxm=40, nsweeps=20 warned, although E0 matched ED's 0 to 4e-15. The user is told 'Raise maxm: ... the truncation at maxdim=40 moves the energy', which is false for an exact result, and the state is marked unconverged, so get_gs()/gs_energy() reuse warns again. The same H - E0 written as a MultiOperator is silent (scale 15 from its coefficients), so the two routes judge one operator differently. The same root also gives a looser threshold in the other direction: the MPO fallback counts a constant in the scale, while the MO route excludes constants. On toMPO(XX_24 + 1e4) the tolerance was 9.99e-6 against 4.60e-8 for the same H as a MultiOperator, so dE = 1.7e-7 to 2.9e-7 passed silently on the MPO route while the MO route warned at dE = 6e-8 to 3.5e-7. In that test both energies were within 5e-11 of the free-fermion E0, so no wrong number was hidden. I report it only as a 217x inconsistency of the threshold. This is not the 'MPO-set Hamiltonian and small-unit real-time evolution' item of CLAUDE.md's Left open list, which concerns ITensor's absolute thresholds at small units. This is the |e0| fallback the 2026-12-02 sweep check added. Why the tests pass: tests/test_gs_convergence_check.py builds every H as a MultiOperator, and the one MPO-set route in the library (the docstring's toMPO(H) + g*S2 example) has E0 well away from 0.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/session-state/p5_mpo_scale_both.py   (d22, frozen 6541732e, BLAS pinned)
```

```python
# v3, H set as an MPO: the sweep check's scale is |e0|.
# (1) E0 ~ 0: a converged solve warns, three repeats, full message.
# (2) E0 shifted by a constant c: an unconverged solve stays silent, while
#     the same H as a MultiOperator warns. Anchor: XX chain, free fermions.
import warnings, numpy as np
from dmrgpy import spinchain
def solve(sc, H):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        sc.set_hamiltonian(H); e = sc.gs_energy()
    msgs = [str(x.message) for x in w if issubclass(x.category, RuntimeWarning) and "converge" in str(x.message)]
    return e, sc.gs_certificate, msgs
n = 6
for rep in range(3):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=3); sc.maxm, sc.nsweeps = 40, 20
    Sx, Sy, Sz = sum(sc.Sx), sum(sc.Sy), sum(sc.Sz)
    S2 = sc.toMPO(Sx)*sc.toMPO(Sx)+sc.toMPO(Sy)*sc.toMPO(Sy)+sc.toMPO(Sz)*sc.toMPO(Sz)
    e, c, m = solve(sc, S2)
    print("(1) rep %d: S^2 as MPO, E0 = %.2e (exact 0), dE = %.2e, scale = %.2e, warnings = %d" % (rep, e, c["dE"], c["scale"], len(m)))
    if rep == 0 and m: print("    message:", m[0])
L = 24
k = np.pi*np.arange(1, L+1)/(L+1)
eps = np.cos(k)          # XX chain sum Sx Sx + Sy Sy: hopping 1/2, eps_m = cos(k_m)
E_exact = np.sum(eps[eps < 0])
cshift = 1.0e4
print("(2) XX chain L=%d, exact E0 = %.12f, constant c = %g" % (L, E_exact, cshift))
for seed in range(3):
    for route in ["MO", "MPO"]:
        sc = spinchain.Spin_Chain([2]*L, itensor_version=3); sc.maxm, sc.nsweeps = 64, 3
        h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1] for i in range(L-1)) + cshift
        H = h if route == "MO" else sc.toMPO(h)
        e, c, m = solve(sc, H)
        print("    run %d %-3s: E0 - c - exact = %.3e, dE = %.2e, tol*scale = %.2e, warnings = %d"
              % (seed, route, e - cshift - E_exact, c["dE"], c["tol"]*c["scale"], len(m)))
```

Observed:

```
(1) rep 0: S^2 as MPO, E0 = -2.77e-15 (exact 0), dE = 1.92e-17, scale = 2.77e-15, warnings = 1
    message: the DMRG ground state did not converge: the energy changed by 1.92e-17 over the last of 20 sweeps, above 1e-09 of the energy scale of H (2.77e-15); the energy and state are returned as they are. Raise maxm: the local energies of the last sweep spread over 8.46e-16, more than ten times that change, so the truncation at maxdim=40 moves the energy, and more sweeps will not.
(1) rep 1: S^2 as MPO, E0 = -4.41e-15 (exact 0), dE = 3.67e-16, scale = 4.41e-15, warnings = 1
(1) rep 2: S^2 as MPO, E0 = -3.08e-16 (exact 0), dE = 1.34e-16, scale = 3.08e-16, warnings = 1
(2) XX chain L=24, exact E0 = -7.462985554954, constant c = 10000
    run 0 MO : E0 - c - exact = 5.512e-11, dE = 9.00e-08, tol*scale = 4.60e-08, warnings = 1
    run 0 MPO: E0 - c - exact = 2.602e-11, dE = 2.90e-07, tol*scale = 9.99e-06, warnings = 0
    run 1 MO : E0 - c - exact = 4.190e-12, dE = 3.46e-07, tol*scale = 4.60e-08, warnings = 1
    run 1 MPO: E0 - c - exact = 4.603e-11, dE = 1.69e-07, tol*scale = 9.99e-06, warnings = 0
    run 2 MO : E0 - c - exact = -4.905e-12, dE = 6.15e-08, tol*scale = 4.60e-08, warnings = 1
    run 2 MPO: E0 - c - exact = 1.510e-11, dE = 3.13e-08, tol*scale = 9.99e-06, warnings = 0

(p2, an earlier run on v3: 'Heis-E0 as MPO: E0=-2.709e-15 dE=2.81e-16 scale=2.71e-15 converged=False warnings: 1' against 'Heis-E0 as MO: E0=-2.823e-15 dE=5.68e-16 scale=15 converged=True warnings: 0'; on 'python' every MPO-set H raises NotImplementedError)
```

**Reviewer (CONFIRMED, NARROWED)**: On itensor_version=3, an H set as an already-built MPO (set_hamiltonian(StaticOperator), v3 only, since "python" refuses that route) has no .op terms, so groundstate.energy_scale() falls back to max(|e0|, 1e-300). When the ground energy of that H is 0 (S^2_total, H - E0, any operator whose minimum is 0), |e0| is roundoff (1e-16 to 5e-15), the threshold GS_SWEEP_TOL*scale is about 1e-24, and every solve fails the check. The solve is converged to machine precision but warns "did not converge", sets gs_certificate['converged']=False and marks the state, so every later gs_energy()/get_gs() warns again. Reproduced in 3 of 3 runs on 6 spins (maxm=40, nsweeps=20): E0 = -5e-15 to 8e-16 against an ED minimum of -1e-15, dE = 9e-17 to 1.3e-15, and 3 warnings per run (the solve and two reuses). The same S^2_total written as a MultiOperator gets scale 108 from its coefficients and is silent in 3 of 3 runs. An MPO-set Heisenberg H with E0 = -2.49 is silent, so the false alarm comes only from E0 near 0. A second effect has the same root: the MPO fallback counts a constant in the scale, so toMPO(h + c) gets a threshold about c/(sum of the coefficients) looser than the same h + c as a MultiOperator (333x at L=16 and 217x at L=24 with c=1e4). This is only a threshold inconsistency. No hidden wrong energy was found: in every run both routes are within 5e-11 of the free-fermion E0.

I wrote my own probe and ran it on d22 against the frozen 6541732e (dmrgpy imported from <d22-tree>/src, BLAS pinned, sweeps pinned). The core claim reproduces exactly. The MPO-set S^2_total warns in 3 of 3 runs, with converged=False and scale equal to |E0| (5e-15, 8e-16, 1.5e-15). The same operator as a MultiOperator is silent with scale 108. ED gives the anchor, a minimum of -1e-15, which is 0. The reuse warning also fires: gs_energy() and get_gs() each repeat it, 3 warnings per run.

Ways I tried to refute it:
(a) Is it documented? The energy_scale docstring states the |e0| fallback. Neither development.md's sweep-check section nor .claude/rules/session.md and thresholds.md mention that an MPO-set H with E0 near 0 always warns. No known_issue, Left open item or ROADMAP entry covers it. The CLAUDE.md Left open item "MPO-set Hamiltonian and small-unit real-time evolution" is about ITensor's absolute thresholds, not this 2026-12-02 fallback. The Thresholds rule asks for a threshold relative to a scale of the operator, and |e0| is not one when e0 is 0.
(b) Is the probe wrong? No. The sweeps are pinned, dE is at roundoff, and the energy matches ED to 5e-15. A tolerance below the method's error is exactly the defect here, not an error of the probe.
(c) Is the anchor real? Yes. ED and the closed form both give 0 for the minimum of S^2. The MO control shows the threshold depends on the route.
(d) Does the size survive? Yes: 6 of 6 runs warn (hunter's 3 and mine), with dE between 2e-17 and 1.3e-15.

What I narrowed: the constant-shift half is only an inconsistency of the threshold. At L=16 both routes were silent (dE of 5e-10 to 1e-9). The tolerances were 3.0e-8 on the MO route and 1.0e-5 on the MPO route, so the 333x gap reproduces, but no unconverged energy got through. The hunter says the same. Severity stays LOW: the returned numbers are right, and the false warning sends the user to raise maxm for an exact result. Existing tests pass through it because test_gs_convergence_check.py builds every H as a MultiOperator, and the docstring example toMPO(H)+g*S2 has E0 far from 0.

Struck by the reviewer:

- That the looser threshold for toMPO(h + c) hid an unconverged or wrong energy: in both the hunter's L=24 and my L=16 runs every energy is within 5e-11 of the exact free-fermion E0, so this half stands only as a 217x to 333x inconsistency of the threshold, not as a silent wrong number.
- 'Frustration-free model' as a case that triggers it: not measured; only S^2_total and Heisenberg minus E0 (hunter's p2) were run. A frustration-free H triggers it only when written so that its minimum is exactly 0.

**Suggested fix** (hunter): Give an MPO-set H a scale taken from the operator, not from its eigenvalue. A cheap choice that also excludes the constant part is the normalized Hilbert-Schmidt norm of H minus its trace part, sqrt(tr(H^2)/d - (tr(H)/d)^2), computed once per send from MPO overlaps. This is the analogue of the sum of non-constant coefficients the MO route uses, and it is O(sqrt(L)) to O(L) for local H. A floor on |e0| alone does not help, because at E0 = 0 both dE and |e0| are roundoff. Returned energies and states do not change. Only the warning and gs_certificate['converged'] change.

**Reviewer on the fix**: I agree with the direction: the scale must come from the operator, not from its eigenvalue, and a floor on |e0| cannot work. I propose a cheaper fix that keeps the two routes consistent. StaticOperator is always built from a MultiOperator (multioperatortk/staticoperator.py, __init__(MO, MBO)), so it can carry the scale of the MO route: s = the sum of the magnitudes of the non-constant coefficients, plus its constant c. Then propagate a bound through its algebra: |v|*s for a scalar, s1+s2 for a sum, and s1*s2 + |c1|*s2 + |c2|*s1 for the non-constant part of a product. energy_scale() then reads h.scale when H has no .op. For toMPO(h) this is exactly the MO scale, so the 217x gap is gone. It costs nothing, and like the MO scale it bounds the spectral range. The Hilbert-Schmidt route the hunter suggests, sqrt(tr(H^2)/d - (tr(H)/d)^2), is a different scale: O(sqrt(L)) where the MO scale is O(L). So the two routes would still judge one operator differently. It also needs the MPO product H*H, and the trace grows as d = 2^L. Keep |e0| as a last resort only for an MPO that comes from nowhere. Add a test with the MPO-set S^2_total that expects no warning.

### 19. The ROUNDOFF error estimate of MPSSum does not bound the actual pair-route error of norm2() on "python" at 20 sites: the error exceeds the estimate in 5 of 5 seeds at eps=1e-5, by up to 1.71 times, so info['error'] is understated and the tol switch can miss by that factor.

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `mps-sum-esr` &middot; cluster `mpssum-2`

**Status**: FIXED in `5c2efc15`, wider than claimed. The rounding estimate is 8 eps sqrt(L), calibrated against a long-double anchor from 8 to 100 sites on both backends (a constant 8 eps was 3.9 times too small at 100 sites). Pinned by `tests/test_audit_2026_12_06_mpssum.py`.

**Where**: src/dmrgpy/mpssum.py:50-59 (ROUNDOFF and its calibration comment), src/dmrgpy/mpssum.py:627-629 (_bilinear error estimate)

Expected: the module docstring states that the estimate ROUNDOFF w sum_a |c_a|^2 ||b_a||^2, with ROUNDOFF = 8 eps, bounds the rounding error of a quadratic quantity with a 2x margin. That margin was calibrated on 8 to 12 sites at bond 2 to 16 (worst 4.06 eps). What happens: the estimate does not depend on L or chi (it is 3.55e-5 relative in every line at eps=1e-5), while the rounding of an MPS overlap grows with the length of the contraction. On "python" at L=20, chi=32, the error of norm2() of x = (b - a)/eps against dense vectors of a and b is 1.10 to 1.71 times the estimate in all five seeds at eps=1e-5, and 0.89 at eps=1e-4. At L=16 the worst was 0.973 for python chi=32 (same probe, L=16 run), already at the edge. v3 stays at or below 0.43 at both sizes. The anchor is the dense vector (b_dense - a_dense)/eps formed from the actual b, so it measures only the pair-route rounding and carries about 1e-11 of error at eps=1e-5. Consequence: info['error'] and info['relative_error'] are too small by up to 1.7x, and the switch at tol can leave a value up to about 1.7x tol in error without a warning. Why the tests pass: test_cancellation_estimate_bounds_the_error uses 8 spins at bond 4, inside the calibration range.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/mps-sum-esr/estimate_scale20.py 20
```

```python
"""Does mpssum's ROUNDOFF estimate bound the actual error of norm2() of a
cancelling sum x = (b - a)/eps at larger L and bond dimension than it was
calibrated on (8 to 12 sites, bond 2 to 16)? Anchor: dense vectors of a
and b (x_dense = (b - a)/eps loses the digits once, 1e-16/eps)."""
import sys
import warnings
import numpy as np
from dmrgpy import spinchain
from dmrgpy.mps import MPS

def rnd(sc):
    w = MPS(sc, cpp_handle=sc._session.random_mps()).copy()
    return w*(1./np.sqrt(abs(sc.overlap(w, w))))

def dense(sc, w):
    As = [np.asarray(A) for A in sc._session.mps_site_arrays(w.cpp_handle)]
    v = As[0][0] # (d, chi)
    for A in As[1:]:
        v = np.tensordot(v, A, axes=(1, 0)) # (D, d, chi)
        v = v.reshape(-1, A.shape[2])
    return v[:, 0]

L = int(sys.argv[1]) if len(sys.argv) > 1 else 16
for iv in ("python", 3):
    for chi in (32,):
        worst = 0.
        for seed in (1, 2, 3, 4, 5):
            np.random.seed(seed)
            sc = spinchain.Spin_Chain([2]*L, itensor_version=iv)
            sc.set_hamiltonian(sum(sc.Sz))
            sc.maxm, sc.nsweeps, sc.cutoff = chi, 4, 0.
            s = sc._session
            s.set_sweep_params(chi, 4, 0., 0.)
            a, c = rnd(sc), rnd(sc)
            ad = dense(sc, a)
            for eps in (1e-3, 1e-4, 1e-5):
                s.set_sweep_params(4*chi, 4, 0., 0.)
                b = MPS(sc, cpp_handle=s.sum_mps_weighted(
                    [a.cpp_handle, c.cpp_handle], [1., eps],
                    method="exact")).copy()
                s.set_sweep_params(chi, 4, 0., 0.)
                xd = (dense(sc, b) - ad)/eps
                ref = np.real(np.vdot(xd, xd))
                x = sc.mps_sum([b, a], [1/eps, -1/eps])
                v, info = x.norm2(info=True, tol=1.0) # pair route, no fallback
                err = abs(v - ref)/ref
                ratio = err/info["relative_error"]
                worst = max(worst, ratio)
                print("iv=%s L=%d chi=%d seed=%d eps=%.0e |x|^2=%.12f "
                      "err=%.2e estimate=%.2e ratio=%.3f"
                      % (iv, L, chi, seed, eps, ref, err,
                         info["relative_error"], ratio), flush=True)
        print("  worst ratio iv=%s chi=%d: %.3f" % (iv, chi, worst), flush=True)
```

Observed:

```
iv=python L=20 chi=32 seed=1 eps=1e-03 |x|^2=1.000000000000 err=8.86e-10 estimate=3.55e-09 ratio=0.249
iv=python L=20 chi=32 seed=1 eps=1e-04 |x|^2=1.000000000000 err=2.25e-07 estimate=3.55e-07 ratio=0.634
iv=python L=20 chi=32 seed=1 eps=1e-05 |x|^2=0.999999999997 err=4.62e-05 estimate=3.55e-05 ratio=1.301
iv=python L=20 chi=32 seed=2 eps=1e-03 |x|^2=1.000000000000 err=1.84e-09 estimate=3.55e-09 ratio=0.519
iv=python L=20 chi=32 seed=2 eps=1e-04 |x|^2=1.000000000000 err=3.16e-07 estimate=3.55e-07 ratio=0.890
iv=python L=20 chi=32 seed=2 eps=1e-05 |x|^2=1.000000000000 err=3.90e-05 estimate=3.55e-05 ratio=1.096
iv=python L=20 chi=32 seed=3 eps=1e-03 |x|^2=1.000000000000 err=1.16e-09 estimate=3.55e-09 ratio=0.327
iv=python L=20 chi=32 seed=3 eps=1e-04 |x|^2=1.000000000000 err=1.16e-07 estimate=3.55e-07 ratio=0.327
iv=python L=20 chi=32 seed=3 eps=1e-05 |x|^2=0.999999999999 err=4.19e-05 estimate=3.55e-05 ratio=1.178
iv=python L=20 chi=32 seed=4 eps=1e-03 |x|^2=0.999999999997 err=1.39e-09 estimate=3.55e-09 ratio=0.390
iv=python L=20 chi=32 seed=4 eps=1e-04 |x|^2=1.000000000000 err=1.16e-07 estimate=3.55e-07 ratio=0.327
iv=python L=20 chi=32 seed=4 eps=1e-05 |x|^2=0.999999999997 err=6.08e-05 estimate=3.55e-05 ratio=1.711
iv=python L=20 chi=32 seed=5 eps=1e-03 |x|^2=1.000000000000 err=1.50e-09 estimate=3.55e-09 ratio=0.423
iv=python L=20 chi=32 seed=5 eps=1e-04 |x|^2=1.000000000000 err=4.35e-08 estimate=3.55e-07 ratio=0.122
iv=python L=20 chi=32 seed=5 eps=1e-05 |x|^2=0.999999999991 err=3.90e-05 estimate=3.55e-05 ratio=1.096
  worst ratio iv=python chi=32: 1.711
iv=3 L=20 chi=32 seed=1 eps=1e-03 |x|^2=1.000000000000 err=4.79e-10 estimate=3.55e-09 ratio=0.135
iv=3 L=20 chi=32 seed=1 eps=1e-04 |x|^2=1.000000000002 err=7.07e-09 estimate=3.55e-07 ratio=0.020
iv=3 L=20 chi=32 seed=1 eps=1e-05 |x|^2=1.000000000023 err=4.03e-06 estimate=3.55e-05 ratio=0.113
iv=3 L=20 chi=32 seed=2 eps=1e-03 |x|^2=0.999999999999 err=1.36e-10 estimate=3.55e-09 ratio=0.038
iv=3 L=20 chi=32 seed=2 eps=1e-04 |x|^2=0.999999999987 err=1.11e-08 estimate=3.55e-07 ratio=0.031
iv=3 L=20 chi=32 seed=2 eps=1e-05 |x|^2=0.999999999872 err=1.12e-06 estimate=3.55e-05 ratio=0.031
iv=3 L=20 chi=32 seed=3 eps=1e-03 |x|^2=1.000000000000 err=3.17e-10 estimate=3.55e-09 ratio=0.089
iv=3 L=20 chi=32 seed=3 eps=1e-04 |x|^2=1.000000000005 err=7.08e-09 estimate=3.55e-07 ratio=0.020
iv=3 L=20 chi=32 seed=3 eps=1e-05 |x|^2=1.000000000032 err=5.48e-06 estimate=3.55e-05 ratio=0.154
iv=3 L=20 chi=32 seed=4 eps=1e-03 |x|^2=1.000000000001 err=3.17e-10 estimate=3.55e-09 ratio=0.089
iv=3 L=20 chi=32 seed=4 eps=1e-04 |x|^2=1.000000000006 err=6.16e-08 estimate=3.55e-07 ratio=0.174
iv=3 L=20 chi=32 seed=4 eps=1e-05 |x|^2=1.000000000043 err=5.48e-06 estimate=3.55e-05 ratio=0.154
iv=3 L=20 chi=32 seed=5 eps=1e-03 |x|^2=1.000000000001 err=1.50e-09 estimate=3.55e-09 ratio=0.423
iv=3 L=20 chi=32 seed=5 eps=1e-04 |x|^2=1.000000000011 err=2.93e-08 estimate=3.55e-07 ratio=0.082
iv=3 L=20 chi=32 seed=5 eps=1e-05 |x|^2=1.000000000121 err=1.12e-06 estimate=3.55e-05 ratio=0.031
  worst ratio iv=3 chi=32: 0.423
```

**Reviewer (CONFIRMED, NARROWED)**: On "python", the ROUNDOFF estimate of MPSSum (src/dmrgpy/mpssum.py:50-59, used in _bilinear at 627-629) understates the pair-route error of norm2() for the cancelling sum it was calibrated on, x = (b - a)/eps with b = a + eps c formed by sum_mps_weighted(method="exact"), once the chain is beyond the 8 to 12 sites of the calibration. At L=20, chi=32 and eps=1e-5 the error is 1.10 to 1.71 times info['relative_error'] in 5 of 5 seeds. At L=22 the worst ratio is 1.75 and at L=24 it is 1.88. The excess comes from one Gram entry, <b|b> of the exactly summed state. It is off by 16 to 32 ulps at L=16 to 24 and by 22 to 38 ulps at L=50 to 100 at bond 64, against an anchor that needs no dense vector. Freshly drawn random MPS at bond 32 to 128 stay at 0 to 6 ulps up to L=100. So the error does not grow with contraction length in general, and it stops growing after about 24 sites. The norm2 ratio this implies at L=100, chi=32 is about 2.4, roughly (<b|b> error)/16 ulps. I inferred that value and did not measure it directly. At chi=64 and L=100, <b|b> was off by only 1 to 10 ulps. The consequence is that info['error'] and info['relative_error'] are low by up to about 2x on "python", so a norm or expectation value just under tol can carry an error of up to about 2x tol with no fallback and no warning. v3 stays under the estimate: 0.20 to 0.56 of it at L=12 to 24. The returned values are unchanged and only the error report is wrong, so severity is LOW.

The repro holds, and the "python" numbers match the hunter's to every digit: I ran the hunter's probe on d22 against the frozen 6541732e (probe20.out). Python's worst ratio at L=20 was 1.711, with 1.301, 1.096, 1.178, 1.711 and 1.096 at eps=1e-5. On v3 the worst was 0.199 in my run against the hunter's 0.423, at identical seeds. The reason is that v3's random_mps is not seeded by np.random.seed, so the v3 lines are unseeded random starts. Either way they stay under the estimate.

I attacked the anchor and it holds. x_dense = (b_dense - a_dense)/eps carries about L*u/eps, roughly 4e-10, of rounding. That is five orders below the measured 4e-5, so the norm2 error is real and comes from the pair route.

I attacked the calibration intent and it does not save the code. The comment at mpssum.py:50-59 sets 8 eps to "twice that worst case" (4.06 eps on 8 to 12 sites), so the design intent is a bound with a 2x margin, and here the bound is exceeded. tests/test_mpssum.py's _floor_case uses 8 spins at bond 4, inside that calibration range, so test_cancellation_estimate_bounds_the_error passes through it. This part of the hunter's account is correct.

I attacked the mechanism and struck it. In scan.py I split the error by Gram entry against a long-double dot of the dense vectors. On "python" at chi=32 for L=8, 12, 16, 20, 22, 24, the worst <b|b> error was 3, 7, 14.5, 22, 27 and 32 u. The <a|a> and <a|b> entries stayed at 0.1 to 4 u at every L. A plain numpy left sweep of the same site arrays gives the same <b|b> value bit for bit, so the session's inner() is not at fault. At chi=8, L=20 the worst ratio was 1.137, so it is not only chi=32.

gauge.py uses a long-double left-sweep anchor with no dense vector, up to L=100:

- A random MPS at bond chi or 2chi is off by 0 to 6 u at every L up to 100 (bond 32 to 128).
- The summed b at bond 64 is off by 22 to 25 u at L=20, 29.5 to 32.5 u at L=24, 32 to 36 u at L=50 and 36 to 38 u at L=100. It stops growing after about 24 sites.
- A left QR sweep in double does not cure b. The QR'd b is still off by 20 to 41 u, so canonicalizing before the Gram would not help.
- At chi=64 (b at bond 128) and L=100, b is off by only 1 to 10 u.

So the excess is specific to the exactly summed state on "python". It is not a generic growth of overlap rounding with contraction length.

v3 grows mildly but stays under the estimate. Its worst ratio is 0.173, 0.277 and 0.564 at L=12, 20 and 24, with Gram errors of 2, 6 and 8 u.

On the size: 1.71x at L=20 is a floor. I measured 1.875 at L=24 directly. About 2.4x at L=100, chi=32 is inferred from the per-pair error (bb/16) and not measured on norm2 itself. That stays inside a factor of about 3, so LOW stands.

Files:

- <scratch>/review/mps-sum-esr-2/probe.py with probe20.out
- scan.py with scan_py.out, scan_v3.out, scan_py24.out and scan_py_chi8.out. scan_py.out was produced before a sed edit that only added the chi argument and changed the summary line.
- gauge.py with gauge_a.out and gauge_b.out

All are in the same folder.

Struck by the reviewer:

- "The rounding of an MPS overlap grows with the length of the contraction": struck as a general statement. Random MPS at bond 32 to 128 round at 0 to 6 ulps in <w|w> up to L=100 on "python". Only the state formed by sum_mps_weighted(method="exact") rounds badly, and it stops growing after about 24 sites (32 to 38 ulps from L=24 to 100 at bond 64).
- "v3 stays at or below 0.43": the hunter's v3 numbers come from an unseeded random start (v3's random_mps ignores np.random.seed). The verdict that v3 stays under the estimate survives: 0.20 at L=20 in my run, and at most 0.56 at L=24.
- "by up to 1.71 times" as an upper size: it is a floor. I measured 1.875 at L=24, and about 2.4 at L=100 is inferred from the per-pair error.

**Suggested fix** (hunter): Make the estimate grow with the length of the contraction. One way is to scale ROUNDOFF by the number of sites, or by sqrt(L * chi) as for a long dot product, recalibrated on 8 to 24 sites at bond 8 to 64 on both backends. Another is to measure the rounding of the actual pairs, for example by computing the Gram diagonal twice in different contraction orders. Then pin the bound with a test at L=20 on "python". The returned values do not change. info['error'] and info['relative_error'] grow, and with them the set of calls that fall back or warn at the default tol.

**Reviewer on the fix**: I disagree with the main suggested fix, which scales ROUNDOFF by L or by sqrt(L*chi). The error does not grow with contraction length in general. Random MPS stay at 0 to 6 ulps up to L=100, and the exactly summed state stops growing after about 24 sites. An L-proportional factor would therefore overstate the error by roughly 4x at L=100 and push v3 into needless fallbacks, since v3 already sits at 0.2 to 0.56 of the current estimate. The alternative of computing the Gram diagonal twice in different contraction orders would not catch this case either: the session's inner() and a plain numpy left sweep give the same <b|b> bit for bit. Canonicalizing the states before the Gram does not help either, because a left-QR'd b still rounds at 20 to 41 ulps.

The simplest fix that holds is to recalibrate the constant. Extend the calibration of the mpssum.py:50-59 comment to the floor case on "python" at 20 to 100 sites and bond 32 to 128. The worst Gram error there is about 41 ulps, so the norm2 ratio is about 2.6. Keeping the stated 2x margin then needs ROUNDOFF of about 20 to 24 eps, which also covers v3 with room to spare. At tol=1e-8 this lowers the fallback threshold on the cancellation factor from about 5.6e6 to about 2e6. A per-backend constant is the other option, but it is not worth the added interface.

A follow-up lead is the reason the output of "python"'s exact sum rounds 5 to 10 times worse in <b|b> than a random MPS of the same bond dimension. That reason, not the estimate, may be the real defect. Pin whichever fix is chosen with a test at L=20 to 24 on "python". The returned values do not change; only info['error'] and the set of calls that fall back or warn do.

Other defects the reviewer met:

- Lead, not confirmed as a defect: on "python", the MPS returned by sum_mps_weighted(method="exact") rounds 5 to 10 times worse in its own norm than a random MPS of the same bond dimension. I measured this against a long-double left sweep of the same site arrays. b = a + 1e-5 c at bond 64 is off by 22 to 38 ulps at L=20 to 100, while random MPS at bond 64 to 128 are off by 0 to 6 ulps. A left QR sweep in double does not cure it (20 to 41 ulps), and at chi=64 (bond 128) and L=100 the same construction is off by only 1 to 10 ulps, which is not monotonic in bond dimension. v3's exact sum gives at most 8 ulps at L=24. The mechanism is unknown, possibly the eps-sized singular values the sum carries. It matters wherever exactly summed states enter a cancelling Gram: MPSSum, the nhlevels._combine route and the BiCGSTAB recurrence. Probe: <scratch>/review/mps-sum-esr-2/gauge.py, outputs gauge_a.out and gauge_b.out in the same folder.

### 20. MPSSum.contract(method=...) accepts different method names on the two tier-one backends: "pairwise" raises ValueError on "python" and works on v3, and "densitymatrix" works on "python" and raises on v3, while ED accepts all four.

`interface` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `mps-sum-esr` &middot; cluster `mpssum-3`

**Status**: FIXED in `5c2efc15` and `749274ad`. One vocabulary of `contract(method=)`: an unknown name is `ValueError` everywhere, a known name a backend lacks is `capabilities.REFUSAL`. Pinned by `tests/test_audit_2026_12_06_mpssum.py`.

**Where**: src/dmrgpy/mpssum.py:424-469 (MPSBasis.contract passes method straight to the session), src/dmrgpy/pyitensor/mpsalgebra.py:592-596 (sum_many methods), src/dmrgpy/mpscpp3/chain_session.h:1510 (sum_mps_weighted methods)

Expected: under the package principle that v3 and "python" give the same results and raise in the same cases, one call should mean the same thing on both. The docstring of contract() says only that method is "passed through: None for the default sum, 'exact' for the direct sum truncated once". What happens: the session vocabularies differ. pyitensor's sum_many knows exact and densitymatrix, and v3's Chain::sum_mps_weighted knows pairwise and exact. A script written on one backend therefore raises on the other, and ED accepts every name and ignores it. The exception type is the same (ValueError) on both, so this is an interface inconsistency, not a wrong number. Why the tests pass: test_contract_passes_the_method_through only checks None and "exact", which both backends share.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/mps-sum-esr/contract_methods.py
```

```python
"""MPSSum.contract(method=...) passes method through to the session's
weighted sum: which method names does each backend take?"""
import numpy as np
from dmrgpy import spinchain

for iv in ("python", 3, "ED"):
    sc = spinchain.Spin_Chain([2]*6, itensor_version=("python" if iv == "ED" else iv))
    h = 0
    for i in range(5):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.1*sc.Sx[0])
    if iv == "ED":
        sc.mode = "ED"
    sc.maxm, sc.nsweeps = 16, 6
    gs = sc.get_gs()
    x = sc.mps_sum([gs, sc.applyoperator(sc.Sz[1], gs)], [1., 0.5])
    for m in (None, "exact", "pairwise", "densitymatrix"):
        try:
            y = x.contract(method=m)
            print("%-6s method=%-14r ok  <y|y>=%.12f  pair norm2=%.12f"
                  % (iv, m, np.real(sc.overlap(y, y)), x.norm2()))
        except Exception as ex:
            print("%-6s method=%-14r %s: %s" % (iv, m, type(ex).__name__, str(ex)[:110]))
```

Observed:

```
python method=None           ok  <y|y>=1.062500000000  pair norm2=1.062500000000
python method='exact'        ok  <y|y>=1.062500000000  pair norm2=1.062500000000
python method='pairwise'     ValueError: sum_many: unknown method 'pairwise' (have: exact, densitymatrix)
python method='densitymatrix' ok  <y|y>=1.062500000000  pair norm2=1.062500000000
3      method=None           ok  <y|y>=1.062500000000  pair norm2=1.062500000000
3      method='exact'        ok  <y|y>=1.062500000000  pair norm2=1.062500000000
3      method='pairwise'     ok  <y|y>=1.062500000000  pair norm2=1.062500000000
3      method='densitymatrix' ValueError: Chain::sum_mps_weighted: unknown method 'densitymatrix' (have: pairwise, exact)
ED     method=None           ok  <y|y>=1.062500000000  pair norm2=1.062500000000
ED     method='exact'        ok  <y|y>=1.062500000000  pair norm2=1.062500000000
ED     method='pairwise'     ok  <y|y>=1.062500000000  pair norm2=1.062500000000
ED     method='densitymatrix' ok  <y|y>=1.062500000000  pair norm2=1.062500000000
```

**Reviewer (CONFIRMED)**: MPSSum.contract(method=...) and MPSBasis.contract(coefs, method=...) do not have one vocabulary across the tier-one backends. The names are passed straight to the session's weighted sum. On "python", sum_many takes "exact" and "densitymatrix", and "pairwise" raises ValueError. On v3, Chain::sum_mps_weighted takes "pairwise" and "exact", and "densitymatrix" raises ValueError. The ED branch accepts exactly the four names None, "exact", "pairwise" and "densitymatrix", ignores them all and sums the vectors, and raises ValueError for any other name. So a script that names "pairwise" or "densitymatrix" works on one tier-one backend and raises on the other. The documented names, None and "exact" in the docstring and in docs/guide/operators.md, behave the same on v3, "python" and ED, and on all three a typo raises ValueError. No returned number is wrong. This is an interface inconsistency only, with severity LOW.

I ran the hunter's script and my own extended probe on d22 against the frozen tree at 6541732e. Both reproduce the split exactly. On "python", 'pairwise' raises `ValueError: sum_many: unknown method 'pairwise' (have: exact, densitymatrix)`. On v3, 'densitymatrix' raises `ValueError: Chain::sum_mps_weighted: unknown method 'densitymatrix' (have: pairwise, exact)`. ED accepts all four names. Every accepted call gives <y|y> equal to the pair norm2 of 1.0625 to 1e-11, so no number is wrong.

I also ran the probe inside an Sz=0 conserved sector. There "exact" is refused with NotImplementedError on both backends, as documented. The pairwise/densitymatrix split persists unchanged in the sector.

Attacks that failed:
- Intended or documented? The contract() docstring and the guide (docs/guide/operators.md, around line 162) name only contract() and contract(method="exact"). Neither documents "pairwise" or "densitymatrix" for contract.
- Already known? Nothing relevant turns up in KNOWN_DISAGREEMENTS, docs/known_issue_*.md, docs/numerical_changes.md, or the Left open / New leads sections of the audit records. The grep hits in docs/audit_2026_11_21_hole_hunt.md concern SUM_METHOD routes, not the contract vocabulary.
- A regression? No. `git log -S'"pairwise"'` over pyitensor/mpsalgebra.py and mpssum.py finds only f0210db3, the commit that added mpssum. "python" never accepted "pairwise", so the split is a design gap from f0210db3. The ED list of four names shows its author knew both vocabularies existed.
- Line numbers at 6541732e: the sum_many raise is at pyitensor/mpsalgebra.py:595 and chain.py's sum_mps_weighted at 926. The checked-out HEAD a5e907fd differs from 6541732e only in pyitensor/mpsalgebra.py randomMPS, not in these lines. The cited `where` is accurate.
- Internal callers: grep finds only None and "exact" passed to contract() or sum_mps_weighted (esrtk/spectrum.py, mpssum.py, algebra/arpacktk.py), so no library path hits the split.
- Why the tests pass: test_contract_passes_the_method_through in tests/test_mpssum*.py checks only None and "exact".

Not executed, read from source at 6541732e: the v2/julia_live branch of MPSBasis.contract accepts None and "pairwise", and refuses any other name with capabilities.REFUSAL (NotImplementedError), typos included. So there a typo raises a different exception type than on v3, "python" and ED. v2 is absent on d22 and julia_live is out of scope, so this is not measured.

Struck by the reviewer:

- "ED accepts every name and ignores it": struck. ED raises ValueError('contract: unknown method ...') for any name outside the four (None, 'exact', 'pairwise', 'densitymatrix'), as the 'exct' line of my probe shows. The true statement is narrower: ED accepts all four names and ignores which one is given.

**Suggested fix** (hunter): Give MPSBasis.contract one vocabulary for every backend. The simplest is to accept only None and "exact" and to raise capabilities.REFUSAL naming both for any other name on every backend, ED included. Alternatively, map "pairwise" and "densitymatrix" to each session's own default sum. No returned number changes.

**Reviewer on the fix**: I disagree with both options of the suggested fix.

Raising capabilities.REFUSAL (NotImplementedError) for every name other than None and "exact" would make a typo a NotImplementedError. That merges "unsupported here" with "you mistyped it", which is the dispatch mistake docs/development.md 4.10 warns against. Today a typo raises ValueError on v3, "python" and ED.

Mapping "pairwise" and "densitymatrix" to each session's default creates keywords nobody reads. A "pairwise" call on "python" would quietly run the density-matrix sum.

The better fix is one check at the top of MPSBasis.contract, before the kind dispatch, the same on every backend (ED, v3, "python", v2, julia_live):
- A method outside (None, "exact") raises ValueError naming both.
- "exact" where it does not exist (a conserved sector, v2, julia_live) raises REFUSAL, as now.

This drops "pairwise" and "densitymatrix" from the ED list and from the v2/julia branch. It also makes a typo there a ValueError instead of NotImplementedError. A test should then loop over all four names on every available backend.

The session-level sum_mps_weighted vocabularies can stay as they are: the only direct callers (algebra/arpacktk.py, nhlevels.py) pass "exact" or nothing. No returned number changes.

Other defects the reviewer met:

- Read from source at 6541732e, not executed (v2 is absent on d22 and julia_live is out of scope). In MPSBasis.contract (src/dmrgpy/mpssum.py:459-464), the fallback branch for v2 and julia_live refuses any method outside (None, 'pairwise') with capabilities.REFUSAL, which is NotImplementedError. That includes a plain typo such as 'exct', which raises ValueError on v3, 'python' and ED (measured above). The same mistyped keyword therefore raises a different exception type on julia_live than on the tier-one backends, against the principle that julia_live raises the same types. The fix proposed for the main finding (validate the name first, ValueError for unknown names, REFUSAL only for 'exact' where it does not exist) closes this too. Severity LOW.

### 21. ctmode="full" of the four-point tensor on a native spinful chain raises AttributeError on "python" (the session has no four_correlation_tensor_spinful), while the capability table marks the cell "yes" and v3 answers to 3e-10 of ED. An unavailable ctmode raises ValueError ("batched" on v3) where the table's refusal type is NotImplementedError.

`interface` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `backend-parity` &middot; cluster `misc-3`

**Status**: FIXED in `81e0a759`. `four_correlation_tensor_spinful` is ported to `"python"` (1e-10 from `fold`, 1e-5 from ED); a backend without a ctmode raises `capabilities.REFUSAL`, and the `sweep` refusal names `ctmode="fold"`. Pinned by `tests/test_audit_2026_12_06_misc.py` and the new conformance probe `p_four_point_full`.

**Where**: src/dmrgpy/entropytk/correlationentropy.py:542-550 (get_four_correlation_tensor_cpp calls self._session.four_correlation_tensor_spinful on any backend); src/dmrgpy/entropytk/correlationentropy.py:451,482 (ValueError for a backend that lacks fold/batched); src/dmrgpy/capabilities.py (row correlator.four_point.full, _Y for "python"); ROADMAP.md:98; src/dmrgpy/fermionchain.py:411-412 ("it always is, for itensor_version=3")

Expected: a cell marked "yes" answers, and a call a backend cannot do raises capabilities.REFUSAL (NotImplementedError), the same on v3 and "python".

What happens:
- On Spinful_Fermionic_Chain_Native, wf.get_four_correlation_tensor(ctmode="full") works on v3 (max deviation from ED 3.0e-10). On "python" it raises AttributeError: 'Chain' object has no attribute 'four_correlation_tensor_spinful'. ROADMAP.md:98 and the table say "incl. spinful-native sites" with yes on "python". The class docstring says full "always is [available], for itensor_version=3". So the table cell and the code disagree, and one of them is wrong.
- ctmode="batched" on v3 raises ValueError ("needs itensor_version='python'"), while ctmode="sweep" on native raises NotImplementedError. That is two exception types for "not available here".

No number is wrong: the default ctmode on "python" ("batched") and ctmode="explicit" agree with ED, at the state's convergence of 5.8e-7.

Why it survived: correlator.four_point.full is in NO_PROBE of tests/test_capability_conformance.py, so the cell is written in the table and checked by nothing.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/backend-parity/f4_fourpoint_full.py
```

```python
# ctmode="full" of the four-point tensor on a native spinful chain, a cell
# the capability table marks "yes" on v3 and "python"; and what an
# unavailable ctmode raises on each backend
import numpy as np, warnings
warnings.simplefilter("ignore")
from dmrgpy import fermionchain, capabilities
print("table:",capabilities.status("correlator.four_point.full",3),
      capabilities.status("correlator.four_point.full","python"),
      "| REFUSAL is",capabilities.REFUSAL.__name__)
def native(b):
    fc=fermionchain.Spinful_Fermionic_Chain_Native(3)
    if b=="ED": fc.mode="ED"
    elif b=="python": fc.setup_python()
    else: fc.setup_cpp(version=3)
    fc.maxm=40; fc.nsweeps=12
    h=0
    for i in range(2): h=h+fc.Cdagup[i]*fc.Cup[i+1]+fc.Cdagdn[i]*fc.Cdn[i+1]
    h=h+h.get_dagger()
    for i in range(3): h=h+1.5*fc.Nup[i]*fc.Ndn[i]-0.6*(fc.Nup[i]+fc.Ndn[i])+0.1*i*fc.Nup[i]
    fc.set_hamiltonian(h); return fc
ed=native("ED"); C,Cd=ed.C,ed.Cdag; m=len(C)
ref=np.array([[[[ed.vev((Cd[i]*C[j])*(Cd[k]*C[l])) for l in range(m)] for k in range(m)] for j in range(m)] for i in range(m)])
for b in (3,"python"):
    wf=native(b).get_gs()
    for ct in ("full","explicit","sweep","batched"):
        try: print(b,ct,"max dev from ED %.1e"%np.max(np.abs(np.array(wf.get_four_correlation_tensor(ctmode=ct))-ref)))
        except Exception as e: print(b,ct,"%s: %s"%(type(e).__name__,str(e)[:90]))
```

Observed:

```
table: yes yes | REFUSAL is NotImplementedError
3 full max dev from ED 3.0e-10
3 explicit max dev from ED 3.0e-10
3 sweep NotImplementedError: ctmode="sweep" has no native-spinful-site counterpart yet; use ctmode="full" (four_correla
3 batched ValueError: ctmode='batched' needs itensor_version='python'
python full AttributeError: 'Chain' object has no attribute 'four_correlation_tensor_spinful'
python explicit max dev from ED 5.8e-07
python sweep NotImplementedError: ctmode="sweep" has no native-spinful-site counterpart yet; use ctmode="full" (four_correla
python batched max dev from ED 5.8e-07
```

**Reviewer (CONFIRMED, NARROWED)**: On Spinful_Fermionic_Chain_Native, get_four_correlation_tensor(ctmode="full") raises AttributeError ('Chain' object has no attribute 'four_correlation_tensor_spinful') on itensor_version="python". get_four_correlation_tensor_cpp (src/dmrgpy/entropytk/correlationentropy.py:542-550) calls self._session.four_correlation_tensor_spinful on any non-Julia backend, and only the v3 session has that method (mpscpp3/chain_session.h:3597). On v3 the same call matches ED to 4e-10 to 1e-9 over two seeds. The capability row correlator.four_point.full is "yes" on "python", and ROADMAP.md says "incl. spinful-native sites". On spinless fermion chains "full" works on "python" (4e-13 from ED), so the row is right there and the gap is only native spinful sites. The cell is in NO_PROBE ("to write") in tests/test_capability_conformance.py, so nothing checks it. ctmode="sweep" on native spinful raises NotImplementedError, and its message points to ctmode="full", which on "python" is exactly this AttributeError. Smaller point: ctmode="batched" on v3 refuses with ValueError, where the package refusal type is NotImplementedError. "batched" has no row in the capability table, because it is a python-only engine by design. No number is wrong. The default ctmode ("batched" on python, "fold" on v3), "explicit" and "fold" all agree with ED to the convergence of the state on both backends.

I ran my own probe on d22 against the frozen tree. It uses a 3-site native spinful Hubbard chain with nsweeps=12 and maxm=40, takes ED as the reference, and runs seeds 1 and 2, plus a 5-site spinless control. Reproduced. On "python", "full" raises AttributeError for both seeds. On v3, "full", "explicit" and "fold" deviate from ED by 3.9e-10 (seed 1) and 1.0e-9 (seed 2). On "python", "explicit", "fold" and "batched" deviate by 5.6e-7 and 4.2e-7. That residual is the convergence of the state, the same for every ctmode, so it is not a defect.

Attacks I tried:
(a) Is it documented? Neither docs/known_issue_*, the audit records' Left open and New leads sections, nor KNOWN_DISAGREEMENTS mentions it. The table row is _Y on python, and ROADMAP's text claims native spinful coverage with no python caveat. Not documented.
(b) Is the probe wrong? The sweeps are pinned, there are two seeds, and the AttributeError is structural: pyitensor/chain.py has four_correlation_tensor, _sweep, _fold and _batched but no _spinful. The probe is sound.
(c) Is the anchor real? ED anchors v3's answer and the control shows python's spinless "full" is correct, so the defect is a missing method, not a disagreement.

Sub-claim refined: the hunter cites the fermionchain.py docstring ("it always is, for itensor_version=3") as part of the disagreement. That docstring is correct as written, since it names only v3. The table and ROADMAP are what overclaim.

The ValueError sub-claim stands only in a narrow sense. "batched" is documented as python-only and has no table cell. "fold" works on both v3 and python, so its ValueError fires only on v2 (frozen) and julia_live (out of scope). Severity stays LOW: a crash with no wrong number, and the default path never reaches it.

Struck by the reviewer:

- The fermionchain.py:411-412 docstring is evidence of a code/table disagreement: it only claims availability on itensor_version=3, which is true.
- The ValueError of ctmode="fold" as a v3/"python" parity gap: "fold" works on both v3 and "python" (dev 3.9e-10 / 5.6e-7 from ED); its ValueError fires only on v2 and julia_live.

**Suggested fix** (hunter): In get_four_correlation_tensor_cpp, on a native spinful chain whose session has no four_correlation_tensor_spinful, either route to ctmode="fold" (exact, the same tensor) or raise NotImplementedError naming "fold" and "batched". Make the backend-availability refusals of "fold" and "batched" NotImplementedError rather than ValueError, keeping ValueError for a ctmode that is not a name. Add a probe for the row to the conformance test. Settle the "python" cell in the code, or list it in KNOWN_DISAGREEMENTS for the author; do not settle it by an edit of the table. No number changes.

**Reviewer on the fix**: I agree with most of the fix, with three changes.

(1) A silent reroute of "full" to "fold" on "python" goes against the principle that a fallback warns and names the switch. If it reroutes, it has to warn. The cleaner fix is to give pyitensor's Chain a four_correlation_tensor_spinful, which makes the "yes" cell true. pyitensor already builds AutoMPOs on Electron sites with its own Jordan-Wigner threading, and v3's routine is one AutoMPO per tuple over Cdagup/Cup/Cdagdn/Cdn, so this is a short port. The other option is to raise NotImplementedError naming "fold" and "batched". Either way, the "python" cell stays settled in code, never by editing the table, as the hunter says.

(2) The sweep refusal message at correlationentropy.py:602-604 has to change too. It sends every native spinful user to ctmode="full", which crashes on "python". It should name "fold" (exact on v3 and python, and the v3 default) instead.

(3) Making "batched" refuse with NotImplementedError on v3 is fine, and keeping ValueError for a ctmode that is not a name is right. The "fold" refusal matters only on v2 and julia_live, so it is low value.

Add the conformance probe for correlator.four_point.full with a native spinful chain, since a spinless-only probe would pass on python and miss this.

Other defects the reviewer met:

- The NotImplementedError of ctmode="sweep" on Spinful_Fermionic_Chain_Native (correlationentropy.py:602-604) tells the caller to 'use ctmode="full" (four_correlation_tensor_spinful) instead'. On itensor_version="python" that advice leads straight to the AttributeError above (both seeds of my probe). The working alternative on both backends is ctmode="fold", 3.9e-10 from ED on v3 and 5.6e-7 on python. This is a misleading refusal message, LOW, and it belongs with the fix of this finding.

### 22. chain.cvm_solver is read by one comparison with "variational", so a misspelled value, any other value, and "variational" on a pair it does not serve all run the conjugate gradient with no warning (7 of 7 cases on each backend)

`interface` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `resolvent` &middot; cluster `resolvent-4`

**Status**: FIXED in `ae9f3076`. `cvm_solver` other than "cg" or "variational" raises `ValueError` before any work; "variational" on a pair it cannot take warns once and uses CG. Pinned by `tests/test_audit_2026_12_06_resolvent.py`.

**Where**: src/dmrgpy/cvm.py:57-98 (_use_ddmrg: line 73 returns False for anything but "variational", and the last line returns False for a pair that is not adjoint); src/dmrgpy/manybodychain.py:245; src/dmrgpy/sites.py:60 (the allowlist checks the name of the setting only)

Expected, by docs/development.md 4.10 and the package principle that an input out of reach falls back and says so: an unknown value raises, as inverse_solver does next to it (ValueError naming the allowed values), and a switch of route warns naming the switch. What happens: cvm_solver="varational", "ddmrg", "Variational" and 3.5 all return a spectrum from the conjugate gradient, the same as None, and cvm_solver="variational" on the pair (Sz0, Sz1) also runs the conjugate gradient, with an empty warning list in every case. The only sign is info["solver"]=="cg", which a call without info=True does not see. On this 6-site chain the two routes agree, so no number is wrong here. It matters where they do not: the Kondo rule file records the conjugate gradient as 0.115 of the peak off ED on the tunneling vertices of two spins on a metal where the variational route is at 6e-9 (I did not re-run that number), and ysr.py recommends cvm_solver="variational" as the check in three messages. Why the tests pass: no test sets a value other than "cg" and "variational", and the tests of the variational route use adjoint pairs.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/resolvent/repro_cvm_solver.py
```

```python
"""chain.cvm_solver is read by one comparison, != "variational": every
other value, and "variational" on a pair it does not serve, runs the
conjugate gradient with no word. inverse_solver, next to it, raises."""
import warnings, io, contextlib
import numpy as np
from dmrgpy import spinchain

def heis(version, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps = 40, 12
    return sc

es = np.linspace(0.2, 3.0, 5)
for v in ("python", 3):
    for solver, pair in (("variational", "adjoint"), ("variational", "general"), ("varational", "adjoint"),
                         ("ddmrg", "adjoint"), ("Variational", "adjoint"), (None, "adjoint"), (3.5, "adjoint")):
        sc = heis(v)
        sc.cvm_solver = solver
        name = (sc.Sz[1], sc.Sz[1]) if pair == "adjoint" else (sc.Sz[0], sc.Sz[1])
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            with contextlib.redirect_stdout(io.StringIO()):
                try:
                    r = sc.get_dynamical_correlator(submode="CVM", name=name, es=es, delta=0.2, info=True)
                    rep = r[2]
                    route = "cg" if rep.get("solver") == "cg" else ("variational" if "truncation_loss" in rep else "?")
                    res = "ran, route=%s" % route
                except Exception as e:
                    res = "raised %s" % type(e).__name__
        print("v=%-6s cvm_solver=%-14r pair=%-8s -> %-24s warnings=%s" % (v, solver, pair, res, [w.category.__name__ for w in wl]))
    sc = heis(v)
    sc.inverse_solver = "sweeps"
    try:
        sc.applyinverse(1.0 + 0.1j - sc.hamiltonian, sc.Sz[1]*sc.get_gs())
        print("v=%-6s inverse_solver='sweeps' ran" % v)
    except Exception as e:
        print("v=%-6s inverse_solver='sweeps' raised %s: %s" % (v, type(e).__name__, str(e)[:70]))
```

Observed:

```
v=python cvm_solver='variational'  pair=adjoint  -> ran, route=variational   warnings=['ExperimentalWarning']
v=python cvm_solver='variational'  pair=general  -> ran, route=cg            warnings=[]
v=python cvm_solver='varational'   pair=adjoint  -> ran, route=cg            warnings=[]
v=python cvm_solver='ddmrg'        pair=adjoint  -> ran, route=cg            warnings=[]
v=python cvm_solver='Variational'  pair=adjoint  -> ran, route=cg            warnings=[]
v=python cvm_solver=None           pair=adjoint  -> ran, route=cg            warnings=[]
v=python cvm_solver=3.5            pair=adjoint  -> ran, route=cg            warnings=[]
v=python inverse_solver='sweeps' raised ValueError: inverse_solver must be None, 'bicgstab' or 'sweep', got 'sweeps'
v=3      cvm_solver='variational'  pair=adjoint  -> ran, route=variational   warnings=[]
v=3      cvm_solver='variational'  pair=general  -> ran, route=cg            warnings=[]
v=3      cvm_solver='varational'   pair=adjoint  -> ran, route=cg            warnings=[]
v=3      cvm_solver='ddmrg'        pair=adjoint  -> ran, route=cg            warnings=[]
v=3      cvm_solver='Variational'  pair=adjoint  -> ran, route=cg            warnings=[]
v=3      cvm_solver=None           pair=adjoint  -> ran, route=cg            warnings=[]
v=3      cvm_solver=3.5            pair=adjoint  -> ran, route=cg            warnings=[]
v=3      inverse_solver='sweeps' raised ValueError: inverse_solver must be None, 'bicgstab' or 'sweep', got 'sweeps'
```

**Reviewer (CONFIRMED, NARROWED)**: chain.cvm_solver is read by a single comparison with "variational" (src/dmrgpy/cvm.py:73), and nothing checks its value. On v3 and on "python", the values "varational", "ddmrg", "Variational" and 3.5 (and None) run the conjugate gradient of submode="CVM" with no exception and no warning, and the constructor keyword cvm_solver="varational" is accepted, since sites.SETTINGS checks the name of a setting only. The sibling string settings all refuse an unknown value with a ValueError that names the allowed ones: inverse_solver, tevol_method and dmrg_method by my run, nh_gs_method by reading. So cvm_solver is the one outlier, in the shape docs/development.md 4.10 calls "an else branch doing two jobs". A second and weaker half stands as a gap against the 2026-12-01 principle only: cvm_solver="variational" on a pair that is not adjoint takes the conjugate gradient, which is the intended, documented and test-pinned route for that pair, but it switches without the warning the principle asks for ("warns naming the switch, never silently"). No returned number is wrong: on the 6-site Heisenberg chain every one of the 16 spectra is within 8e-8 of the peak of the ED resolvent (mode="ED", submode="INV"), for the adjoint pair and for (Sz0, Sz1). Interface defect, LOW.

I reproduced it on d22 against <d22-tree> with my own probe (maxm=40, nsweeps=12 pinned, v3 run first, the once-per-process ExperimentalWarning reset before every case, every spectrum compared with ED INV). The table of the hunter holds: only cvm_solver="variational" on the adjoint pair runs the variational route (1.2e-12 of the peak off ED on v3, 5.7e-14 on "python"), and every other case runs the conjugate gradient with an empty warning list (2.5e-9 to 7.9e-8 off ED). The parenthetical of the hunter on the ExperimentalWarning is right: with the reset, v3 raises it too.

The attacks, and what survived.

(1) Intended or documented? For the misspelled value, no. Nothing in CLAUDE.md, the rule files, the known issues, the Left open sections or KNOWN_DISAGREEMENTS covers it, and the four sibling settings raise. For the non-adjoint pair, yes in part: the fallback is the stated design in the docstring of _use_ddmrg ("falls back to CG rather than silently minimizing the wrong thing"), in the guide ("only for A equal to B^dagger"), in the 2026-09-25b record (finding 16, whose Expected line is this fallback), and it is pinned by tests/test_audit_2026_09_25b_cvm.py::test_variational_gate_sends_a_small_non_adjoint_pair_to_cg. What is left of that half is the missing warning, which the principle of 2026-12-01 asks for and which postdates the design.

(2) Probe wrong? No. Sweeps are pinned, the reference is exact ED, and the result is the same on two backends and independent of the random start, since it is a dispatch and not a number. One point of the probe of the hunter hid a sign: it redirected stdout.

(3) "The only sign is info["solver"]" does not hold. The two routes print different progress lines, unconditionally: the conjugate gradient prints "CVM in E = ... iterations = ... residual = ...", and the variational route prints "DDMRG in E = ... value = ...". My run shows the prefix for each case. This is not a warning and a reader has to know the two prefixes, but it is a second sign.

(4) Size. The count "7 of 7" is wrong: the first case of the seven is the control and runs the variational route. Six of seven run the conjugate gradient, and of these four are invalid values, one is None, and one is the documented fallback.

(5) The consequence. Neither the hunter nor I measured a case where the silent route gives a wrong number. The quoted 0.115 of the peak is in .claude/rules/kondo.md and docs/new_methods/chains_on_metal/README.md as quoted (the README gives 5.8e-9 for the variational route). The same README says the conjugate gradient stopped there at residuals of 1e-2 to 5e-2 of |b|, which is above 100*cvm_tol = 1e-3, the threshold of cvm._warn_if_unconverged. So by reading (not run) the conjugate gradient warns in that regime, and its message tells the reader to set cvm_solver='variational', which the reader believes is already set. So the consequence is a confusing warning, not a silent wrong number.

The v2 line of the suggested fix is by reading only (cvm.py:74), since d22 has no v2 extension.

Struck by the reviewer:

- "7 of 7 cases on each backend": the first case is the control and runs the variational route. Six of seven run the conjugate gradient: four invalid values, None, and the documented fallback for a pair that is not adjoint.
- "The only sign is info[\"solver\"]==\"cg\"": the conjugate gradient also prints "CVM in E = ... iterations ... residual" per frequency where the variational route prints "DDMRG in E = ... value", unconditionally on stdout. The probe of the hunter redirected stdout.
- The fallback of cvm_solver="variational" to the conjugate gradient on a pair that is not adjoint, as a dispatch defect: it is intended, documented (docstring of _use_ddmrg, the guide, finding 16 of the 2026-09-25b record) and pinned by test_variational_gate_sends_a_small_non_adjoint_pair_to_cg. Only the missing warning stands, against the 2026-12-01 principle.
- "It matters where they do not" as a silent wrong number: not measured by the hunter or by me. In the quoted Kondo case (0.115 of the peak) the conjugate gradient stopped at residuals of 1e-2 to 5e-2 of |b|, above the 1e-3 at which cvm._warn_if_unconverged fires, so by reading the route warns there. The warning recommends the setting the reader believes is set, which is confusing but not silent.
- The itensor_version=2 half ("variational" on v2 takes the conjugate gradient with no word): by reading only at cvm.py:74, not run, since d22 has no v2 extension.

**Suggested fix** (hunter): At the top of _use_ddmrg, raise ValueError for a cvm_solver that is not "cg" or "variational", with the wording of resolve_inverse_solver. When the value is "variational" and the call cannot take it (itensor_version=2, or a pair that is not proven adjoint), warn once with a RuntimeWarning that names the switch to the conjugate gradient and the reason, since the fallback itself is a correct route. No returned number changes; a misspelled value raises where it ran. (The v3 line for the adjoint pair shows no ExperimentalWarning only because that warning is once per process and the "python" row had already raised it.)

**Reviewer on the fix**: I agree with the first half: an unknown cvm_solver should raise a ValueError naming "cg" and "variational", in the wording of mpsalgebra.resolve_inverse_solver. Three points on how to do it.

(1) Put the name check in one small resolver and call it at the top of cvm.dynamical_correlator, before the operators and the ground state are touched, so a misspelled value costs nothing. _use_ddmrg can call the same resolver, but it is a predicate that tests call directly (test_audit_2026_09_25b_cvm.py), so the warning of the second half does not belong inside it.

(2) None needs an explicit decision. The fix as written makes None raise, and my run shows None works today as the default. No document names None for this setting, and there is no automatic choice behind it as there is for inverse_solver, so I would let it raise, but it is the pick of the author.

(3) For the second half, emit the RuntimeWarning from cvm.dynamical_correlator and once per chain (as _UNCONVERGED_WARNED does), since a matrix of correlators C_ij on one chain with cvm_solver="variational" sends every off-diagonal pair to the conjugate gradient. The fallback itself must stay: it is pinned by test_variational_gate_sends_a_small_non_adjoint_pair_to_cg, and that test keeps passing with a warning, since no pytest setting turns warnings into errors (I found no filterwarnings entry). For itensor_version=2 the siblings raise NotImplementedError (inverse_solver="sweep", TDVP_CBE) while the fix warns; on a frozen backend whose conjugate gradient is a correct route, the warning is the choice that follows the 2026-12-01 principle, and it was not run here.

The fix should also add its regression: pytest.raises(ValueError) for a misspelled value and pytest.warns for the pair that is not adjoint, on v3 and "python". No returned number changes, as the hunter says.

Other defects the reviewer met:

- Stale documentation of the backends of the variational route, by reading only. The docstring of cvm._use_ddmrg (src/dmrgpy/cvm.py:65-67) says the condition is itensor_version in ("python", 3) and that "v2 and julia_live use the CG", and the comment at src/dmrgpy/manybodychain.py:245-251 says 'itensor_version="python" or 3'. The code at cvm.py:74 admits "julia_live" too and sends it to mpsjulialive/ddmrg.py (cvm.py:142-156). Not run, since julia_live is out of scope on d22. No number depends on it.
- kpm_extrapolate_mode has no check of its value either, by reading only and not executed. algebra/kpmextrapolate.py::extrapolate_moments (lines 78-83) has an if/elif chain over "plain", "1/n" and "power" with no else, so an unknown value leaves ftrans unbound and the next line raises UnboundLocalError instead of a ValueError naming the allowed values. It is a crash and not a silent route, so it is low priority, but it is the same missing name check on a setting of sites.SETTINGS, and one resolver pattern could close both.

### 23. submode="CVM_explicit" takes delta <= 0 and inverse_nsweeps=0 without a word and reports converged=True: delta=-0.1 returns minus the spectrum (-0.2923 for an exact 0.2923), delta=0 and inverse_nsweeps=0 return zeros, and cvm_maxm=0 runs on "python" but raises on v3

`interface` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `resolvent` &middot; cluster `resolvent-5`

**Status**: FIXED in `ae9f3076` and `6e69a990`. `inverse_nsweeps` and `cvm_maxm` must be integers of at least 1, delta must be positive on CVM, CVM_explicit, CVMimag and KPM (v3 returned a curve at delta=0), and an ED-mode chain does not reach the session route. Pinned by `tests/test_audit_2026_12_06_resolvent.py`.

**Where**: src/dmrgpy/cvmexplicit.py:75-82 (cvm_weight_tol is checked, delta, inverse_nsweeps and cvm_maxm are not) and :122 (converged is True when nothing was swept); src/dmrgpy/pyitensor/resolvent.py:92 (the floor of the stop is infinite at Im z = 0); src/dmrgpy/mpscpp3/chain_session.h:3402 (v3 alone checks maxdim)

Expected: a broadening that is not positive raises, as submode="TASK" does on the same call (ValueError: delta must be positive), a sweep count of zero raises or at least is not reported as converged, and v3 and "python" raise the same exception for the same input. What happens on a 6-site chain, on both backends unless said: delta=-0.1 returns [-0.29227213, -0.02857553], minus the exact values, with converged=[True, True] and no warning; delta=0 returns zeros with converged=True (the stop divides the change by a floor of 1e-10 |a||b|/|Im z|, infinite here, so the first comparison passes); inverse_nsweeps=0 returns zeros with converged=True, because converged is defined as True when no sweep ran, a branch meant for a right-hand side of zero norm; cvm_maxm=0 returns the right spectrum on "python", where a bond limit of 0 does not bind, and raises ValueError on v3. cvm_weight_tol <= 0 does raise on both, so the check exists for one of the four keywords only. Why the tests pass: every test uses a positive delta, at least one sweep and a positive cvm_maxm.

Repro:

```bash
<scratch>/d22run.sh night <scratch>/hunt/resolvent/repro_cvmx_keywords.py
```

```python
"""submode="CVM_explicit" with a broadening or a sweep count it cannot use,
against the exact Lehmann sum at delta=0.1."""
import warnings, io, contextlib
import numpy as np
from dmrgpy import spinchain

def heis(version, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps = 40, 12
    return sc

es = np.array([0.5, 1.0])
sc = heis("python")
_, ref = sc.get_dynamical_correlator(mode="ED", submode="ED", name=(sc.Sz[2], sc.Sz[2]), es=es, delta=0.1)
print("exact at delta=0.1:", np.round(np.real(ref), 8))
for v in ("python", 3):
    for sub in ("CVM_explicit", "TASK"):
        for what, setup, delta in (("delta=0.1", {}, 0.1), ("delta=-0.1", {}, -0.1), ("delta=0", {}, 0.0),
                                   ("inverse_nsweeps=0", dict(inverse_nsweeps=0), 0.1), ("cvm_maxm=0", dict(cvm_maxm=0), 0.1)):
            if sub == "TASK" and setup: continue
            sc = heis(v)
            for k, val in setup.items(): setattr(sc, k, val)
            kw = dict(info=True) if sub == "CVM_explicit" else {}
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                try:
                    r = sc.get_dynamical_correlator(submode=sub, name=(sc.Sz[2], sc.Sz[2]), es=es, delta=delta, **kw)
                    res = "returns %s" % np.round(np.real(r[1]), 8)
                    if len(r) > 2: res += " converged=%s" % [bool(x) for x in r[2]["converged"]]
                except Exception as e:
                    res = "raises %s: %s" % (type(e).__name__, str(e)[:60])
            print("v=%-6s %-12s %-18s %s  warnings=%d" % (v, sub, what, res, len(wl)))
```

Observed:

```
exact at delta=0.1: [0.29227213 0.02857553]
v=python CVM_explicit delta=0.1          returns [0.29227213 0.02857553] converged=[True, True]  warnings=0
v=python CVM_explicit delta=-0.1         returns [-0.29227213 -0.02857553] converged=[True, True]  warnings=0
v=python CVM_explicit delta=0            returns [0. 0.] converged=[True, True]  warnings=0
v=python CVM_explicit inverse_nsweeps=0  returns [-0. -0.] converged=[True, True]  warnings=0
v=python CVM_explicit cvm_maxm=0         returns [0.29227213 0.02857553] converged=[True, True]  warnings=0
v=python TASK         delta=0.1          returns [0.29227213 0.02857553]  warnings=0
v=python TASK         delta=-0.1         raises ValueError: delta must be positive, got -0.1  warnings=0
v=python TASK         delta=0            raises ValueError: delta must be positive, got 0.0  warnings=0
v=3      CVM_explicit delta=0.1          returns [0.29227213 0.02857553] converged=[True, True]  warnings=0
v=3      CVM_explicit delta=-0.1         returns [-0.29227213 -0.02857553] converged=[True, True]  warnings=0
v=3      CVM_explicit delta=0            returns [-0. -0.] converged=[True, True]  warnings=0
v=3      CVM_explicit inverse_nsweeps=0  returns [-0. -0.] converged=[True, True]  warnings=0
v=3      CVM_explicit cvm_maxm=0         raises ValueError: Chain::resolvent_correlator: maxdim must be >= 1  warnings=0
v=3      TASK         delta=0.1          returns [0.29227213 0.02857553]  warnings=0
v=3      TASK         delta=-0.1         raises ValueError: delta must be positive, got -0.1  warnings=0
v=3      TASK         delta=0            raises ValueError: delta must be positive, got 0.0  warnings=0
```

**Reviewer (CONFIRMED, NARROWED)**: submode="CVM_explicit" on "python" and v3 (cvmexplicit.dynamical_correlator) checks cvm_weight_tol only. Two of the other three keywords give a defect, the third does not.

(1) inverse_nsweeps <= 0 returns exact zeros at a valid delta, with a clean certificate and no warning, on both backends and for an adjoint and a non-adjoint pair: 6-site Heisenberg chain, delta=0.1, C[Sz2,Sz2] = [-0., -0.] for an exact [0.29227213, 0.02857553], C[Sz2,Sz3] = [0., 0.] for an exact [-0.28931516, -0.02292147]; info gives converged=[True, True], sweeps=[0, 0], change=[0.0, 0.0], estimated_error=[0.0, 0.0]. The same holds for inverse_nsweeps=-3. Three lines of src/dmrgpy/cvmexplicit.py make it: line 107 to 109 turns "no sweep" into change=0.0 (max([]+[0.0])), line 120 to 122 sets converged=True when nothing was swept (a branch written for a right-hand side of zero norm), and _warn (line 154 to 155) skips a frequency with sweeps == 0. inverse_nsweeps=1 is handled correctly (converged False, warning naming inverse_nsweeps).

(2) cvm_maxm <= 0 is an input on which the two backends disagree: v3 raises ValueError (Chain::resolvent_correlator: maxdim must be >= 1, chain_session.h:3402), "python" runs. cvm_maxm=0 is "no cap" there (pyitensor/svd.py: maxdim if maxdim else None) and returns the exact [0.29227213, 0.02857553] with converged True; cvm_maxm=-1 runs at bond dimension 1 and returns [0.01571955, 0.10382047], the numbers of cvm_maxm=1, with the cvm_maxm warning.

(3) delta <= 0 is not validated on CVM_explicit, while TASK raises ValueError for delta <= 0 and KPM for delta < 0. This is only an inconsistency of the interface between submodes. The numbers returned are the house formula at the delta given, and they agree with the exact reference at that same delta (see struck sub-claims).

I ran the hunter's script verbatim on d22 against <d22-tree> (threads pinned to 1, dmrgpy imported from <d22-tree>/src). It reproduces line by line, except the sign of one zero (python delta=0 gave [-0. 0.]).

Then I attacked each sub-claim with my own probe (below).

Documented or intended: nothing in .claude/rules/dynamics.md, docs/known_issue_*.md, the Left open lists, docs/development.md 4.14 or the guide says that a sweep count of 0 or a bond dimension of 0 is accepted. The guide calls inverse_nsweeps "the largest number of sweeps". The sibling solver on v3 that reads a sweep count refuses the same value (chain_session.h:2368, "nsweeps, krylov and maxiter must be >= 1"), so a refusal is the house behaviour. The local tree (67238da2) differs from the audited 6541732e only in pyitensor/chain.py, pyitensor/mpsalgebra.py, tests and a record, none of them on this route.

Wrong probe: the sweep schedule is pinned (maxm=40, nsweeps=12), 6 sites, and the claims are about inputs that are refused or not, so no random start or tolerance enters. The inverse_nsweeps=0 result is an exact 0 and the certificate is exact (0.0, 0.0, True), on both backends.

Anchor: this is where the candidate fails in part. The "exact 0.2923" of the delta=-0.1 line is ED at delta=+0.1. ED at the delta of the call says: mode="ED", submode="ED", delta=-0.1 returns [-0.29227213, -0.02857553], and delta=0 returns [0., 0.]. The house formula C = sum_n M_n delta/(pi((w-D_n)^2+delta^2)) is odd in delta and is 0 at delta=0 off a pole. CVM_explicit, CVM (cg) and EX on both backends return the same numbers as ED there (EX: [-0.29195746, -0.02793595]). So CVM_explicit at delta <= 0 agrees with the exact reference, and converged=True is true of the number returned. The non-adjoint pair confirms it: CVM_explicit [0.28931516, 0.02292147] at delta=-0.1 equals ED at delta=-0.1.

Mechanism of the delta=0 line: the floor is 1e-10 |a||b|/max(|Im z|, 1e-300), about 1e289, finite, on both backends (resolvent.py:92, chain_session.h resolvent_solve). It is also not what makes the stop pass: at real z the monitored quantity Im G is identically 0, so the change is 0 with any floor, and for two solves z+ equals z-, so the difference is exactly 0.

What survives: inverse_nsweeps <= 0 (a silent 0 with a certificate that says converged, at a valid delta, against ED 0.29227213), and the v3 against "python" difference on cvm_maxm <= 0, which I extended to cvm_maxm=-1 ("python" runs at bond dimension 1, v3 raises). cvm_weight_tol=0 raises ValueError on both, as the hunter said.

Size: the size of the surviving defect is the full weight (0 returned for 0.2923), but only for a setting nobody would choose on purpose, default 10. LOW stands.

Why the tests pass: tests/test_direct_correction_vector.py uses inverse_nsweeps >= 1 (one test at 1), positive cvm_maxm and positive delta.

Struck by the reviewer:

- "delta=-0.1 returns minus the spectrum (-0.2923 for an exact 0.2923)" as a wrong number: the comparison is between two deltas. ED at delta=-0.1 returns [-0.29227213, -0.02857553], and CVM (cg) and EX return the same sign on both backends. CVM_explicit agrees with the exact reference at the delta of the call.
- "delta=0 returns zeros with converged=True" as a false certificate: ED at delta=0 returns [0., 0.] as well, the value of the house formula off a pole. The certificate is true of the number returned.
- The mechanism "the stop divides the change by a floor ... infinite here, so the first comparison passes": the floor is 1e-10 |a||b|/1e-300, finite, and the stop passes because Im G is identically 0 at real z, with any floor.
- "Expected: a broadening that is not positive raises, as TASK does" as the expected behaviour of this submode alone: ED, EX and CVM do not raise either, so the outlier is not CVM_explicit. It is an interface pick over all submodes.

**Suggested fix** (hunter): In cvmexplicit.dynamical_correlator, next to the check of cvm_weight_tol, raise ValueError for delta <= 0 (the wording of taskdmrg), for inverse_nsweeps < 1 and for a correction-vector bond dimension below 1, before the session is called, so both backends raise the same exception from one place. Make converged True without a sweep only when the record says the right-hand side has zero norm (bnorm or anorm equal to 0), not whenever sweeps == 0. No number of a valid call changes.

**Reviewer on the fix**: I agree with two of the three parts and disagree with the third.

Agree: in cvmexplicit.dynamical_correlator, next to the cvm_weight_tol check and before the session call, raise ValueError for inverse_nsweeps < 1 and for a correction-vector bond dimension < 1. This gives one exception from one place on both backends. Note that it removes "cvm_maxm=0 means no cap" on "python", which is only an accident of svd.py (maxdim if maxdim else None), so nothing documented is lost. Also agree to tie converged=True without a sweep to bnorm == 0 or anorm == 0; both backends return these two keys in the record (bindings.cc d["bnorm"], d["anorm"]; resolvent.py rec), so the fix needs no C++ change and no rebuild. With the inverse_nsweeps check in place the converged change is defence in depth, but it is the correct definition. For a zero right-hand side, change should stay 0.0 and not become None.

Disagree: do not add a delta <= 0 check in cvmexplicit alone. CVM_explicit at delta <= 0 agrees with mode="ED" submode="ED", with CVM (cg) and with EX, so a check there would make this submode the only resolvent route that differs from the exact reference, and it would not even cover all of submode="CVM_explicit": the applyinverse route of nonhermitian/dynamics.py (a sector, a compiled operator, julia_live, a non-Hermitian H) does not pass through cvmexplicit.dynamical_correlator. If the author wants a positive broadening everywhere, the check belongs in dynamics.get_dynamical_correlator (and the ED dispatcher), for every submode at once, and it is a change of public behaviour of mode="ED" (it returns today), so it needs an entry in docs/numerical_changes.md. This is a pick for the author, not part of this fix. With that change, "No number of a valid call changes" stays true.

Other defects the reviewer met:

- KPM at delta=0 (outside this lens, measured once, mechanism on v3 not read): kpmdmrg.check_kpm_arguments refuses only delta < 0 ("delta must be >= 0", kpmdmrg.py:128), so delta=0 goes on. On the 6-site Heisenberg chain with a field of the probe, es=[0.5, 1.0], maxm=40, nsweeps=12, v3 returns [0.10320891 0.10395463] with no warning, where the house formula at delta=0 is 0 off a pole (ED/ED returns [0. 0.]) and the delta=0.1 values are [0.29227213, 0.02857553]. "python" raises OverflowError: cannot convert float infinity to integer after a numpy "divide by zero encountered in scalar divide" warning (algebra/kpm.py polynomials_for_broadening, half_width/(2*delta)). So the same call gives a number on v3 and a non-ValueError exception on "python". Probe lines: "v=3 KPM delta=0 returns [0.10320891 0.10395463] warnings=0" and "v=python KPM delta=0 raises OverflowError". A check delta > 0 in check_kpm_arguments would close both; one run only, so it needs a hunter.
- Validation of delta is not uniform over the submodes of get_dynamical_correlator (interface, a pick for the author): TASK raises ValueError for delta <= 0, KPM raises for delta < 0 only, and mode="ED" submode="ED", EX, CVM (cg) and CVM_explicit evaluate the formula, which is odd in delta, and return minus the spectrum at delta=-0.1 ([-0.29227213, -0.02857553] on ED, CVM, CVM_explicit; [-0.29195746, -0.02793595] on EX) and zeros at delta=0, with no warning. No number is wrong against the formula, but a sign typo in delta gives a negative spectrum silently on four routes and an exception on two. One check in dynamics.get_dynamical_correlator would make it uniform.

## Left open, and new leads

What the fixes left open, by cluster.

- `resolvent`: the continuation of `CVMimag` is out of reach on 10 sites at delta=0.05 (0.7 of the peak off on `"python"`, 6.6 to 7.1 on v3, inputs converged to 1e-12), which its certificate now warns about; the lever is the height of its grid, 40 delta, an author's pick. Delta <= 0 on ED, EX, ROOTN, TD and TDZ is left as it was. `kpm_extrapolate_mode` has no value check. `cvm._UNCONVERGED_WARNED` keys on `id(self)`. The `julia_live` side of the new routes was not run.
- `mpssum`: `esrtk/spectrum.py::_sum_sigma` uses the rounding estimate per pair without the factor sqrt(L), so its dsigma is likely understated at large L (not measured); the exact sum of `"python"` rounds worse than v3's (31 against 18 eps at L=100, mechanism unknown); v3 has no `"densitymatrix"` sum and `"python"` no `"pairwise"` one; the cost of the fallback at 16 states of bond 128 was not measured.
- `edstate`: `mpsalgebra.applyoperator` keeps a `**kwargs` sink; `sc.vev(h, wf=ed_state)` on a DMRG chain raises `AttributeError` (the dispatch follows the chain's mode, not the state's); `thermal_vev_ex` accepts a `mode=` it does not use; an ED request for more states than the sector holds is cut silently where DMRG raises; the MPS header of `save_state` records the chain's sector.
- `misc`: `get_charge_gap` has no row in the capability table; v3 refuses `ctmode="full"` on native sites in an S^z sector where `"python"` answers; an MPO-set H on `"python"` still raises `NotImplementedError`.
- `metts`: with a pair term a boson chain refuses every collapse basis, since every Hermitian boson name is diagonal; a quadrature name (A + A^dag) on the boson sites of the three backends would let METTS mix the parity, an author's pick. `SpinBoson_Chain` with ("Sz",) is not checked; the cost of the witness on large fermion chains was not measured.
- `gaussian`: the circuit error is not returned as a certificate; a basis object stays bound to the chain that built it (storing no chain in `GaussianBasis` is the cleaner design); the cost of the rotated Kondo cloud at L=40 was not measured.

- `nh`: the best-of-ntries order inside `nhdmrg()` still uses the certificate (neither number orders stalled attempts); `groundstate.warn_unconverged` still prints on reuse; `"python"` `get_excited(n=2)` at 10 sites, Nf=3 refuses (the Arnoldi route finds no state of the sector); at 12 sites, Nf=5, a conjugate-pair sector level stalls in 2 of 3 draws on `"python"` as on v3 (warned); EX at a cut inside an exactly degenerate level returns the least-norm projector without a warning; on the Hatano-Nelson chain EX raises at kappa above 1e12, as before.

Found during the fix pass, outside the clusters.

- FIXED in `719a4d3f`: on v3 a sector that fixes Nf alone kept the S^z of its start when H conserves S^z, since the start was a sum of permutations of one product state; a native Hubbard chain at Nf=3 in a field returned -1.42009 for the exact -2.22009 in one draw of three. The start now spans the charges the sector leaves free, on v3 and `"python"` (`tests/test_sector_conservation.py::test_a_sector_that_fixes_only_nf_reaches_every_sz`).
- FIXED in `fd516e9c`: an excited sector solve of `"python"` could stop in a neighbouring sector at the last states of a nearly full sector, which the grading of the bond bases (`436313c7`) exposed in the SECTOR spectral function of S^x; it is retried from new in-sector starts.
- Flaky under test order, not diagnosed: `tests/test_audit_2026_12_06_misc.py::test_full_four_point_tensor_on_native_spinful_python` and `tests/test_audit_2026_09_25b_cvm.py::test_cvm_resolves_a_line_at_full_bond_dimension[python]` each failed once inside a long batch and pass alone and in their own files.
- The baseline full suite of `6541732e` on the cluster failed in 9 tests. Four compare file paths and failed because the job copied the tree per task; one is the NRG head that `216a6598` seeds; three (a Gaussian-basis gauge, the order of a conjugate pair of the JAX block Davidson, an ARPACK convergence) pass on the workstation and depend on the BLAS and the JAX plugins of the cluster.
- FIXED in `fa67ebfd`: `tensor_to_array` of `bindings.cc` copied element by element, about 40% of the new v3 sweep of static profiles at 100 sites; it reads dense storage in one strided pass (0.157 s to 0.002 s for the arrays of a 100-site state, the same arrays to the bit).
- FIXED: the real-arithmetic solve of `eb2078dd` hands TASK a real `"python"` state, for which `taskdmrg.real_gauge_state` returned the complex MPO of H, so the tangent space was complex again (`tests/test_kondo_speedups_task.py`).
- `tests/test_kondo_speedups_task.py::test_a_real_export_gives_the_real_form_and_the_same_curve` fails with the OpenBLAS of d22, where the old complex products of its reference give exact zeros, and passes with MKL; the test reads rounding, not a defect.


## The hunters' leads, not reviewed


### `nh-eigensolver`

- eigenvalue_degeneracy (degeneracy.py:64-65) hardcodes verbose=1, so every non-Hermitian get_gs_degeneracy() on DMRG prints one 'ShiftInv IRAM iter' line per restart; measured in the probes, 1 to 5 of its deflated searches per call end at maxiter=20 with nconv 0 and an error of 0.05 to 0.5, and the state is used in the count with no warning. The stop test of mpsiram_shift_invert measures ||H x - theta x|| on a deflated vector, which is a Schur vector of a non-normal H and cannot converge; not isolated as a cost.
- gs_degeneracy(mode='DMRG') never resolves the mode through get_mode, and its non-Hermitian DMRG branch takes emode= while the documented keyword of the other branches is dmode= (dmode='complex' would be a TypeError there). Read only, not run.
- gs_energy_generalized() of a non-Hermitian H on 'python' in a conserved sector goes through pyitensor Chain.nhdmrg_generalized, which has no charge penalty either (chain.py:1089-1114). Same mechanism as candidate 1; not run.
- block_davidson_pairs reports kappa of 1.2 to 1.66 for the copies of the degenerate triplet of a Hermitian Heisenberg chain (8 sites, ED vectors, measured: kappa [1. 1.663 1.411 1.319]), where the condition number of the level is 1: the copies inside a group are not orthogonalized, so kappa and kappa_r of a degenerate level depend on the basis the pencil returns. The docstring only promises kappa on non-degenerate levels.
- blockdavidson._at_maxm returns True on v3 for any maxm below the largest bond of the Hilbert space (v3 has no link query), so a level that fails three measurements for another reason would be locked and blamed on maxm on v3; the test that guards this (test_budget_without_truncation_is_not_blamed_on_maxm) runs on 'python'. Not run.
- nhdmrg._certificate is the residual times sqrt(kappa): at 8 sites on the Hatano-Nelson chain ('python', seed 0) a pair with residuals per unit norm of 5.7e-6 and 3.2e-6 reads 5.9e-4, fails the 1e-4 tolerance, and triggers the five NH-DMRG tries. Its energy is 1.1e-3 off, so the refusal is right there; whether the certificate should be per unit norm with kappa reported apart is a design question for the author (measured in the repro of candidate 3).
- blockdavidson._tie_grow sets cut only from the Ritz tie window (line 189-190), while the growth also uses the residual window: a tied set that continues past the cap through the residual window alone gives no 'cut' warning. Read only, not run.
- edtk/dynamics.py passes wf0= to its own signature and submode='EX' never reads it (dcex takes self.get_gs()), on the Hermitian and the non-Hermitian route. Read only, not run; it belongs to the dynamics lens.

### `resolvent`

- taskdmrg.get_poles documents its key "scale" as operator_scale(A, B), but the name is reassigned at taskdmrg.py:622 to the sum-rule scale max(|<AB>|, |elastic| + sum|w|) before the dict is built (line 642). Measured on (C4, C5) of a 10-site fermion chain: p["scale"] = 2.9e-3 and 2.4e-4 where operator_scale is 1.0, so the floor WEIGHT_FLOOR*p["scale"] of loose_poles (taskdmrg.py:697, zaverage.py:368-384) is 2.9e-15 instead of the documented 1e-12 and scales with the weights it is meant to bound. I could not build a case where this changes a warning, so it is a lead: <scratch>/hunt/resolvent/repro_task_scale.py.
- The certificate of CVM_explicit does not read solves_at_cap. On a non-Hermitian chain (8 sites, 0.3i Sz0, delta=0.05) 96 to 100 local GMRES solves ended at their cap at two frequencies, the result was 13% to 63% off the dense solve, and the one warning named inverse_nsweeps although more sweeps is not the cure there (the contour passes inside the spectrum). The points were flagged converged=False, so nothing was silent; the advice of the warning is what is off (probe p5.py in the same folder).
- cvm._cvm_sweep_params sets the session's maxm and mpomaxm to cvm_maxm on v2, v3 and "python" and never restores them (only the julia_live branch has a finally). After a CVM call with cvm_maxm below maxm, StaticOperator*MPS and MPS sums, which do not reset the sweep parameters, would truncate at cvm_maxm. Read only, not run; the code predates the window, and with the new default cvm_maxm=None it is harmless.
- cvm._warn_if_unconverged (cvm.py:566-574) still tells the caller to set cvm_solver='variational' as the cure for a truncated correction vector, and ysr.bath_task_guard recommends it as the reference in three messages, while the rule file since 2026-12-02 says the variational route is a slow lower bound and CVM_explicit is the working route. Read only.
- The variational route runs a fixed cvm_nsweeps=6 with no test of the change of W between the last sweeps; its "converged" reads only the local cap and the truncation loss. I found no case where this hides an error at sizes ED can check (at full bond dimension one sweep is exact), so it needs a 14 to 16 site case against CVM_explicit.
- get_kondo_spectrum(submode="TASK") builds its spectrum through session_spectrum and is not covered by the pole check of 1d26b186, which reads only dynamical_correlator, get_stm_spectrum and the zaverage routes. Read only; it may be by design, since that route has its own residual warning.
- KNOWN_UNSTABLE[("dynamical.cvm_explicit", 3)] in tests/test_capability_conformance.py still describes BiCGSTAB divergences measured on 2026-12-01, one day before CVM_explicit on v3 became the direct solve, so the entry probably describes code that no longer runs on that cell. Not measured. Settled on 2026-12-10: the cell takes the direct sweeps with no applyinverse call, it passed 2000 runs in one process locally, 1000 on Triton and 60 separate pytest processes on Triton, 1e-9 off ED every time, and the entry was removed.
- CVM_explicit starts every frequency cold from B|GS>. The variational route warm-starts from the previous frequency. Whether a warm start cuts the Lanczos products of the direct solve on a fine frequency grid was not measured.
- Many_Body_Chain.get_dynamical_correlator_MB passes name= through without str2MO, so submode="CVM_explicit" with a string name reaches name[0], name[1] as characters and then warns that the operators are not symbolic before failing on A.get_dagger(). Read only, a crash with a misleading warning.

### `gaussian`

- Not run: vev(op, wf=<ED Fermionic_State>) without mode="ED" goes to vev.vev on the DMRG path (manybodychain.py:1009-1019), which does not look at the state's type. I expect a crash rather than a silent number, but did not check.
- Not measured: CVM_explicit (cvmexplicit.py:84), the TD routes (timedependent.py:201-226), METTS (mettsvev.py:362, mettsdynamicalcorrelator.py:180) and nrgmps (nrgmps.py:706) all send self.hamiltonian.to_terms() with explicit strings. A long-range Gaussian-basis Hamiltonian therefore pays the slow svdMPO build that d7845032 removed for the ground state (90 s at 128 orbitals per that commit). Possible performance finding.
- Not run: nrgmps._layout accepts any chain with fc.impurity and exactly one fc.channels list in order. If it were given a Gaussian-basis chain, the NRG tail would read rotated orbitals as Wilson sites. It is probably blocked by the ysr-chain requirement or the identity-tail check, but I did not confirm.
- Not run: nothing other than set_hamiltonian clears gaussian_basis/site_hamiltonian, for example writing fc.hamiltonian directly or a set_hamiltonian_mpo route. After such a change get_kondo_screening would still rotate with a stale basis.

### `mps-sum-esr`

- MPSSum: an all-zero coefficient vector makes norm2() warn 'lose about inf of the result' and contract the zero state, because den=0 gives rel=inf (measured on ED: value 0.0 is right, warning and contraction are spurious; zero_scale.py in the scratch folder).
- CLIK growth bound: with traceless=True, sector_charge set and random starts, deflate becomes the sector identity, so bound = (1/2) ln D_q, while the real-branch start psi_p is a random MPS over every sector, for which the channel bound is (1/2) ln D_full; a legitimate step could be rejected (by reading only, not run; the repo docstring requires a space containing both starts).
- CLIK: after a 'redo' the step count doubles and the new log-norm 'again' is accepted within 10% of the first, but is not checked against growth_bound again, so it can pass the (1/2) ln D bound by up to 10% of lognorm (by reading).
- MPSBasis.pair_traces() does not refuse a conserved sector (only _traces_ok checks it), so a caller who builds the traces explicitly on a sector chain reads one-site operators off QN or graded site arrays (by reading, not run).
- MPSBasis does not check that its states belong to `chain`; on v3 an overlap of MPS from two sessions (different site Index ids) may abort the process rather than raise (by reading, not run).
- pyitensor's gesvd fallback (thin_svd) covers svd.py and cbe.py only; task.py (lines 315, 373, 379, 1069-1071), vumps.py:559, vumps_ms.py:791 and idmrg.py:3269 still call linalg.svd directly, so a gesdd non-convergence there still raises (a crash path, not a wrong number).
- ESR DMRG Krylov route: window lines that copy each other (53 line finals for 4 populated states at T=0.1 K on 8 spins) are never deduplicated, since _drop_copies only tests partners; measured harmless there (7.2e-8 of the peak against ED), but the basis carries the copies into the S eigen-cut.

### `session-state`

- The 2-sweep false warning, with numbers (p4): at nsweeps=2 with the default bond ramp, sweep 1 runs at the ramp's starting maxdim of 10, so dE compares a truncated sweep with a full one. 8 of 8 runs (spin and fermion chains, v3 and 'python', in and out of a sector) warned 'did not converge' with dE 1.4e-5 to 9.3e-4, although the sector energies matched ED to 5e-12. A lead only, since two sweeps cannot certify a hard chain. The check could compare only sweeps at the final maxdim.
- Not executed, documented: an ED state saved with wf.save() has no site list, so its file loads on any chain of the same dimension (a 6-spin file on Fermionic_Chain(6)). statefile.save_state's docstring states this.
- Not executed, Kondo lens: ysrtk/subgapscan.py _adaptive_solve runs its warm blocks under seed_solve and returns es[-1] when it reaches the nsweeps cap without meeting warm_tol. Nothing solves after the seed there, so the sweep check never judges that final state, and no warning names the cap.
- Not executed: best_gs (get_gs(best=True)) ends with set_initial_wf(wf0), so the kept state's gs_certificate becomes None and its unconverged mark is dropped. If the best of n solves was unconverged, reuse is silent.
- Not executed: set_hamiltonian(restart=False) does not reset gs_certificate (restart() does), so the certificate of the old H stays readable until the next solve.
- Not executed, read only: buildinfo.SOURCE_GLOBS hashes bindings.cc, *.h, extra/*.h and TDVP/*.h but not Makefile or build_config.mk, so a change of compile flags or BLAS does not mark the extension stale.
- Not examined: whether ExperimentalWarning fires once per process when the first call ran under an internal warnings filter (the _warned mark is set even when the warning was suppressed), and whether the stale-load warning fires on a stale .so.

### `nov21-fixes`

- Read, not run: ysrtk/subgapscan.py:263-290 _adaptive_solve (nsweeps_warm="auto") wraps every block in seed_solve (since ec1f9a90), so the sweep check is muted. When the budget nsweeps runs out before |E_k - E_{k-1}| < warm_tol |Delta|, it returns es[-1] with no warning of its own, and _gs_sweeps_unconverged stays None, so warn_unconverged() is silent on reuse too. The fixed-nsweeps_warm path on the same budget is checked and warns. This breaks the 'each method checks its convergence and warns' principle on the opt-in mode. Its docstring already names cold_every as the check on long chains.
- Read, not run: nrgmps.head_state:124/138 picks the lowest sector with an absolute floor, e < best - 1e-12*max(1.0,|e|). Below |E| = 1 (a band D well below 1 in the caller's units) it is an absolute 1e-12 tie window, unlike the D-relative rules of finding 22. It matters only for sectors that are degenerate to about 1e-12 D.
- Read, not run, overlaps the TASK-pole lens: ysrtk/zaverage.py _pole_width computes omega0 from _default_omega0 over the poles of each single correlator (stm_poles calls width_of(w) per correlator), while broaden_poles caps omega0 by the smallest continuum xi over all poles of the twist. So the width the loose-pole check reads can differ from the width of the curve at a gap. Its fallback without t_last is an absolute 1.0.
- Read only, not a finding: algebra/algebra.py ground_state() above maxsize applies np.sort to the eigsh eigenvalues without reordering eigvec. It is harmless while ARPACK returns 'SA' values ascending. This is old code outside the lens.

### `backend-parity`

- On "python", the native spinful 3-site Hubbard chain at nsweeps=30 keeps Sz-forbidden four-point elements (<Cdag_4 C_4 Cdag_4 C_5>, exactly 0 on ED) at 3e-8 to 4e-8 over two seeds, against 2e-10 on v3, with the energy exact to 1e-14 on both. The sweep check sees only the energy and stays silent. Executed (p14), not claimed as a defect.
- timedependent.evolve_and_measure(sc, ...) with no mode= does not resolve the chain's mode (no get_mode call), so a chain pinned to sc.mode="ED", or a v3 chain under 3 sites, takes the DMRG branch and hands an ED State to the session. By reading only; it is likely a crash ('State' has no cpp_handle) rather than a silent number.
- The ED get_dynamical_correlator accepts wf0= (edtk/dynamics.py:15, normalized there), while the DMRG route has no such keyword and raises TypeError from check_kpm_arguments. By reading only.
- Thermal_Spin_Chain.set_hamiltonian stores (h+h^dagger)/2 with no warning, so a non-Hermitian H is silently replaced by its Hermitian part. By reading only, and it is thermal ground.
- degeneracy.gs_degeneracy_simple counts exp(-((E_i-E_0)^2/delta)^2), an energy window of sqrt(delta)=0.1 at the default. The guide documents this, so it is not a finding. Executed: a 6-site chain gives 1.99 on all three backends (p1).

## Ruled out by the hunters


### `nh-eigensolver`

- The Arnoldi route behind get_excited_states(n=2..4) of a non-Hermitian H returns the ED levels as a set on 'python' and v3, two seeds each: sectors Nf=2 and Nf=3 at 6 sites, the full space at 4 sites where ncv equals the dimension 16, H+50 and 1e-3*H at 6 sites; largest distance to ED 6.8e-13, largest residual 4.4e-13, no warning.
- The 'python' sector constraint of the Arnoldi route uses the right units: PT chain at Sz=4 (2*Sz units) and the fermion chain at Nf=2, get_excited(n=2)[0] equals the ED level of the sector to 1e-15 on 'python' and v3.
- The default non-Hermitian gs_energy() (imaginary time, then the certificate) on v3 and 'python' at 8 sites is within 4e-8 of an ED level of smallest real part in 24 runs: the non-reciprocal chain, 1e-3*H, H+1e3, V=30, gamma=30 (levels at Im = 120), and an Ising chain with J=4 and a complex field whose two lowest levels are 2.7e-4 apart; certificate 2.7e-6 or less.
- On a well-conditioned non-reciprocal Hatano-Nelson chain (t_r/t_l = 0.3) gs_energy() agrees with the Hermitian twin to 5e-15 at 8 sites and 6.8e-7 at 10 sites, six runs each, so the twin is a valid exact reference and the failure of candidate 3 is tied to the conditioning.
- submode='EX' on ED for a non-Hermitian H is the exact sum over the kept levels wherever the cut is between distinct levels: 2e-11 or less against the Lehmann sum with the dual basis inv(VR) on the non-reciprocal chain (nex 2, 4, 20, 26, 40, 64) and the PT chain (nex 2 to 6, 20, 40, 64, two operator pairs), and 1.8e-14 at 11 sites (dimension 2048, the ARPACK branch) with nex=20. My first reference, the left vectors of scipy eig, was wrong inside degenerate levels (1.8e-2 off) and was replaced.
- block_davidson on ED vectors takes a Hermitian H: the 8-site Heisenberg chain returns the singlet and the three copies of the triplet for nwant=2 and 3 (1.6e-14 from dense eig), also for 1e-4*H and H+1e4 (1.2e-10 at |E| = 1e4), in a sector (Nf=2, 9e-15) and for 1e3*H (1.75e-5 absolute, 6e-9 of |E|, inside the tolerance relative to |E - e_id|); block_davidson_pairs gives the same levels with certificates of 1.7e-8 or less.
- A wrong left pairing in the ED EX correlator does not pass silently: in every case where _true_left_states lacks a partner (17 basis sizes tried on two chains) the overlap is zero and pair_left_right raises; no nex returned a spectrum off the exact sum over the kept levels.

### `resolvent`

- CVM_explicit at a bond dimension that holds the vector agrees with the ED resolvent on v3 and "python": 18 cases per backend (adjoint and general pairs, S+ and S-, a sum of a one-site and a two-site operator, an operator scaled by 1e-5, H in units of 1e-3 and 1e-6, S=1, delta=0.01, complex-hopping fermions with (C0,Cdag2), (Cdag3,C1), (N1,N4)), largest relative error 1.3e-10 on "python" and 1.8e-11 on v3 (p1.py).
- A small broadening does not break the Lanczos local solves: 8-site Heisenberg chain at delta = 1e-2, 1e-3, 1e-4, on a pole, 2 delta beside it and between poles, relative error at most 3.3e-11 with no solve at the cap; 10 sites with random fields in x and z at delta=1e-3 on v3, 3.5e-9 (p2.py, p3.py).
- The certificate of CVM_explicit holds under truncation on v3: 12 sites, two models (random fields, J1-J2), cvm_maxm 8, 12, 16, 24, 16 frequencies each against a full diagonalization, zero points with converged=True and a relative error above twice cvm_weight_tol, and every uncertified call warned (p8.py). Not repeated on "python".
- A non-Hermitian H: each resolvent element from the session agrees with a dense solve to 3e-8 at 17 of 18 (z, frequency) pairs on both backends, and the one that does not (the contour inside the spectrum) is flagged and warned (p4.py, p5.py). My first reference for this case was wrong (a conjugate missing in the Lehmann weights), not the code.
- CVM_explicit on an injected state: with the first excited state set by set_gs, gs_energy() returns its energy and the spectrum agrees with the ED sum over transitions from that state to 3.0e-9 ("python") and 1.2e-11 (v3), negative frequencies included (p7.py).
- The variational route at full bond dimension agrees with ED to 6e-14 ("python") and 4e-12 (v3) on a Heisenberg chain, on the same chain in units of 1e-4, and on complex-hopping fermions, with converged=True everywhere, so the operator set and its thresholds are scale covariant (p9.py).
- The default TASK pole check (one variance per line) and the check over every pole give the same warning decision on 9 cases of a truncated 10-site chain (maxm 6, 10, 16 at delta 0.05, 0.2, 0.5), and the cases without a warning are at most 1.9e-2 of the peak off ED with a largest spread of 0.82 delta, inside the documented margin; the single-linkage clustering of lines did not hide a loose pole there (p6.py).
- The left-state bra of the non-Hermitian correlators (CVM and CVM_explicit take the conjugate of the right ground state) is a recorded open point of docs/nh_eigensolver_plan.md, not a new finding.
- cvm_maxm=None is read through correction_vector_maxm by every consumer (cvm.py, cvmexplicit.py, mpsjulialive/ddmrg.py); no reader takes int(self.cvm_maxm) any more (grep).

### `gaussian`

- Native v3 Jordan-Wigner strings (d7845032), forced with NATIVE_STRING_FACTORS=-1 on a 7-site chain with C-first complex long-range hoppings, same-site C[i]*Cdag[i] terms and an interaction, and on its Gaussian-basis rotation, which has 7 same-site C*Cdag terms: v3 matches ED to 1e-14 in the energy and to 1e-12 in C*Cdag expectation values (p3_native.py).
- Spinful BdG Gaussian state with a complex hopping, a Zeeman term (2n x 2n h) and a complex symmetric singlet pairing, given as n x n or as 2n x 2n antisymmetric: the energy equals the ED many-body ground-state energy to 3.6e-15 on ED, python and v3 (p4_bdg.py).
- bdg_correlation_matrix, the BdG Hamiltonian convention, the ED Slater construction (phi = conj(u)), original_correlation_matrix (V^dag cm V) and the rotate_terms coefficient maps (V for C, conj(V) for Cdag) all check out by hand derivation and agree with the existing complex-hopping tests.
- get_kondo_screening on a Gaussian-basis chain agrees exactly with the site basis (M_n identical in p1 and p1b), so the rotation path it uses is correct.

### `mps-sum-esr`

- ESR line finals that are copies of low states: on 8 spins at T=0.1 K (v3), 4 of 53 line finals have span weight 1.0 on low states. Default curve 7.17e-8 of the peak off ED; with those copies dropped 1.45e-7. Keeping them does no harm (line_copies.py).
- ESR _sigma_fallback substitution: on v3, 8 spins, maxm 12 and 16, seeds 1 and 2, the substituted sigma of the contracted state is 0.85 to 1.12 of the pair sigma and within dsigma. The exceptions are states whose pair sigma sits at the rounding floor (about 1e-6 GHz), which is what the fallback exists for (sigma_fallback.py). maxm 6 and 8 raise 'degenerate', as the existing tests expect.
- MPSSum ROUNDOFF estimate at L=16, chi 32 and 64, eps 1e-3 to 1e-5, 3 seeds: error/estimate at most 0.973 on python and 0.423 on v3, so it holds there (it fails at L=20, see the candidates).
- Spurious fallback for an operator that vanishes on the span: S+_0 on Sz-conserving ED states gives matrix elements of about 4e-18, not exact zeros, so w > 0, rel = 1.6e-15 and there is no fallback (zero_scale.py).
- Index conventions of the pair traces: task.mpo_arrays and v3's mpo_site_arrays are both (left, bra, ket, right) and mps_site_arrays is (left, site, right), consistent with site_traces' G[s,t] (bra, ket) and PairTraces.matrix's lower triangle G.T.conj() (by reading; test_pair_traces_match_amb also covers S+ and Sy against aMb).
- local_operator with a fermion one-site operator: to_terms puts the Jordan-Wigner string as explicit F factors on other sites, so a parity-odd C_k with k>0 has several sites and returns None (aMb route); no traced-out F (by reading).
- local_operator and the unit-scale MPO build: to_mpo_unit divides the scale back exactly, so the partial trace reads the true operator (by reading of mo_terms.h).
- _sum_sigma formula: var = c^H G2 c/n2 - mu^2 with h_a = (H - e0)|b_a> and X = Hb - e0 S is algebraically <(H-e0)^2> - <H-e0>^2 (by reading).
- CLIK growth bound: identity_mps is unnormalized, so <<1|1>> = D and the bound is (1/2) ln D as derived; the cumulative check max(lognorm, total+lognorm) is the right form (by reading).
- warn_sweep_residual: pyitensor's linear_solve returns the start only when history[0] <= tol, else the iterate of smallest residual among the sweeps, which matches the reported min(history[1:]) (by reading of implicit.py).

### `session-state`

- Sector state round trip, spinless fermions (p1): Fermionic_Chain(6), Nf=3, random hoppings plus interactions, solved in the sector on v3 and 'python', saved, loaded on a dense chain of each backend. <H> and all 36 <Cdag_i C_j> match ED in the sector to 9.4e-13 on all 4 write/read pairs.
- Sector state round trip, native spinful (p1b): Spinful_Fermionic_Chain_Native(3) in (Nf=3, Sz=1) and (Nf=2). All 4 write/read pairs match ED in the sector to 1.5e-12.
- MPS saved after the chain's sector changed or was cleared (p6): the data comes back right on every v3/'python' write/read pair (<H> = -1.5931124464, <Sz_tot> = +1.0000 against ED). Only the unread MPS header sector is wrong, as noted in candidate 1.
- Sweep check on ordinary solves (p4): silent at nsweeps=4 and 20 (dE/scale at most 3.8e-15) on Heisenberg and spinless-fermion chains of 10 sites, in and out of a sector, on v3 and 'python', and firing at nsweeps=2. In the sector=False fermion rows the energy sits 0.199 below the Nf=5 ED value because the global ground state lies in another Nf. That is expected.
- By reading: v3's sweep record is divided by hscale_up_ (chain_session.h:799), and 'python' scales its MPO back in to_mpo, so dE and the scale are in the same units on both backends.
- By reading: the ED vev raises TypeError on an MPS wf (edchain.py:264), so an MPS loaded on a chain that falls back to ED is not measured silently as the ground state.
- By reading: wf.cpp_handle is the MPS object itself and not a per-session integer id, so chainB.save_state(wfA) cannot export another session's MPS under a shared handle.
- By grep: no subclass of MultiOperator exists in src/dmrgpy, so the exact type check type(name)==MultiOperator in EDchain.get_operator (74950443) cannot refuse a valid operator.

### `nov21-fixes`

- Thermal_Spin_Chain.get_gs() does not trip the new GS sweep check (ec1f9a90) from its internal band_edges and singlet solves: 4-site Heisenberg in a field at T=0.5, on 'python' and v3, at nsweeps 15 (the default) and 4, gives 0 warnings and the same E = -1.1520322378793 on all four (thermal_warn.py).
- The METTS guard's random-witness test of [H,Q]=0, the route taken when the canonical form cannot prove it (C.is_zero() False for XX chain with Sz_tot), does not lose a conserved Sz_tot to truncation: ('Sz',) is refused on 'python' and v3 at n=4, 12, 20 and maxm=8 and 30 (metts_witness.py).
- The S=1/2 parity branch of finding 7 works on both callers and backends: the XXZ chain at Delta=0.5 with ('Sx',) is refused by metts_vev and metts_dynamical_correlator on 'python' and v3 (metts_guard_cases.py control rows).
- The default METTS basis ('Sz','Sx') on the spin-1 E-anisotropy chain samples both parity sectors: <P> = -0.14 +- 0.13 against an exact 0.2255 (metts_spin1.py control row), so the defect is confined to single-name or commuting bases.

### `backend-parity`

- p1 broad parity, 28 calls on a 6-site XXZ chain, a 6-site spinless chain with pairing, a 3-site interleaved Spinful_Fermionic_Chain and a 4-site native chain. Site, pair and mutual entropy, magnetization, gs_degeneracy, bandwidth, lowest_eigenvalue, trace, excited_vev, density and its fluctuation, pairing, get_correlator_spinless (i>j included), correlation eigenvalues and entropy, charge gap, onsite pairing: v3 and "python" agree with ED to at most 6.0e-9. reduced_dm_projective raises NotImplementedError alike on all three for the native chain.
- p4 four-point tensor, every ctmode (None, explicit, full, sweep, fold, batched), on spinless (complex hopping plus pairing), interleaved spinful and native chains, v3 and "python" against ED vev of each element: at most 6e-13, 1.2e-8 and 1.4e-7 (state convergence). Only the native "full" cell on "python" fails (candidate 4).
- p5 get_excited(n=4) at the chain defaults (maxm=30, nsweeps=15) on a 14-site Heisenberg chain: v3 and "python" are exact to 1e-7 against ED. v3 emits the excited-state fluctuation warning on its extra state 4.
- p6 purified thermal energy (Thermal_Spin_Chain, 4 sites) at T=0.04 and T=0.3 on ED, v3 and "python" against the exact Boltzmann sum: 1.9e-11 and 6.0e-8 on all three.
- p7 conserved sectors (Sz=2 on an 8-site XXZ chain, Nf=3 on a 7-site complex-hopping chain): gs_energy, get_excited(n=4), get_gap, <SzSz>, density and the correlation matrix agree with sector ED to 4.3e-10 or better. Every non-conserving operator (Sx, C, C*C, Cdag applied) raises ValueError on all three backends. An empty sector (Sz=1 on 8 sites) raises ValueError on all three.
- p10 Mixed_Spin_Fermion_Chain ['F','1/2','F','1','F'], with hoppings and pairing whose strings cross spin sites: energy, long-range hopping and pair vevs, spin correlators, the correlation matrix by every dmmode and Nambu, and the norm of Cdag applied all agree with ED to at most 4.8e-10. dmmode="full" with foreign operators raises ValueError alike.
- p11 gs_energy(maxde=1e-4) from maxm=4 on a 12-site chain gives the same E-Eex (5.92e-8) and fluctuation per site (3.52e-5) on v3 and "python" over two seeds. reconverge=True after one sweep reaches 4.0e-12 on both.
- p12/f3 clean rows: get_excited(n=3,method='typo') and the typo keywords to get_excited, get_gap, gs_energy, get_gs_degeneracy, get_correlation_matrix, exponential and evolve_imaginary_time raise TypeError or ValueError alike on v3 and "python". random_state is unit norm, and participation entropy, trace and get_gs_manifold agree on all three.
- p13 native spinful 3-site chain: energy within 1e-13 of ED and density within 2e-10 at nsweeps 12 and 30 on both backends, and the sweep certificate converged with no warning, so the defaults converge there.
- p2/p3 vev(op, wf=x) of v3 and "python" match the dense <x|op|x>/<x|x> to 1e-6 (the 6-digit print) for x = Sx_1|gs>; only ED departs (candidate 1).
