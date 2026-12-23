# Audit, 2026-12-23: hole hunts over the whole code

This audit ran in the night of 2026-12-22 to 23. Hunts 1 to 4 read
commit `675ea457` from a frozen copy with its compiled v3 extension, and
together they cover the whole Python layer and the v3 session. Hunt 5
read `a4eec895` together with the fixes of the night that were tested
and not yet committed, and looked for what those fixes broke. Every lens
had one hunter, who read the code and wrote at most five candidate
claims, each with one repro script that ends in a verdict against a
bound fixed before the run. The agents read and wrote only. The lead ran
every script, so a claim is a finding here only when a run stands behind
it.

Every group of fixes had an author, and a second agent, called the
reader below, who read the fix without having written it. The lead ran
the tests and the scripts of the readers. The full suite was not run,
and the tests of the touched files pass on the committed trees. This
file is the evidence and not a task list. Each finding keeps its repro
and has a **Status** line, and the outputs are the ones that ran. A line
`VERDICT: BUG` means that the claim passed its bound, also for an
optimization, where it means that the gain is real. A line `VERDICT: OK`
means that it did not. Four findings of hunts 1 and 2 carry
`VERDICT: OK` (5, 16, 36 and 47): their bound was not met, but the table
of the run shows the defect or the gain, and the text says why they were
kept.

## The lenses

| Hunt | Lens | Brief |
|---|---|---|
| 1 | `nrgspectra` | spin, charge, pair, cross and orbital spectra of the NRG: prefactors, detailed balance, sum rules, T = 0 against T > 0 |
| 1 | `nrgcore` | the NRG engine: step, truncation, full density matrix, broadening, disk store, several baths, speed |
| 1 | `nrgpairing` | the two routes of a gapped bath, junctions, Josephson current with complex pairing, the Bogoliubov-de Gennes limit at U = 0 |
| 1 | `nrgsu2` | spin multiplets (6j symbols, weights), thermodynamics, Wilson chains and their meshes, shared baths |
| 1 | `ysrkernel` | broadening kernels of `ysr.py` and `ysrtk/`, edge poles, thermal kernels, convolution with the tip |
| 1 | `nrgmps` | DMRG head and NRG tail: the hand-over, the join of the two, the caches |
| 1 | `task` | `submode="TASK"`: Ritz rounds, the stop, complex states, sectors, unequal A and B, speed, and `submode="EX"` |
| 1 | `kpmtd` | KPM moments, kernels and windows, split time evolution, imaginary time |
| 1 | `interop` | states exchanged between backends and chains, sums, entropies, correlation matrices, the exponential of an operator |
| 2 | `pychain` | the session of `"python"` against that of v3 |
| 2 | `pydmrg` | sweeps of `"python"`: Davidson, truncation, penalties, quantum-number blocks, overhead |
| 2 | `pytdvp` | TDVP, controlled bond expansion, global subspace expansion, CLIK, order in dt, Krylov exponentials |
| 2 | `pyalgebra` | MPO on MPS, sums, overlaps, MPO compression, four-point functions, the random sketch |
| 2 | `groundstate` | caches and their keys, warm starts, sectors, `wf=`, `npow=`, `T=`, excited states, copies |
| 2 | `cvm` | resolvents: sign and conjugation, residuals, gates, the split in sectors, speed |
| 2 | `nonhermitian` | biorthogonal norms, left and right states, certificates, Lindblad steady states |
| 2 | `thermal` | purification, METTS, partition functions, the limits of low and infinite T |
| 2 | `ed` | matrix elements, Jordan-Wigner signs, sectors, degenerate states, KPM kernels, thresholds, speed |
| 3 | `infpublic` | the public readers of an infinite chain |
| 3 | `infidmrg` | iDMRG: growth, extraction of the unit cell, transfer matrices, dynamics in a window |
| 3 | `infvumps` | VUMPS: geometric sums, tangent-space excitations, structure factors |
| 3 | `cppground` | `mpscpp3/chain_session.h`: ground and excited states, KPM, entropies, sectors |
| 3 | `cppdynamics` | `mpscpp3/chain_session.h`: time evolution, linear solvers, NH-DMRG, the support of TASK, four-point functions |
| 3 | `cppinfinite` | iDMRG, VUMPS, METTS and purification of v3 against `"python"` |
| 3 | `kondo` | `kondospectrumtk/`: the third-order tunneling spectra |
| 3 | `esr` | ESR-STM: rate equation, Korringa relaxation, homodyne readout, and the spectral functions of `sectordc.py` |
| 3 | `gaussian` | Slater and BdG states as MPS, bases of an impurity, chain builders, density matrices |
| 4 | `nrgcluster` | `nrgclustermps.py` and `nrgdevice.py` |
| 4 | `ysrrest` | surrogate superconductors, parity crossing, currents, Kondo cloud |
| 4 | `smallphysics` | effective Hamiltonians, degeneracy, gap, mean field, topology, distributions, maximum entropy |
| 4 | `models` | the operators of every model, on ED and on MPS |
| 4 | `operators` | `MultiOperator`, its canonical form, Jordan-Wigner strings, the MPO builder |
| 4 | `spectral2` | quench evolution, `submode="TDZ"`, linear prediction, KPM in sectors, the Krylov spectrum |
| 4 | `julia` | `mpsjulialive/` against `"python"`, wrong numbers and crashes only |
| 4 | `docs` | README, guide and examples: every snippet and every stated number |
| 4 | `scaling` | the cost of the Python layer at 60 to 100 sites |
| 5 | `fixnrg` | the fixes of the NRG: partners of the spin flip, multiplets by default, convolution with the tip, thermal curves of a gapped bath, the real pass of the Josephson current |
| 5 | `fixreal` | the fixes that moved a route of `"python"` or a density matrix to real arithmetic or to one contraction: states real up to a phase, imaginary hoppings, Sy, spinful and mixed chains, spins above 1/2 |
| 5 | `fixevolve` | the fixes of real and imaginary-time evolution and of the thermal states: order in the step, complex and negative times, constant H, sectors, non-Hermitian H |
| 5 | `fixresolvent` | the fixes of the resolvents: the direct solver as default for every caller, the one-pass symmetry and its proof, the growing Krylov dimension, small broadenings, degenerate ground states |
| 5 | `fixground` | the fixes of the ground state, its certificate and its caches, the sector routes, the non-Hermitian KPM density, the KPM extrapolation |
| 5 | `fixed` | the fixes of ED: symmetry blocks, averages at T > 0, local operators, sparse solvers near a level at zero |
| 5 | `units` | H to sH and H + c over the whole package, and absolute numbers used on a quantity with a dimension |
| 5 | `combos` | combinations of public features on small chains, against ED |

## Scope

Out of scope by construction: the vendored ITensor and TDVP folders, the
legacy quirks of `.claude/rules/cpp-backend.md`, the open
`docs/known_issue_*.md` items, everything recorded in an earlier
`docs/audit_*.md` record, in `docs/numerical_changes.md` or in
`docs/development.md`, and what already warns at run time. v2 is frozen
and was not hunted. `julia_live` was read in the lens `julia` only.
Every repro ran on one core as

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH=<frozen 675ea457>/src python3 <script>
```

with at most three such processes at once, under a memory cap of 4 GB,
on one workstation. The line numbers under **Where** are those of
`675ea457`. The times are wall times of single runs, so a ratio close to
one says little.

## Findings

Findings 1 to 25 are those of hunt 1, and 26 to 53 those of hunt 2.
Where two lenses found the same defect they are one finding with both
scripts.

### 1. An impurity cluster in a staggered field is silently averaged over a spin flip that its bath breaks: the untruncated resolvent has a relative error of 0.96, and a local moment reads 0.18 instead of 0.38

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `nrgcore`, `nrgspectra`

**Status**: FIXED in 9dd9de56. `nrgspectral._flip_defect` compares the
moments of the bath orbitals with those of the flipped ones, at
`FLIP_BATH_TOL = 1e-8`, and `fermion_impurity_shell` warns and switches
the average off when they differ. NUMBERS CHANGE for a cluster in a
staggered field with the bath on one orbital: the occupation of the
orbital b in a truncated run 0.74432 to 0.74368 (exact 0.74373), the
moment <Sz_1> 0.181953 against 0.381803 on ED, and the relative error of
the untruncated resolvent from 0.99 (U = 0) and 0.96 (U = 1) to 3e-14
(`tests/test_audit_2026_12_23_nrgflip.py::test_a_staggered_field_with_the_bath_on_one_orbital`,
`tests/test_audit_2026_12_23_nrgflip.py::test_the_flip_average_is_kept_where_the_flip_is_a_symmetry`).

**Where**: `src/dmrgpy/nrgspectral.py:5274` (`_flip_gap`), `:5842-5860`
and `:5953` (`fermion_impurity_shell`), `:3240` (`_flip_symmetric`),
`:896` (`_flip_average`)

The average over the spin flip was switched on when the spectra of 2Sz
and -2Sz of the bare cluster are equal. In a staggered field they are
equal, because the flip together with the exchange of the two orbitals
is a symmetry. The bath sits on one orbital and breaks that exchange, so
the average is wrong at every later shell. The sum rule does not show
it, since it holds exactly. The spin susceptibility of the second script
has a relative error of 4.77 at T = 0 and of 2.17 at T = 0.02, and the
public S+S- curve of a truncated run moves by 8.6e-2 of its peak.

Repro, `nrgcore/c1.py`:

````python
"""c1 (nrgcore): a cluster with a STAGGERED field, bath on one orbital, is
silently averaged over the spin flip at every shell.

H_cl = b (S-like) [n0u - n0d - n1u + n1d] + th hop + U; the bath on orbital 1.
The bare cluster has the symmetry flip x (0 <-> 1), so the spectra of 2Sz and
-2Sz are equal and fermion_impurity_shell keeps flip=True with no warning. The
bath on orbital 1 breaks that symmetry, so (Q,2Sz) and (Q,-2Sz) of every later
shell differ, and iterate still sets them to their mean.

References: dense ED of cluster + chain (own Jordan-Wigner), and at U = 0 the
free-fermion levels. Control: the same call with flip=False.
"""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral as ns, wilsonchain
print("module", ns.__file__)

ZS = np.array([0.3+0.05j, -0.2+0.03j, 0.02+0.02j, 0.8+0.1j, -0.6+0.05j,
               0.1+0.03j])
TH, D, LAM, GAMMA = 0.3, 1.0, 2.0, 0.1


def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def cluster_h(cu, cd, b, U):
    H = 0.0
    for i, s in ((0, 1.0), (1, -1.0)):
        nu, nd = cu[i].T @ cu[i], cd[i].T @ cd[i]
        H = H + s*b*(nu - nd) + U*(nu @ nd) - 0.5*U*(nu + nd)
    for c in (cu, cd):
        h = c[0].T @ c[1]
        H = H + TH*(h + h.T)
    return H


def res(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def dense(b, U, eps, t, tD, T):
    n = len(eps)
    c = modes(4 + 2*n)
    cu, cd = c[0::2], c[1::2]
    H = cluster_h(cu, cd, b, U)
    hop = [tD] + list(t)
    for cc in (cu, cd):
        for k in range(n):
            H = H + eps[k]*cc[2 + k].T @ cc[2 + k]
            h = cc[1 + k].T @ cc[2 + k] # orbital 1 is the bath orbital
            H = H + hop[k]*(h + h.T)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T)
    p /= p.sum()
    w = (E[:, None] - E[None, :]).ravel()
    out = {}
    for name, i in (("a", 0), ("b", 1)):
        M = V.T @ cu[i].T @ V
        out[name] = res(w, (M*M*(p[:, None] + p[None, :])).ravel())
    return out


def free(b, eps, t, tD):
    """spin-up single-particle problem of orbital 0, 1 and the chain"""
    n = len(eps)
    h = np.zeros((2 + n, 2 + n))
    h[0, 0], h[1, 1], h[0, 1] = b, -b, TH
    h[1, 2] = tD
    for k in range(n):
        h[2 + k, 2 + k] = eps[k]
        if k < n - 1:
            h[2 + k, 3 + k] = t[k]
    return np.linalg.eigh(np.triu(h) + np.triu(h, 1).T)


def shell(b, U, **kw):
    c = modes(4)
    E, F, ops = ns.dense_cluster_blocks(cluster_h(c[0::2], c[1::2], b, U),
                                        c[0::2], c[1::2], v=1,
                                        tips={"a": 0, "b": 1})
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        st = ns.fermion_impurity_shell(E, F, ops, **kw)
    return st, [str(w.message)[:90] for w in ws
                if "experimental" not in str(w.message).lower()]


warnings.simplefilter("ignore")
bad, control = [], []
eps, t = wilsonchain.wilson_chain(3, Lambda=LAM, band=(-D, D), z=0.3, mesh="zp")
tD = ns.bath_hopping(GAMMA, D=D, Lambda=LAM, mesh="zp")
T = 0.03
for b, U in ((0.0, 1.0), (0.2, 0.0), (0.2, 1.0)):
    ref = dense(b, U, eps, t, tD, T)
    if U == 0.0:
        e, v = free(b, eps, t, tD)
        print("  U=0: ED against free fermions %.1e" % max(
            np.max(np.abs(ref[x] - res(e, v[i]**2)))
            for x, i in (("a", 0), ("b", 1))))
    for label, kw in (("default", {}), ("flip=False", dict(flip=False))):
        st, ws = shell(b, U, **kw)
        r = ns.impurity_poles(st, GAMMA, n=3, Lambda=LAM, D=D, keep=None, T=T,
                              wilson=(eps, t), bins_per_decade=None)
        err = max(np.max(np.abs(res(*r.by_operator[x + "_up"]) - ref[x]))
                  /np.max(np.abs(ref[x])) for x in ("a", "b"))
        print("b=%.1f U=%.1f %-10s r.flip=%s su2=%s untruncated n=3: max rel. "
              "resolvent error against ED %.3e, sum rule gap %.1e, shell "
              "warnings %s" % (b, U, label, getattr(r, "flip", None), r.su2, err,
                               abs(r.total - r.sum_rule), ws))
        if b != 0.0:
            (bad if label == "default" else control).append(err)
        else:
            control.append(err)

# a normal truncated run at U = 0: <n_up> on the bath orbital = sum W f(w)
eps, t = wilsonchain.wilson_chain(24, Lambda=LAM, band=(-D, D), z=0.3,
                                  mesh="zp")
T2 = 1e-2
e, v = free(0.2, eps, t, tD)
fermi = lambda w: 0.5*(1.0 - np.tanh(w/(2*T2)))
exact = float(np.sum(v[1]**2*fermi(e)))
nup = {}
for label, kw in (("default", {}), ("flip=False", dict(flip=False))):
    st, _ = shell(0.2, 0.0, **kw)
    r = ns.impurity_poles(st, GAMMA, n=24, Lambda=LAM, D=D, keep=600, T=T2,
                          wilson=(eps, t))
    w, W = r.by_operator["b_up"]
    nup[label] = float(np.sum(W*fermi(w)))
print("U=0, 24 sites, keep 600, T=1e-2: <n_b,up> exact %.5f, default %.5f, "
      "flip=False %.5f" % (exact, nup["default"], nup["flip=False"]))
print("worst control error %.1e, smallest default error with the staggered "
      "field %.1e" % (max(control), min(bad)))
if max(control) > 1e-8:
    print("control failed: the reference or flip=False is off")
# bound: untruncated NRG must be ED to 1e-6
print("VERDICT: BUG" if max(control) < 1e-8 and min(bad) > 1e-6
      else "VERDICT: OK")
````
Observed:

````
module <src>/dmrgpy/nrgspectral.py
b=0.0 U=1.0 default    r.flip=None su2=True untruncated n=3: max rel. resolvent error against ED 5.632e-14, sum rule gap 2.2e-15, shell warnings []
b=0.0 U=1.0 flip=False r.flip=False su2=False untruncated n=3: max rel. resolvent error against ED 5.601e-14, sum rule gap 6.7e-16, shell warnings []
  U=0: ED against free fermions 2.8e-13
b=0.2 U=0.0 default    r.flip=True su2=False untruncated n=3: max rel. resolvent error against ED 9.891e-01, sum rule gap 1.3e-15, shell warnings []
b=0.2 U=0.0 flip=False r.flip=False su2=False untruncated n=3: max rel. resolvent error against ED 3.223e-14, sum rule gap 1.6e-15, shell warnings []
b=0.2 U=1.0 default    r.flip=True su2=False untruncated n=3: max rel. resolvent error against ED 9.599e-01, sum rule gap 8.9e-16, shell warnings []
b=0.2 U=1.0 flip=False r.flip=False su2=False untruncated n=3: max rel. resolvent error against ED 2.293e-14, sum rule gap 2.2e-15, shell warnings []
U=0, 24 sites, keep 600, T=1e-2: <n_b,up> exact 0.74373, default 0.74432, flip=False 0.74368
worst control error 5.6e-14, smallest default error with the staggered field 9.6e-01
VERDICT: BUG
````
Repro, `nrgspectra/c1.py`:

````python
"""c1: fermion_impurity_shell(flip=True, the default) decides on the flip
average from the spectra of (Ne, 2Sz) and (Ne, -2Sz) of the CLUSTER ALONE. A
cluster with a mirror and an antiferromagnetic field h (S^z_0 - S^z_1) has equal
spectra (flip times mirror is its symmetry), so no warning comes and iterate
averages the energies of 2Sz and -2Sz on every shell. The metal on orbital 0
only breaks the mirror, so the averaged model is not the one asked.
Reference: dense ED of the Hubbard dimer and three Wilson sites."""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import sys
import warnings
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import nrgspectral, wilsonchain
from dmrgpy.capabilities import ExperimentalWarning
warnings.filterwarnings("ignore", category=ExperimentalWarning)
print("dmrgpy from", dmrgpy.__file__)

ZS = np.array([0.3+0.05j, -0.2+0.01j, 0.05+0.01j, 1.5+0.2j, -0.05+0.02j,
               -0.7+0.1j, 0.12+0.02j])
U, HOP, H_AF, GAMMA, D, NW = 1.0, 0.25, 0.1, 0.1, 1.0, 3


def resolvent(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def sz(cu, cd, i):
    return 0.5*(cu[i].T @ cu[i] - cd[i].T @ cd[i])


def dimer(cu, cd, h, sign):
    """Half filled Hubbard dimer, field h (S^z_0 + sign S^z_1)."""
    H = 0.0
    for i in range(2):
        nu, nd = cu[i].T @ cu[i], cd[i].T @ cd[i]
        H = H - 0.5*U*(nu + nd) + U*nu @ nd
    for c in (cu, cd):
        x = c[0].T @ c[1]
        H = H + HOP*(x + x.T)
    return H + h*(sz(cu, cd, 0) + sign*sz(cu, cd, 1))


def shell(h, sign, flip):
    c = modes(4)
    cu, cd = c[0::2], c[1::2]
    E, F, ops = nrgspectral.dense_cluster_blocks(
        dimer(cu, cd, h, sign), cu, cd, v=0, spins={"o0": 0, "o1": 1})
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        st = nrgspectral.fermion_impurity_shell(E, F, spins=ops, flip=flip)
    n = sum("flip" in str(x.message) for x in rec)
    return st, n


eps, t = wilsonchain.wilson_chain(NW, Lambda=2.0, band=(-D, D), z=0.0,
                                  mesh="zp")


def dense(h, sign, T, tol):
    c = modes(4 + 2*NW)
    cu, cd, fu, fd = c[0:4:2], c[1:4:2], c[4::2], c[5::2]
    H = dimer(cu, cd, h, sign)
    tD = nrgspectral.bath_hopping(GAMMA, D=D, mesh="zp")
    for cc, ff in ((cu, fu), (cd, fd)):
        x = cc[0].T @ ff[0]
        H = H + tD*(x + x.T)
        for k in range(NW):
            H = H + eps[k]*ff[k].T @ ff[k]
        for k in range(NW - 1):
            x = ff[k].T @ ff[k+1]
            H = H + t[k]*(x + x.T)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T) if T > 0 else (E - E[0] <= tol).astype(float)
    p = p/np.sum(p)
    w = (E[:, None] - E[None, :]).ravel()
    out, mean = {}, {}
    for i in range(2):
        z, sp = sz(cu, cd, i), cu[i].T @ cd[i]
        for name, O in (("o%d_Sz" % i, z), ("o%d_S+" % i, sp)):
            M = V.T @ O @ V
            out[name] = (w, (M*M*(p[None, :] - p[:, None])).ravel())
        mean["o%d_Sz" % i] = float(np.sum(p*np.diag(V.T @ z @ V)))
    return out, mean


def compare(h, sign, flip, T):
    st, nwarn = shell(h, sign, flip)
    r = nrgspectral.impurity_poles(st, GAMMA, n=NW, D=D, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None)
    ref, mean = dense(h, sign, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    err = 0.0
    for name, (w, W) in ref.items():
        a, b = resolvent(*r.by_operator[name]), resolvent(w, W)
        err = max(err, float(np.max(np.abs(a - b))/np.max(np.abs(b))))
    dm = max(abs(r.means[k] - mean[k]) for k in mean)
    print("  T %.3g flip= %s (shell used flip %s, flip warnings %d, su2 %s): "
          "rel. error of chi'' %.3e; <Sz_0> nrg %.6f ed %.6f; <Sz_1> nrg %.6f "
          "ed %.6f" % (T, flip, r.flip, nwarn, r.su2, err, r.means["o0_Sz"],
                       mean["o0_Sz"], r.means["o1_Sz"], mean["o1_Sz"]))
    return max(err, dm), nwarn


print("antiferromagnetic field h(S0z - S1z), h =", H_AF)
bad, good, warned = [], [], 0
for T in (0.0, 0.02):
    e, n = compare(H_AF, -1.0, True, T)
    bad.append(e)
    warned += n
    good.append(compare(H_AF, -1.0, False, T)[0])
print("controls: no field, and a uniform field (its flip gap is seen)")
c0 = compare(0.0, -1.0, True, 0.0)[0]
c1, nu = compare(H_AF, 1.0, True, 0.0)

# the public curve on a longer chain, default against flip=False
es = np.concatenate([-np.logspace(0, -3, 13), np.logspace(-3, 0, 13)])
cur = {}
for flip in (True, False):
    st, _ = shell(H_AF, -1.0, flip)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, A, info = nrgspectral.impurity_spin_spectrum(
            es, st, GAMMA, 0.0, D=D, Lambda=3.0, n=13, nz=2, b=0.5, keep=300)
    cur[flip] = A["o0"]["pm"]
    print("impurity_spin_spectrum flip= %s: static zz of o0 %.6f, <Sz_0> %.6f"
          % (flip, info["static"]["o0"]["zz"],
             info["results"][0].means["o0_Sz"]))
print("change of the public pm curve over its peak: %.3e" % (
    np.max(np.abs(cur[True] - cur[False]))/np.max(np.abs(cur[False]))))

print("default error %.3e, flip=False error %.3e, no field %.3e, uniform "
      "field %.3e, warnings with the AF field %d"
      % (max(bad), max(good), c0, c1, warned))
isbug = (max(bad) > 1e-3 and max(good) < 1e-8 and c0 < 1e-8 and c1 < 1e-8
         and warned == 0)
print("VERDICT:", "BUG" if isbug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
antiferromagnetic field h(S0z - S1z), h = 0.1
  T 0 flip= True (shell used flip True, flip warnings 0, su2 False): rel. error of chi'' 4.774e+00; <Sz_0> nrg -0.192002 ed -0.245460; <Sz_1> nrg 0.181953 ed 0.381803
  T 0 flip= False (shell used flip False, flip warnings 0, su2 False): rel. error of chi'' 1.538e-13; <Sz_0> nrg -0.245460 ed -0.245460; <Sz_1> nrg 0.381803 ed 0.381803
  T 0.02 flip= True (shell used flip True, flip warnings 0, su2 False): rel. error of chi'' 2.174e+00; <Sz_0> nrg -0.209307 ed -0.247513; <Sz_1> nrg 0.208920 ed 0.351441
  T 0.02 flip= False (shell used flip False, flip warnings 0, su2 False): rel. error of chi'' 1.608e-13; <Sz_0> nrg -0.247513 ed -0.247513; <Sz_1> nrg 0.351441 ed 0.351441
controls: no field, and a uniform field (its flip gap is seen)
  T 0 flip= True (shell used flip None, flip warnings 0, su2 True): rel. error of chi'' 5.831e-14; <Sz_0> nrg 0.000000 ed 0.000000; <Sz_1> nrg 0.000000 ed -0.000000
  T 0 flip= True (shell used flip False, flip warnings 1, su2 False): rel. error of chi'' 6.899e-14; <Sz_0> nrg 0.030724 ed 0.030724; <Sz_1> nrg -0.316029 ed -0.316029
impurity_spin_spectrum flip= True: static zz of o0 0.987039, <Sz_0> -0.242443
impurity_spin_spectrum flip= False: static zz of o0 0.788257, <Sz_0> -0.277087
change of the public pm curve over its peak: 8.550e-02
default error 4.774e+00, flip=False error 1.608e-13, no field 5.831e-14, uniform field 6.899e-14, warnings with the AF field 0
VERDICT: BUG
````
**Reader**: asked for the case of two baths. The test asks for one
common flip of all baths, so it also drops the average where one bath is
on the even combination of two orbitals and the other on the odd one.
There the forced average agrees to 1e-14, so what is lost is time and
not accuracy (`test_two_baths_need_one_flip_for_both`). The spin
susceptibility has no test of its own.

### 2. `channel_poles` of two spins with a metal each, in a staggered field, averages over a spin flip that also exchanges the two baths: a relative error of 1.36 in the untruncated resolvent

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgcore`

**Status**: FIXED in 9dd9de56 with the helper of finding 1, used in
`_flip_symmetric`. NUMBERS CHANGE for this case: the relative error of
the untruncated resolvent was 1.36 (pair step) and 0.805 (interleaved
step), and the poles are now those of ED to rounding. A truncated curve
was 0.285 of its peak off
(`tests/test_audit_2026_12_23_nrgflip.py::test_spins_in_a_staggered_field_with_a_bath_each`).

**Where**: `src/dmrgpy/nrgspectral.py:3240-3253` (`_flip_symmetric`, the
branch with no recorded field), `:3563` (`channel_poles`)

This is the same mechanism on the other builder. The start shell has the
flip only together with the exchange of the two baths. The Wilson sites
are added one by one, and a shell in the middle of a pair no longer has
that symmetry.

Repro, `nrgcore/c2.py`:

````python
"""c2 (nrgcore): channel_poles with two spins, each on its own chain, in a
STAGGERED field: _flip_symmetric looks at the spectrum of the start shell only,
which has the symmetry flip x (exchange of the two channels). The sites are
added one at a time, so the shell after a site of chain A has not that
symmetry, and its spectra of (Q, 2Sz) and (Q, -2Sz) are set to their mean.

Reference: dense ED with own Jordan-Wigner operators; control flip=False.
"""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral as ns
print("module", ns.__file__)
warnings.simplefilter("ignore")
ZS = np.array([0.3+0.05j, -0.2+0.03j, 0.02+0.02j, 0.8+0.1j, -0.6+0.05j,
               0.1+0.03j])


def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def res(w, W):
    return np.array([np.sum(W/(z - w)) for z in ZS])


def impurity(Js, B):
    H, Sz, Sp, s2 = ns._heisenberg_cluster(2, Js, 0.0)
    return H + B*(Sz[0] - Sz[1]), Sz, Sp, s2


def dense(Hc, Sz, Sp, J, chains, T):
    nsite = [len(e) for e, _ in chains]
    c = modes(2*sum(nsite))
    I, h = np.eye(c[0].shape[0]), 0.0
    first, off = [], 0
    H = np.kron(Hc, I)
    for a, (eps, t) in enumerate(chains):
        fu, fd = (c[off + s:off + 2*nsite[a]:2] for s in (0, 1))
        off += 2*nsite[a]
        for f in (fu, fd):
            for k in range(nsite[a]):
                h = h + eps[k]*f[k].T @ f[k]
                if k < nsite[a] - 1:
                    x = f[k].T @ f[k + 1]
                    h = h + t[k]*(x + x.T)
        sz = 0.5*(fu[0].T @ fu[0] - fd[0].T @ fd[0])
        sp = fu[0].T @ fd[0]
        H = H + J*(np.kron(Sz[a], sz) + 0.5*(np.kron(Sp[a], sp.T)
                                            + np.kron(Sp[a].T, sp)))
        first.append(fu[0].T)
    H = H + np.kron(np.eye(4), h)
    E, V = np.linalg.eigh(H)
    p = np.exp(-(E - E[0])/T)
    p /= p.sum()
    w = (E[:, None] - E[None, :]).ravel()
    out = {}
    for a, X in enumerate(first):
        M = V.T @ np.kron(np.eye(4), X) @ V
        out["f%d_up" % a] = res(w, (M*M*(p[:, None] + p[None, :])).ravel())
    return out


T, J = 0.03, 0.8
bad, control = [], []
for step in ("pair", "interleaved"):
    for B in (0.0, 0.3):
        Hc, Sz, Sp, s2 = impurity(0.3, B)
        for label, kw in (("default", {}), ("flip=False", dict(flip=False))):
            r = ns.channel_poles(Hc, s2, list(zip(Sz, Sp)), J, n=2,
                                 Lambda=2.0, keep=None, T=T, step=step,
                                 bins_per_decade=None, **kw)
            ref = dense(Hc, Sz, Sp, J, r.chains, T)
            err = max(np.max(np.abs(res(*r.by_operator[x]) - ref[x]))
                      /np.max(np.abs(ref[x])) for x in ref)
            print("%-11s B=%.1f %-10s r.flip=%s: max rel. resolvent error "
                  "against ED %.3e, sum rule gap %.1e"
                  % (step, B, label, r.flip, err, abs(r.total - r.sum_rule)))
            (bad if (B != 0.0 and label == "default") else control).append(err)

# a truncated run: the change of the curve
Hc, Sz, Sp, s2 = impurity(0.3, 0.3)
es = np.concatenate([-np.geomspace(1.0, 1e-3, 60), np.geomspace(1e-3, 1.0, 60)])
cur = {}
for label, kw in (("default", {}), ("flip=False", dict(flip=False))):
    r = ns.channel_poles(Hc, s2, list(zip(Sz, Sp)), J, n=9, Lambda=4.0,
                         keep=200, T=0.01, **kw)
    cur[label] = ns.curve(es, *r.by_operator["f0_up"], T=0.01, b=0.4)
print("pair, 9 sites per chain, keep 200, T=0.01: max |default - flip=False| "
      "over the peak %.3e" % (np.max(np.abs(cur["default"] - cur["flip=False"]))
                              /np.max(np.abs(cur["flip=False"]))))
print("worst control %.1e, defaults with the staggered field %s"
      % (max(control), ["%.2e" % x for x in bad]))
# bound: untruncated NRG must be ED to 1e-6
print("VERDICT: BUG" if max(control) < 1e-8 and max(bad) > 1e-6
      else "VERDICT: OK")
````
Observed:

````
module <src>/dmrgpy/nrgspectral.py
pair        B=0.0 default    r.flip=True: max rel. resolvent error against ED 1.758e-14, sum rule gap 2.7e-15
pair        B=0.0 flip=False r.flip=False: max rel. resolvent error against ED 1.448e-14, sum rule gap 1.3e-15
pair        B=0.3 default    r.flip=True: max rel. resolvent error against ED 1.360e+00, sum rule gap 1.6e-15
pair        B=0.3 flip=False r.flip=False: max rel. resolvent error against ED 4.884e-15, sum rule gap 3.3e-15
interleaved B=0.0 default    r.flip=True: max rel. resolvent error against ED 8.487e-15, sum rule gap 0.0e+00
interleaved B=0.0 flip=False r.flip=False: max rel. resolvent error against ED 1.483e-14, sum rule gap 4.4e-16
interleaved B=0.3 default    r.flip=True: max rel. resolvent error against ED 8.052e-01, sum rule gap 0.0e+00
interleaved B=0.3 flip=False r.flip=False: max rel. resolvent error against ED 1.097e-14, sum rule gap 4.4e-16
pair, 9 sites per chain, keep 200, T=0.01: max |default - flip=False| over the peak 2.846e-01
worst control 1.8e-14, defaults with the staggered field ['1.36e+00', '8.05e-01']
VERDICT: BUG
````
### 3. `stm_spectrum` and `chain_poles` run the abelian labels at zero field where spin multiplets give the same curve 1.3 to 2.1 times faster

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgcore`

**Status**: FIXED in 9dd9de56, PARTIAL: `su2="auto"` is the default of
both, and it takes the multiplets at zero field. The exact head of
`nrgmps.get_stm_spectrum` still runs on the abelian labels
(`tests/test_audit_2026_12_23_nrgflip.py::test_the_spin_chain_runs_on_multiplets_by_default`).

**Where**: `src/dmrgpy/nrgspectral.py:3258` (`chain_poles`), `:4245`
(`stm_spectrum`)

The other spectra of the module already took the multiplets by
themselves. The three cases of the run went from 24.36 to 18.39 s
(1.32), from 9.90 to 4.63 s (2.14) and from 33.83 to 20.27 s (1.67), and
the curves agree to 3.0e-11 of the peak. The process hit its time limit
after the three cases and the verdict were printed, which is the exit
code 124 of the last line.

Repro, `nrgcore/c3.py`:

````python
"""c3 (nrgcore, optimization): stm_spectrum (and chain_poles) run the abelian
route by default (su2=False), while spin_spectrum, spin_correlations,
impurity_poles and impurity_didv default to su2="auto". Same call with
su2="auto": time and difference of the curve."""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys, time, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral as ns
print("module", ns.__file__)
warnings.simplefilter("ignore")
es = np.concatenate([-np.geomspace(1.0, 1e-5, 60), np.geomspace(1e-5, 1.0, 60)])


def run(su2, **kw):
    t0 = time.perf_counter()
    out = ns.stm_spectrum(es, su2=su2, **kw)
    return time.perf_counter() - t0, out[1], [r.su2 for r in out[2]["results"]]


gains, diffs = [], []
for kw in (dict(ns=1, T=1e-4, nz=4), dict(ns=1, T=0.0, nz=4),
           dict(ns=3, T=1e-4, nz=4, keep=800)):
    run("auto", **dict(kw, nz=2)), run(False, **dict(kw, nz=2)) # warm up
    a = min((run(False, **kw) for _ in range(3)), key=lambda x: x[0])
    b = min((run("auto", **kw) for _ in range(3)), key=lambda x: x[0])
    d = float(np.max(np.abs(a[1] - b[1]))/np.max(np.abs(a[1])))
    gains.append(a[0]/b[0]), diffs.append(d)
    print("%s: default %.2f s (su2 %s), su2=\"auto\" %.2f s (su2 %s), ratio "
          "%.2f, max difference over the peak %.1e"
          % (kw, a[0], set(a[2]), b[0], set(b[2]), a[0]/b[0], d))
# bound: at least 1.3 times faster on every case and the same curve to 1e-6
print("VERDICT: BUG" if min(gains) >= 1.3 and max(diffs) < 1e-6
      else "VERDICT: OK")
````
Observed:

````
module <src>/dmrgpy/nrgspectral.py
{'ns': 1, 'T': 0.0001, 'nz': 4}: default 24.36 s (su2 {False}), su2="auto" 18.39 s (su2 {True}), ratio 1.32, max difference over the peak 3.0e-11
{'ns': 1, 'T': 0.0, 'nz': 4}: default 9.90 s (su2 {False}), su2="auto" 4.63 s (su2 {True}), ratio 2.14, max difference over the peak 6.1e-12
{'ns': 3, 'T': 0.0001, 'nz': 4, 'keep': 800}: default 33.83 s (su2 {False}), su2="auto" 20.27 s (su2 {True}), ratio 1.67, max difference over the peak 1.9e-13
VERDICT: BUG
````
### 4. The bin index of the poles of a cross spectrum is computed three times per pair: 1.26 to 1.60 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgspectra`

**Status**: FIXED in 9dd9de56, one index per block for all the pairs and
sums
(`tests/test_audit_2026_12_23_nrgflip.py::test_binned_cross_spectra_at_zero_temperature`).

**Where**: `src/dmrgpy/nrgsu2.py:1412` and `:1500` (`_poles`),
`src/dmrgpy/nrgspectral.py:2492` and `:2579` (`_lean_poles`), reached by
`spin_correlations` and `impurity_spin_spectrum(cross=True)`

The energies of a block are the same for every pair of operators, so
their bins are too. The spectra of the two versions are equal bit for
bit.

Repro, `nrgspectra/c2.py`:

````python
"""c2 (optimization): the Lehmann sum of cross spectra (pairs=) computes the bin
index of the poles, a log10 over the block, once per pair and per sum (three
times per pair), though it depends on the block (lo, li) only and the operators'
loop just above has it in idx. The proposed version reads idx.
Bits of the result must not change."""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import cProfile
import inspect
import pstats
import sys
import time
import warnings
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import nrgspectral, nrgsu2
warnings.filterwarnings("ignore")
print("dmrgpy from", dmrgpy.__file__)


def shared_index(idx, key, col, w):
    """idx[key], the bins of w, computed once per block pair of a shell."""
    if key not in idx:
        idx[key] = col.index(w)
    return idx[key]


def patched(mod, name):
    src = inspect.getsource(getattr(mod, name))
    old = [("xcols[key].index(w)",
            "_shared_index(idx, (lo, li), xcols[key], w)"),
           ("xcols[k].index(w)",
            "_shared_index(idx, (lo, li, DDA is not None), xcols[k], w)")]
    for a, b in old:
        assert src.count(a) == 1, (name, a, src.count(a))
        src = src.replace(a, b)
    ns = dict(mod.__dict__, _shared_index=shared_index)
    exec(compile(src, name + "_patched", "exec"), ns)
    return ns[name]


present = {(nrgsu2, "_poles"): nrgsu2._poles,
           (nrgspectral, "_lean_poles"): nrgspectral._lean_poles}
proposed = {k: patched(*k) for k in present}


def use(table):
    for (mod, name), f in table.items():
        setattr(mod, name, f)


es = np.logspace(-5, 0, 41)


def call(ns, B, T):
    return nrgspectral.spin_correlations(es, ns=ns, n=16, nz=1, Js=0.1,
                                         JK=0.5, B=B, T=T, Lambda=4.0,
                                         keep=400)


def best(args):
    out = []
    for _ in range(3):
        t0 = time.perf_counter()
        r = call(*args)
        out.append(time.perf_counter() - t0)
    return min(out), r


call(2, 0.0, 0.0) # warm up
ratios, dmax = [], 0.0
for label, args in (("multiplets, 3 spins, T=0", (3, 0.0, 0.0)),
                    ("multiplets, 4 spins, T=0", (4, 0.0, 0.0)),
                    ("abelian (field), 3 spins, T=0", (3, 1e-3, 0.0)),
                    ("multiplets, 3 spins, T=1e-3", (3, 0.0, 1e-3))):
    use(present)
    pr = cProfile.Profile()
    pr.enable()
    call(*args)
    pr.disable()
    st = pstats.Stats(pr)
    tot = st.total_tt
    idx = sum(v[3] for k, v in st.stats.items()
              if k[2] == "index" and "nrgspectral" in k[0])
    t0, r0 = best(args)
    use(proposed)
    t1, r1 = best(args)
    use(present)
    d = 0.0
    for a, b in zip(r0[2]["results"], r1[2]["results"]):
        for p in a.cross:
            for x, y in [(a.cross[p], b.cross[p])] + [
                    (a.cross_parts[p][h], b.cross_parts[p][h])
                    for h in ("particle", "hole")]:
                same = x[0].shape == y[0].shape
                d = max(d, float(np.max(np.abs(x[1] - y[1]), initial=0.0))
                        if same else np.inf)
    dmax = max(dmax, d)
    ratios.append(t0/t1)
    print("%-32s su2 %s: present %.3f s, proposed %.3f s, ratio %.2f, share of "
          "index in the profile %.2f, max diff of the cross weights %.1e"
          % (label, r0[2]["su2"], t0, t1, t0/t1, idx/tot, d))
print("largest ratio %.2f, max difference %.1e" % (max(ratios), dmax))
# an optimization counts at 1.3x or more on a whole public call, same numbers
print("VERDICT:", "BUG" if max(ratios) >= 1.3 and dmax < 1e-14 else "OK",
      "(BUG = the optimization is real)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
multiplets, 3 spins, T=0         su2 True: present 1.438 s, proposed 0.984 s, ratio 1.46, share of index in the profile 0.31, max diff of the cross weights 0.0e+00
multiplets, 4 spins, T=0         su2 True: present 2.400 s, proposed 1.501 s, ratio 1.60, share of index in the profile 0.36, max diff of the cross weights 0.0e+00
abelian (field), 3 spins, T=0    su2 False: present 1.747 s, proposed 1.242 s, ratio 1.41, share of index in the profile 0.30, max diff of the cross weights 0.0e+00
multiplets, 3 spins, T=1e-3      su2 True: present 1.887 s, proposed 1.493 s, ratio 1.26, share of index in the profile 0.23, max diff of the cross weights 0.0e+00
largest ratio 1.60, max difference 0.0e+00
VERDICT: BUG (BUG = the optimization is real)
````
### 5. A second bath of hybridization 1e-8 ends the Wilson chain after three shells at T > 0: the resonant level reads dI/dV(0) = 0.0135 instead of 7.59

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `nrgsu2`

**Status**: FIXED in 9dd9de56. `_later_hoppings` gives the largest
hopping still to come, and the chain stops only when the scale of the
shell and every later hopping are below `stop_omega`, on the abelian and
on the multiplet route. NUMBERS CHANGE for a weakly coupled second bath
at T > 0. In the example dI/dV(0) was 0.0135, where the run without the
stop gives 7.5914
(`tests/test_audit_2026_12_23_nrgflip.py::test_a_weakly_coupled_bath_does_not_end_the_chain`).

**Where**: `src/dmrgpy/nrgsu2.py:1021` and `:1033`,
`src/dmrgpy/nrgspectral.py:1345`, `:2304` (`_last_omega`), `:6489` (the
default `stop_omega = T/100`)

The default stop compares the hopping of each new site with T/100. The
hopping from the impurity to a weakly coupled bath is also small, 8e-5
here, so the chain stopped although its next hoppings are of order one.
The run then has 3 shells and no Kondo or resonant physics. With U = 0.5
the curve gives 0.0267 instead of the 2.6325 of the run without the
second bath, and a shared bath with 1 - F = 1e-7 gives 0.3097 instead of
1.8139.

The script ends in `VERDICT: OK`, and we keep the finding. Its bound
asks that the error falls by a factor of 5 without the stop. The error
of the free level falls from 1.14 to 0.23 of the peak only, because 0.23
is the error that the run with one bath has as well, from the comb of
the twist average, about which it warns.

Repro, `nrgsu2/c1.py`:

````python
"""c1: at T > 0 the default stop_omega = T/100 of impurity_poles is compared
with the hopping tD of a bath to the impurity, so a weakly coupled second
bath stops the whole chain after its first site(s).
Reference: exact resonant level (U = 0) on flat bands, and the F = 1 limit of
the shared bath (one channel)."""
import sys, time, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral, sharedbath
from dmrgpy.capabilities import ExperimentalWarning
warnings.simplefilter("ignore", ExperimentalWarning)

D, T, G1, G2 = 1.0, 0.02, 0.05, 1e-8
KW = dict(D=D, Lambda=4.0, n=12, keep=200, nz=4)
es = np.linspace(-0.4, 0.4, 81)


def modes(nm):
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def shell(h, U, v, v2, tips):
    no = len(h)
    c = modes(2*no)
    cu, cd = c[0::2], c[1::2]
    H = sum(h[i, j]*(q[i].T @ q[j]) for q in (cu, cd)
            for i in range(no) for j in range(no))
    H = H + sum(U*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i]) for i in range(no))
    E, F, ops = nrgspectral.dense_cluster_blocks(H, cu, cd, v=v, v2=v2,
                                                 tips=tips)
    return nrgspectral.fermion_impurity_shell(E, F, ops)


def exact(ed, G):
    x = np.linspace(-D + 1e-9, D - 1e-9, 200001)
    A = G/np.pi/((x - ed - G/np.pi*np.log((D + x)/(D - x)))**2 + G**2)
    dx = x[1] - x[0]
    return np.array([2*np.sum(A/(4*T*np.cosh(
        np.clip((x - V)/(2*T), -300, 300))**2))*dx for V in es])


def run(label, f, *a, **k):
    t0 = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, out, info = f(es, *a, T, **dict(KW, **k))
    w = [str(x.message)[:110] for x in w
         if not issubclass(x.category, ExperimentalWarning)]
    y = next(iter(out.values()))
    r = info["results"][0]
    print("%-46s dI/dV(0) %8.4f  shells %s stop %s comb %s share %.6f (%.1f s)"
          % (label, y[40], [q.nshells for q in info["results"]], r.stop,
             info["comb"], info["share"], time.time() - t0))
    for m in w:
        print("      warning:", m)
    return y


rel = lambda a, b: float(np.max(np.abs(a - b))/np.max(np.abs(b)))
print("T/100 = %.2g, tD1 = %.3g, tD2 = %.3g" % (
    T/100, nrgspectral.bath_hopping(G1, D=D, Lambda=4.0),
    nrgspectral.bath_hopping(G2, D=D, Lambda=4.0)))
lev = shell(np.array([[0.0]]), 0.0, 0, 0, {"d": 0})
ref = exact(0.0, G1 + G2)
print("exact resonant level: dI/dV(0) = %.4f" % ref[40])
did = nrgspectral.impurity_didv
y0 = run("free level, Gamma=(G1, 0)", did, lev, (G1, 0.0))
yb = run("free level, Gamma=(G1, G2) default", did, lev, (G1, G2))
yc = run("free level, Gamma=(G1, G2) stop_omega=0", did, lev, (G1, G2),
         stop_omega=0.0)
yi = run("free level, Gamma=(G2, G1) interleaved", did, lev, (G2, G1),
         step="interleaved")
print("max error against the exact curve, relative to its peak:")
errs = [rel(y, ref) for y in (y0, yb, yc, yi)]
print("  G2=0 %.4f | default %.4f | no stop %.4f | interleaved default %.4f"
      % tuple(errs))
u = 0.5
and_ = shell(np.array([[-u/2]]), u, 0, 0, {"d": 0})
a0 = run("Anderson U=0.5, Gamma=(G1, 0)", did, and_, (G1, 0.0))
a1 = run("Anderson U=0.5, Gamma=(G1, G2) default", did, and_, (G1, G2))
print("  Anderson: change of the curve when G2 goes from 0 to %g: %.4f"
      % (G2, rel(a1, a0)))
two = shell(np.array([[0.02, 0.1], [0.1, -0.03]]), 0.0, 0, 1, {"o0": 0})
sh = sharedbath.shared_bath_didv
s1 = run("shared bath F=1", sh, two, G1, 1.0)
s2 = run("shared bath F=1-1e-7 default", sh, two, G1, 1.0 - 1e-7)
s3 = run("shared bath F=1-1e-7 stop_omega=0", sh, two, G1, 1.0 - 1e-7,
         stop_omega=0.0)
print("  shared: distance to F=1: default %.4f, no stop %.4f"
      % (rel(s2, s1), rel(s3, s1)))
# BUG when the default run is far off while the same run without the stop is
# at least 5 times closer to the exact curve
bug = errs[1] > 0.2 and errs[1] > 5*errs[2]
print("VERDICT: %s" % ("BUG" if bug else "OK"))
````
Observed:

````
T/100 = 0.0002, tD1 = 0.178, tD2 = 7.98e-05
exact resonant level: dI/dV(0) = 9.8792
free level, Gamma=(G1, 0)                      dI/dV(0)   7.5914  shells [25, 25, 25, 25] stop chain comb {'d_up': 0.3999860111599165} share 1.000000 (7.9 s)
      warning: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.4 of the maximum (d_up); raise nz at th
free level, Gamma=(G1, G2) default             dI/dV(0)   0.0135  shells [3, 3, 3, 3] stop omega comb {'d_up': 5.507074074892753e-14} share 1.000000 (0.1 s)
free level, Gamma=(G1, G2) stop_omega=0        dI/dV(0)   7.5914  shells [25, 25, 25, 25] stop chain comb {'d_up': 0.3999859981202344} share 1.000000 (7.1 s)
      warning: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.4 of the maximum (d_up); raise nz at th
free level, Gamma=(G2, G1) interleaved         dI/dV(0)  24.8076  shells [2, 2, 2, 2] stop omega comb {'d_up': 6.265473762230813e-15} share 1.000000 (0.1 s)
max error against the exact curve, relative to its peak:
  G2=0 0.2316 | default 1.1432 | no stop 0.2316 | interleaved default 1.5111
Anderson U=0.5, Gamma=(G1, 0)                  dI/dV(0)   2.6325  shells [25, 25, 25, 25] stop chain comb {'d_up': 0.13197967178017264} share 1.000000 (6.5 s)
      warning: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.132 of the maximum (d_up); raise nz at
Anderson U=0.5, Gamma=(G1, G2) default         dI/dV(0)   0.0267  shells [3, 3, 3, 3] stop omega comb {'d_up': 1.1726008517096651e-14} share 1.000000 (0.1 s)
  Anderson: change of the curve when G2 goes from 0 to 1e-08: 3.1317
shared bath F=1                                dI/dV(0)   2.6607  shells [13, 13, 13, 13] stop chain comb {'o0_up': 0.3052169215963262} share 1.000000 (3.1 s)
      warning: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.305 of the maximum (o0_up); raise nz at
shared bath F=1-1e-7 default                   dI/dV(0)   0.3097  shells [3, 3, 3, 3] stop omega comb {'o0_up': 3.058240900315767e-14} share 1.000000 (0.2 s)
shared bath F=1-1e-7 stop_omega=0              dI/dV(0)   1.8139  shells [25, 25, 25, 25] stop chain comb {'o0_up': 0.7275502483320755} share 1.000000 (7.6 s)
      warning: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.728 of the maximum (o0_up); raise nz at
  shared: distance to F=1: default 0.7067, no stop 0.6550
VERDICT: OK
````
### 6. `kondo_nrg` at zero field diagonalizes every (Q, 2Sz) block: 3.2 and 4.2 times slower than the pass on spin multiplets

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgsu2`

**Status**: FIXED in 7f66c785, `nrgthermo._multiplet_shells` at B = 0
(`tests/test_audit_2026_12_23_nrgside.py::test_the_multiplet_pass_is_the_abelian_one`).

**Where**: `src/dmrgpy/nrgthermo.py:230-291` (`_step`), `:359-391`
(`kondo_nrg`)

The states of one multiplet have the same energy, so one of them is
enough for the thermodynamics. The gain is 3.24 at `keep=400` and 4.22
at `keep=800`, and the energies agree to 2.3e-14.

Repro, `nrgsu2/c2.py`:

````python
"""c2 (optimization): kondo_nrg at B = 0 diagonalizes every (Q, 2Sz) block.
The same pass on spin multiplets (nrgsu2.iterate, no operator carried) gives
the same shell energies, so the same thermodynamics, for less time."""
import os
for k in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import cProfile, pstats, sys, time, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgsu2, nrgthermo, wilsonchain, ysr
warnings.simplefilter("ignore")

N, J, L = 30, 0.2*ysr.lambda_factor(4.0), 4.0


def fast(n, J, Lambda, keep, D=1.0, z=0.0, mesh="mean", beta_bar=0.75):
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                      mesh=mesh)
    free = nrgthermo._free_chain_levels(eps, t)
    om0 = np.sqrt(Lambda)*abs(t[0])
    st = nrgsu2.multiplets(nrgsu2.spin_cluster_shell(
        ns=1, JK=J, eps0=eps[0], omega=om0))
    st.ops = {} # only the energies are read
    shells = nrgsu2.iterate(st, eps[1:], t, keep=keep, _lean=nrgsu2._Lean(0.0))
    rows = []
    for lev, sh in zip(free, shells):
        beta = beta_bar/sh.omega
        Z = m2 = eav = 0.0
        for (q, s2), e in sh.e.items():
            w = (s2 + 1)*np.exp(-beta*e)
            Z += np.sum(w)
            m2 += np.sum(w)*0.25*s2*(s2 + 2)/3.0 # <Sz^2> of a multiplet
            eav += np.sum(w*e)
        v, s = nrgthermo._free_thermo(lev, beta)
        nk = sum(k*(lab[1] + 1) for lab, k in sh.nk.items())
        rows.append((sh.omega/beta_bar, sh.e0, m2/Z - v,
                     beta*eav/Z + np.log(Z) - s, nk))
    return np.array(rows).T


def best(f, k=3):
    ts = []
    for _ in range(k):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


nrgthermo.kondo_nrg(6, J=J, Lambda=L, keep=50), fast(6, J, L, 50) # warm up
ratios, diffs = [], []
for keep in (400, 800):
    to, a = best(lambda: nrgthermo.kondo_nrg(N, J=J, Lambda=L, keep=keep))
    tn, b = best(lambda: fast(N, J, L, keep))
    d = [float(np.max(np.abs(x - y))) for x, y in
         ((a.T, b[0]), (a.E0, b[1]), (a.Tchi_imp, b[2]), (a.S_imp, b[3]))]
    same = np.array_equal(a.nkept[:-1], b[4][:-1])
    print("keep %4d: present %.3f s, multiplets %.3f s, ratio %.2f | max diff "
          "T %.1e E0 %.1e Tchi_imp %.1e S_imp %.1e | same kept states %s"
          % (keep, to, tn, to/tn, *d, same))
    ratios.append(to/tn)
    diffs.append(max(d))
pr = cProfile.Profile()
pr.enable()
nrgthermo.kondo_nrg(N, J=J, Lambda=L, keep=800)
pr.disable()
st = pstats.Stats(pr)
tot = st.total_tt
for (fn, ln, name), v in st.stats.items():
    if name in ("_step", "eigh", "_block_hamiltonian", "_free_chain_levels"):
        print("profile: %-20s %5.1f%% of the call (cumulative)"
              % (name, 100*v[3]/tot))
print("VERDICT: %s" % ("BUG" if min(ratios) > 1.3 and max(diffs) < 1e-8
                       else "OK"), "(BUG = at least 1.3x with the same "
      "numbers to 1e-8)")
````
Observed:

````
keep  400: present 0.561 s, multiplets 0.173 s, ratio 3.24 | max diff T 0.0e+00 E0 8.9e-16 Tchi_imp 4.9e-15 S_imp 2.3e-14 | same kept states True
keep  800: present 1.782 s, multiplets 0.422 s, ratio 4.22 | max diff T 0.0e+00 E0 1.1e-15 Tchi_imp 6.2e-15 S_imp 2.0e-14 | same kept states True
profile: eigh                  76.5% of the call (cumulative)
profile: _free_chain_levels     0.1% of the call (cumulative)
profile: _block_hamiltonian     7.9% of the call (cumulative)
profile: _step                 97.4% of the call (cumulative)
VERDICT: BUG (BUG = at least 1.3x with the same numbers to 1e-8)
````
**Reader**: ran the pass that was committed. It agrees to 3e-14, for
instance in 0.42 instead of 1.35 s at 60 sites.

### 7. `wilson_chain` returns more sites than the star has levels: 13 sites from 8 levels, with spurious levels and a ground energy 1.08 off, and no warning

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nrgsu2`

**Status**: FIXED in 7f66c785, `wilson_chain` raises when n is above the
number of levels
(`tests/test_audit_2026_12_23_nrgside.py::test_a_star_of_m_levels_has_a_chain_of_m_sites`).

**Where**: `src/dmrgpy/wilsonchain.py:248` (`if 2*len(xi) < n`)

A star of M levels maps to a chain of at most M sites. The guard counted
the levels of the two signs of the energy twice, so it let through a
chain with up to twice that length. The extra sites come from the
rounding of a Lanczos that has already ended.

Repro, `nrgsu2/c3.py`:

````python
"""c3: the guard of wilson_chain is 2*len(xi) < n, but len(xi) already counts
the levels of both sides, and a star of M levels has a chain of at most M
sites. With M < n <= 2M (a gapped density of states, or a small nint) the
sites after M are the normalized rounding noise of the Lanczos.
Reference: the levels of the star itself, and free fermions."""
import sys, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import wilsonchain as wc

L, n = 2.0, 13


def dos(e): # a hard gap that ends at a cut point, so no jump in an interval
    return 1.0 if abs(e) > L**-4 else 0.0


def chain_h(eps, t):
    return np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)


def with_level(h, v, ed):
    m = len(h)
    H = np.zeros((m + 1, m + 1))
    H[0, 0], H[1:, 1:] = ed, h
    H[0, 1:] = H[1:, 0] = v
    return H


filled = lambda H: 2*np.sum(np.minimum(np.linalg.eigvalsh(H), 0.0))
bug = False
for label, kw in (("gapped dos", dict(dos=dos)), ("flat, nint=4",
                                                  dict(nint=4))):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        xi, ws = wc.star_levels(Lambda=L, nint=kw.get("nint", n + 20),
                                dos=kw.get("dos"))
        try:
            eps, t = wc.wilson_chain(n, Lambda=L, **kw)
        except ValueError as e:
            print(label, "raises:", e)
            continue
    M = len(xi)
    print("%s: %d levels in the star, %d sites asked, %d returned, %d "
          "warnings" % (label, M, n, len(eps), len(w)))
    print("   t  ", " ".join("%.1e" % x for x in t))
    print("   eps", " ".join("%.1e" % x for x in eps))
    if not (np.all(np.isfinite(eps)) and np.all(np.isfinite(t))):
        print("   nan or inf in the chain")
        bug = True
        continue
    lev = np.linalg.eigvalsh(chain_h(eps, t))
    extra = [x for x in lev if np.min(np.abs(xi - x)) > 1e-8]
    e0 = np.zeros(n)
    e0[0] = 0.2
    Ec = filled(with_level(chain_h(eps, t), e0, -0.1))
    Es = filled(with_level(np.diag(xi), 0.2*np.sqrt(ws), -0.1))
    print("   levels of the chain that the band does not have:",
          np.array(extra))
    print("   ground energy with a level at -0.1: chain %.8f, star %.8f, "
          "difference %.2e" % (Ec, Es, Ec - Es))
    bug = bug or abs(Ec - Es) > 1e-6 or len(extra) > 0
print("VERDICT: %s" % ("BUG" if bug else "OK"))
````
Observed:

````
gapped dos: 8 levels in the star, 13 sites asked, 13 returned, 0 warnings
   t   5.9e-01 4.1e-01 3.6e-01 2.2e-01 2.0e-01 9.5e-02 1.2e-01 1.9e-48 2.0e-17 2.7e-17 4.8e-16 8.1e-15
   eps 1.9e-18 1.2e-17 8.3e-17 -2.3e-17 -3.3e-17 1.9e-17 1.6e-17 -2.4e-17 -1.1e-01 -1.1e-01 -1.1e-01 -1.1e-01 -1.1e-01
   levels of the chain that the band does not have: [-0.10849057 -0.10849057 -0.10849057 -0.10849057 -0.10849057]
   ground energy with a level at -0.1: chain -4.17529858, star -3.09039292, difference -1.08e+00
flat, nint=4: 10 levels in the star, 13 sites asked, 13 returned, 0 warnings
   t   5.7e-01 4.3e-01 3.3e-01 2.5e-01 1.8e-01 1.3e-01 9.1e-02 6.7e-02 4.9e-02 4.9e-49 3.3e-17 1.8e-16
   eps 0.0e+00 0.0e+00 5.6e-17 0.0e+00 0.0e+00 0.0e+00 0.0e+00 1.7e-18 0.0e+00 -8.7e-19 1.8e-02 1.8e-02 1.8e-02
   levels of the chain that the band does not have: [0.01775432 0.01775432 0.01775432]
   ground energy with a level at -0.1: chain -3.16785964, star -3.16785964, difference 1.33e-15
VERDICT: BUG
````
### 8. The thermal dI/dV of a gapped bath raises `IndexError` when every bias is deep inside the gap

`crash` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgpairing`

**Status**: FIXED in 7f66c785, the contribution of the continuum is zero
there
(`tests/test_audit_2026_12_23_nrgside.py::test_a_bias_grid_inside_the_gap_reads_the_same_curve`).

**Where**: `src/dmrgpy/nrgpairing.py:1104-1118` (`_thermal_continuum`)

The integral over the continuum builds its grid from the gap up to the
largest bias plus the thermal width. When this end is below the gap the
grid is empty, and its first element is read. A user who zooms on the
subgap states meets this at once.

Repro, `nrgpairing/c1.py`:

````python
"""c1: dI/dV of a gapped bath at T > 0 on an energy grid deep inside the gap.
nrgpairing._thermal_continuum builds its w grid from gap up to
top = max|es| + 40 T; with top <= gap the grid is empty and xg[-1] fails.
Reference: the same biases read inside a grid that reaches past the gap,
which must give the same numbers (each bias is an independent integral)."""
import os, sys, warnings
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgpairing, nrgspectral
warnings.simplefilter("ignore")
print("module", nrgpairing.__file__)

Delta, T = 0.1, 1e-3
inner = np.linspace(-0.02, 0.02, 5) # zero-bias zoom: 0.02 + 40 T = 0.06 < Delta
# a coarse grid past the gap with no bias near the edge: at T = 1e-4 only
# |V| < Delta + 60 T is convolved, and the largest such bias is 0.079
coarse, Tc = np.linspace(-0.3, 0.3, 20), 1e-4


def attempt(name, f, es):
    """the grid es against es with one more bias, V = Delta (which reaches
    past the edge, so that the w grid is not empty)"""
    ref = np.asarray(f(np.concatenate([es, [Delta]]))[1])[:len(es)]
    print(name, "| reference (first five):", ref[:5])
    try:
        A = np.asarray(f(es)[1])
    except Exception as err: # the crash under test
        print(name, "| the grid raised %s: %s" % (type(err).__name__, err))
        return True
    d = float(np.max(np.abs(A - ref)))/max(float(np.max(np.abs(ref))), 1e-300)
    print(name, "| the grid ran, relative difference %.3g" % d)
    return d > 1e-10


bad = []
for tag, es, Tk in (("zoom", inner, T), ("coarse", coarse, Tc)):
    bad.append(attempt("pairing_spectrum, %s grid, T=%g" % (tag, Tk),
                       lambda e: nrgpairing.pairing_spectrum(
        e, ns=1, JK=0.3, Delta=Delta, T=Tk, keep=60, nz=1, keep_check=False),
                       es))

cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2))
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]])
nu, nd = cu.T @ cu, cd.T @ cd
blocks = nrgspectral.dense_cluster_blocks(
    -0.125*(nu + nd) + 0.25*nu @ nd, [cu], [cd], v=0, v2=0, tips={"d": 0})
st = nrgspectral.fermion_impurity_shell(*blocks, parity=True)
bad.append(attempt("junction_spectrum", lambda e: nrgpairing.junction_spectrum(
    e, st, (Delta, Delta*np.exp(1j)), (0.03, 0.03), T=T, D=1.0, keep=60, nz=1,
    keep_check=False), inner))
print("bound: no exception and relative difference <= 1e-10")
print("VERDICT:", "BUG" if any(bad) else "OK")
````
Observed:

````
module <src>/dmrgpy/nrgpairing.py
pairing_spectrum, zoom grid, T=0.001 | reference (first five): [2.05270536e-08 5.68421568e-09 1.08362286e-06 5.68421568e-09
 2.05270536e-08]
pairing_spectrum, zoom grid, T=0.001 | the grid raised IndexError: index -1 is out of bounds for axis 0 with size 0
pairing_spectrum, coarse grid, T=0.0001 | reference (first five): [0.05871567 0.07807207 0.15294976 0.30025884 0.47828254]
pairing_spectrum, coarse grid, T=0.0001 | the grid raised IndexError: index -1 is out of bounds for axis 0 with size 0
junction_spectrum | reference (first five): [7.84274188e+00 1.19218481e-02 2.37999176e-03 1.19218481e-02
 7.84274188e+00]
junction_spectrum | the grid raised IndexError: index -1 is out of bounds for axis 0 with size 0
bound: no exception and relative difference <= 1e-10
VERDICT: BUG
````
### 9. The Josephson current of a particle-hole symmetric cluster runs complex although a local rotation makes it real: 2.4 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgpairing`

**Status**: FIXED in 7f66c785, PARTIAL. `_charge_signs` finds the
rotation in the charge space, and `josephson_current` uses it.
`junction_poles` and `junction_spectrum` keep the complex pass
(`tests/test_audit_2026_12_23_nrgside.py::test_the_charge_rotation_is_found_where_it_exists`,
`tests/test_audit_2026_12_23_nrgside.py::test_the_rotated_junction_is_the_physical_ed`,
`tests/test_audit_2026_12_23_nrgside.py::test_the_rotated_junction_is_the_complex_pass`).

**Where**: `src/dmrgpy/nrgpairing.py:1967-2055` (`_junction_start`),
`:2201-2252` (`_junction_run`)

The phase difference of the two leads makes the pairing complex. For a
particle-hole symmetric cluster a rotation of the charge turns the
pairing of each lead into a real one and leaves the cluster as it is.
The run went from 1.539 to 0.650 s, and the current moved by 1.6e-12.

Repro, `nrgpairing/c2.py`:

````python
"""c2 (optimization): the Josephson current of a particle-hole symmetric
cluster runs complex although an exact local rotation makes it real.

With psi_n = (f_up, s_n f^dag_dn), s_n alternating along every hopping, the
hopping, the spin and (U/2)(n-1)^2 are invariant under a uniform charge
SU(2) rotation. The rotation about x by pi/2 (sigma_y -> sigma_z,
sigma_z -> -sigma_y) maps
  Delta f^dag_up f^dag_dn + h.c. -> Re(Delta) (pair + h.c.) - s_n Im(Delta) (N_n - 1)
and the bond current (i tD/2) sum_s (d^dag_s f_s - h.c.) ->
  (tD s_d/2) [(d^dag_up f^dag_dn + f^dag_up d^dag_dn) + h.c.],
both real. The proposed run is the same engine with real delta and
staggered onsite energies: same spectrum on every shell, same cut."""
import os, sys, time, warnings
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgpairing as npr, nrgspectral as ns, nrgsu2
warnings.simplefilter("ignore")
print("module", npr.__file__)
D, LAM = 1.0, 4.0


def level(U):
    cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2))
    cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]])
    nu, nd = cu.T @ cu, cd.T @ cd
    b = ns.dense_cluster_blocks(-U/2*(nu + nd) + U*nu @ nd, [cu], [cd],
                                v=0, v2=0, tips={"d": 0})
    return ns.fermion_impurity_shell(*b, parity=True)


def real_start(start, Dl, tD, eps0):
    """nrgpairing._junction_start in the rotated frame, s_d = +1 and the
    first site of each lead -1: a real shell with the rotated current."""
    K = len(Dl)
    labs, off, dim = sorted(start.E), {}, 0
    for lab in labs:
        off[lab] = dim
        dim += len(start.E[lab])
    Pc = np.diag(np.concatenate([np.full(len(start.E[l]), (-1.0)**(l[0] % 2))
                                 for l in labs]))
    cl, P4, I4 = ns._local_site(), np.diag([1.0, -1.0, -1.0, 1.0]), np.eye(4)

    def site(k, m):
        out = Pc
        for j in range(K):
            out = np.kron(out, P4 if j < k else (m if j == k else I4))
        return out

    def clus(M):
        return np.kron(M, np.eye(4**K))
    f = [{s: site(k, cl[s]) for s in (1, -1)} for k in range(K)]
    d = [{s: clus(npr._dense_blocks(Fc[s], off, dim)) for s in (1, -1)}
         for Fc in ns._baths(start)]
    H = clus(np.diag(np.concatenate([start.E[l] for l in labs])))
    obs = {}
    for k in range(K):
        n = f[k][1].T @ f[k][1] + f[k][-1].T @ f[k][-1]
        pr = f[k][1].T @ f[k][-1].T
        H = H + (eps0[k] + Dl[k].imag)*n + Dl[k].real*(pr + pr.T)
        for s in (1, -1):
            h = d[k][s].T @ f[k][s]
            H = H + tD[k]*(h + h.T)
        A = d[k][1].T @ f[k][-1].T + f[k][1].T @ d[k][-1].T
        obs["current_%d" % k] = 0.5*tD[k]*(A + A.T)
    labels = []
    for lab in labs:
        for _ in range(len(start.E[lab])):
            for a in np.ndindex(*([4]*K)):
                labels.append(ns._shifted(lab, (sum(ns._NLOC[x] for x in a),
                                                sum(ns._S2LOC[x] for x in a)), 2))
    Sd = clus(npr._dense_blocks({(up, lo): M for (lo, up), M in
                                 start.Sp.items()}, off, dim))
    Sd = Sd + sum(f[k][1].T @ f[k][-1] for k in range(K))
    return nrgsu2._dense_spin_shell(H, labels, f[0], {}, {}, Sd, D,
                                    dict(start.info), mod=2, c2=f[1], obs=obs)


def proposed(start, Dl, G, keep, T):
    """nrgpairing._junction_run with no tip, in the rotated frame."""
    Dl = np.asarray(Dl, dtype=complex)
    K, gap = len(Dl), float(np.min(np.abs(Dl)))
    stop = npr.STOP_GAP*gap
    if T > 0.0:
        stop = min(stop, T/100.0)
    n = npr._chain_length(stop, LAM, D)
    eps, t, chan, skw, step, chains = npr._junction_sites(
        K, n, LAM, D, 0.0, "zp", None, None)
    tD = np.array([ns.bath_hopping(g, D=D, Lambda=LAM, mesh="zp") for g in G])
    st = real_start(start, Dl, tD, [c[0][0] for c in chains])
    pos, stag = [0]*K, []
    for c in chan[K:]: # (-1)^n of the site in its own chain
        pos[c] += 1
        stag.append((-1.0)**pos[c])
    c = np.asarray(chan[K:], dtype=int)
    shift = np.array(stag)*Dl.imag[c]
    rest, delta = np.asarray(eps[K:]) + shift, Dl.real[c].copy()
    r = npr._engine(st, rest, np.asarray(t, dtype=float), "auto", "proposed",
                    gap, step_kw=dict(skw, channels=chan[K:]), keep=keep, T=T,
                    stop_omega=stop, delta=delta, keep0=None,
                    env_logz=npr.site_log_partition(rest, delta))
    E = float(r.E0[-1] - np.sum(shift[:r.nshells - 1]) - np.sum(Dl.imag))
    return (np.array([r.expectation["current_%d" % k] for k in range(K)]), E,
            bool(r.su2))


def present(start, amp, G, phi, keep, T):
    _, _, o = npr.josephson_current(start, amp, G, [phi], nz=1, D=D, keep=keep,
                                    T=T, keep_check=False, info=True)
    return o["current"][0], float(o["E_gs"][0, 0]), o["su2"]


def compare(start, G, phi, keep, T, tag):
    a, Ea, sa = present(start, (0.1, 0.1), G, phi, keep, T)
    b, Eb, sb = proposed(start, (0.1, 0.1*np.exp(1j*phi)), G, keep, T)
    dI = float(np.max(np.abs(a - b)))/float(np.max(np.abs(a)))
    print("%s keep %d T %g phi %g: I present %s proposed %s rel diff %.2e; "
          "dE %.2e; su2 %s %s" % (tag, keep, T, phi, a, b, dI, abs(Ea - Eb),
                                  sa, sb))
    return dI


G = (0.02, 0.03)
st = level(0.25)
diffs = [compare(level(0.0), G, 1.0, 200, 0.0, "U=0"),
         compare(st, G, 2.0, 200, 0.0, "U=0.25"),
         compare(st, G, 0.7, 200, 0.02, "U=0.25")] # also the warm-up
keep, phi = 600, 1.3
spent = [0.0]
engine = npr._engine


def timed(*a, **k):
    t0 = time.perf_counter()
    try:
        return engine(*a, **k)
    finally:
        spent[0] += time.perf_counter() - t0


npr._engine = timed
old, new, share = [], [], []
for _ in range(3):
    spent[0] = 0.0
    t0 = time.perf_counter()
    a = present(st, (0.1, 0.1), G, phi, keep, 0.0)
    old.append(time.perf_counter() - t0)
    share.append(spent[0]/old[-1])
    t0 = time.perf_counter()
    b = proposed(st, (0.1, 0.1*np.exp(1j*phi)), G, keep, 0.0)
    new.append(time.perf_counter() - t0)
npr._engine = engine
diffs.append(float(np.max(np.abs(a[0] - b[0])))/float(np.max(np.abs(a[0]))))
ratio = min(old)/min(new)
print("keep %d: present best %.3f s, proposed best %.3f s, ratio %.2f"
      % (keep, min(old), min(new), ratio))
print("share of the engine in the present call: %.3f" % min(share))
print("max relative difference of the currents: %.2e" % max(diffs))
print("bound: ratio >= 1.3 and difference <= 1e-6 (BUG = optimization holds)")
print("VERDICT:", "BUG" if ratio >= 1.3 and max(diffs) <= 1e-6 else "OK")
````
Observed:

````
module <src>/dmrgpy/nrgpairing.py
U=0 keep 200 T 0 phi 1: I present [-0.00599524  0.00651497] proposed [-0.00599524  0.00651497] rel diff 5.99e-15; dE 3.55e-15; su2 True True
U=0.25 keep 200 T 0 phi 2: I present [ 0.00086712 -0.00072421] proposed [ 0.00086712 -0.00072421] rel diff 1.05e-13; dE 2.66e-15; su2 True True
U=0.25 keep 200 T 0.02 phi 0.7: I present [ 3.36638381e-05 -9.05100795e-05] proposed [ 3.36638381e-05 -9.05100795e-05] rel diff 1.63e-12; dE 1.78e-15; su2 True True
keep 600: present best 1.539 s, proposed best 0.650 s, ratio 2.37
share of the engine in the present call: 0.996
max relative difference of the currents: 1.63e-12
bound: ratio >= 1.3 and difference <= 1e-6 (BUG = optimization holds)
VERDICT: BUG
````
**Reader**: compared the committed pass with the complex one: the
current agrees to 3.2e-16 and the energies to 2.7e-15. The reader also
made the test check that one of its two passes is real and the other
complex, since it would otherwise compare a route with itself.

### 10. A Josephson current that is zero by symmetry is reported as not converged: `current_sum` is 0.955 at currents of 1e-17

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nrgpairing`

**Status**: FIXED in 7f66c785. Below `CURRENT_ZERO`, 1e-12 of the
largest coupling of a lead, a current counts as zero. For phases 0 and
pi `current_sum` and `converged` go from values such as 0.955 and False
to 0 and True. The currents themselves do not change
(`tests/test_audit_2026_12_23_nrgside.py::test_a_current_that_vanishes_is_converged`,
`tests/test_audit_2026_12_23_nrgside.py::test_a_truncated_current_still_fails_its_check`).

**Where**: `src/dmrgpy/nrgpairing.py:2177-2198` (`_junction_fields`),
`:2159-2165` (the warning)

The certificate is the sum of the currents of the leads over the largest
one. When every current vanishes this is a ratio of two rounding errors,
and the warning tells the user to raise `keep`, which does not help.

Repro, `nrgpairing/c3.py`:

````python
"""c3: the certificate current_sum is |sum of the lead currents| over the
largest of them, with no absolute scale. Where the exact current is zero by
symmetry (phase difference pi, a phase common to all leads, one lead) it is
the ratio of two roundings: the call warns "raise keep" and
josephson_current reports converged=False on an untruncated, exact run.
Reference: I = dE/dphi = 0 exactly there, E(phi) being even about 0 and pi
(checked with the BdG ground energy of the same chains at U = 0)."""
import os, sys, warnings
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgpairing, nrgspectral
print("module", nrgpairing.__file__)
EPSD, G = -0.05, (0.02, 0.03) # a free level off its symmetric point


def shell(K):
    cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2))
    cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]])
    kw = {} if K == 1 else dict(v2=0)
    b = nrgspectral.dense_cluster_blocks(EPSD*(cu.T @ cu + cd.T @ cd), [cu],
                                         [cd], v=0, tips={"d": 0}, **kw)
    return nrgspectral.fermion_impurity_shell(*b, parity=True)


def bdg_energy(chains, tDs, Dl):
    N = 1 + sum(len(e) for e, t in chains)
    h, P = np.zeros((N, N)), np.zeros(N, dtype=complex)
    h[0, 0], o = EPSD, 1
    for (e, t), tD, x in zip(chains, tDs, Dl):
        m = len(e)
        h[np.arange(o, o + m), np.arange(o, o + m)] = e
        h[0, o] = h[o, 0] = tD
        for k in range(m - 1):
            h[o + k, o + k + 1] = h[o + k + 1, o + k] = t[k]
        P[o:o + m] = x
        o += m
    E = np.linalg.eigvalsh(np.block([[h, np.diag(P)], [np.diag(P.conj()), -h.T]]))
    return float(np.sum(E[E < 0.0]) + np.trace(h))


bad = 0
for name, K, Dl in (("phase pi", 2, (0.1, 0.1*np.exp(1j*np.pi))),
                    ("common phase", 2, (0.1*np.exp(0.9j), 0.07*np.exp(0.9j))),
                    ("one lead", 1, (0.1*np.exp(0.9j),)),
                    ("phase 1 (control)", 2, (0.1, 0.1*np.exp(1j)))):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, _, inf = nrgpairing.junction_poles(shell(K), Dl, G[:K], n=2, D=1.0,
                                              keep=None, stop_gap=1e-9)
    hit = any("currents of the leads" in str(w.message) for w in rec)
    ref = []
    for c in range(K):
        E = []
        for h in (-1e-4, 1e-4):
            x = np.array(Dl, dtype=complex)
            x[c] *= np.exp(1j*h)
            E.append(bdg_energy(inf["chains"], inf["leads"]["tD"], x))
        ref.append((E[1] - E[0])/2e-4)
    size = float(np.max(np.abs(inf["current"])))
    print("%s: current %s, BdG %s, current_sum %.3g, warned %s"
          % (name, inf["current"], np.array(ref), inf["current_sum"], hit))
    if hit and size < 1e-12:
        bad += 1
with warnings.catch_warnings(record=True) as rec:
    warnings.simplefilter("always")
    _, I, out = nrgpairing.josephson_current(shell(2), (0.1, 0.1), G,
                                             [0.0, np.pi], nz=1, n=2, D=1.0,
                                             keep=None, info=True)
print("josephson_current at phases 0 and pi, untruncated: I %s, current_sum "
      "%.3g, converged %s" % (I, out["current_sum"], out["converged"]))
if not out["converged"] and np.max(np.abs(I)) < 1e-12:
    bad += 1
print("bound: an exact run whose currents are below 1e-12 must not warn nor "
      "report converged=False; violations: %d" % bad)
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
module <src>/dmrgpy/nrgpairing.py
phase pi: current [ 3.06448311e-17 -1.37566288e-18], BdG [0. 0.], current_sum 0.955, warned True
common phase: current [-3.51674480e-17  1.19479065e-17], BdG [2.22044605e-12 2.22044605e-12], current_sum 0.66, warned True
one lead: current [5.52482832e-18], BdG [1.11022302e-12], current_sum 1, warned True
phase 1 (control): current [-0.01087259  0.01087259], BdG [-0.01087259  0.01087259], current_sum 5.11e-15, warned False
josephson_current at phases 0 and pi, untruncated: I [ 0.00000000e+00 -1.37566288e-18], current_sum 0.955, converged False
bound: an exact run whose currents are below 1e-12 must not warn nor report converged=False; violations: 4
VERDICT: BUG
````
### 11. `ysr.tip_convolution` samples the inverse square root edge of a superconducting tip on the energy grid: the curve of the guide is 0.20 of its peak off, and another gap 1.73

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ysrkernel`

**Status**: FIXED in 7f66c785. The density of the tip is integrated
exactly on each cell of the grid, against a spline of the sample
spectrum. NUMBERS CHANGE for every curve with a superconducting tip: the
error went from 0.1965 (the chain of the guide) and 1.73 (a gap of
0.1024) to 4.8e-3 to 6.2e-3 at a step dw = delta/2, 5.0e-4 to 5.7e-4 at
delta/4 and at most 4.5e-5 at delta/8, for a tip without broadening.
With dw = delta it is 0.11 to 0.15, so the grid still has to resolve the
lines of the sample
(`tests/test_audit_2026_12_23_nrgside.py::test_tip_convolution_is_the_integral_over_the_bcs_edge`,
`tests/test_audit_2026_12_23_nrgside.py::test_a_flat_sample_gives_the_density_of_the_tip`).

**Where**: `src/dmrgpy/ysr.py:1897-1937` (`bcs_dos`, `tip_convolution`)

The density of states of the tip diverges at its gap. A sum over the
grid then depends on where the gap falls between two points, and it does
not improve with the step: at delta/64 the error was still 0.14. For
biases halfway between two grid points the edge can hit a point, and the
peak came out 4e6 times too large. The older test in
`tests/test_audit_2026_12_13_ysr.py` compared with the same sum, and it
now compares with the integral.

Repro, `ysrkernel/c1.py`:

````python
"""ysr.tip_convolution at its default gamma=0 samples the 1/sqrt edge of the
BCS density of the tip at the grid points. Reference: the same integral
I(V) = int dw rho_tip(w - V) A(w) [theta(V-w) - theta(-w)]
with w = V -+ Dt cosh(u), which removes the edge (Gauss-Legendre), and the
same finite difference of step dw as tip_convolution, so that only the
quadrature differs."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import zaverage
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

X0, W0 = np.polynomial.legendre.leggauss(12)


def lorentz(om, wt, delta):
    om, wt = np.asarray(om, float), np.asarray(wt, float)
    return lambda w: np.sum(wt*delta/np.pi/((np.asarray(w)[..., None] - om)**2
                                            + delta**2), axis=-1)


def current_exact(A, Dt, V, panels=300):
    """V > 0: w runs over 0..V-Dt; V < 0: over V+Dt..0, with a minus."""
    if abs(V) <= Dt:
        return 0.0
    s = 1.0 if V > 0 else -1.0
    e = np.linspace(0.0, np.arccosh(abs(V)/Dt), panels + 1)
    u = (0.5*(e[1:] + e[:-1])[:, None] + 0.5*np.diff(e)[:, None]*X0).ravel()
    q = (0.5*np.diff(e)[:, None]*W0).ravel()
    return s*np.sum(q*A(V - s*Dt*np.cosh(u))*Dt*np.cosh(u))


def reference(A, Dt, Vs, h):
    return np.array([(current_exact(A, Dt, V + h/2)
                      - current_exact(A, Dt, V - h/2))/h for V in Vs])


def edge(x, D, gamma=0.0):
    """int rho_tip, odd in x: the primitive of the BCS/Dynes density."""
    if gamma == 0.0:
        return np.sign(x)*np.sqrt(np.maximum(x*x - D*D, 0.0))
    z = np.abs(x) + 1j*gamma
    return np.sign(x)*np.abs(np.real(np.sqrt(z*z - D*D)))


def fixed(es, A, Dt, Vs):
    """The proposed cure: rho_tip averaged over each grid cell, exactly."""
    dw = es[1] - es[0]
    def cur(V):
        rho = edge(es - V + dw/2, Dt) - edge(es - V - dw/2, Dt)
        occ = (es < V).astype(float) - ((es < 0.0) + 0.5*(es == 0.0))
        return np.sum(rho*A*occ)
    return np.array([(cur(V + dw/2) - cur(V - dw/2))/dw for V in Vs])


def show(tag, es, Af, Dt, Vs):
    dw = es[1] - es[0]
    got = ysr.tip_convolution(es, Af(es), Dt, Vs=Vs)[1]
    ref = reference(Af, Dt, Vs, dw)
    fx = fixed(es, Af(es), Dt, Vs)
    pk = np.max(np.abs(ref))
    e, f = np.max(np.abs(got - ref))/pk, np.max(np.abs(fx - ref))/pk
    k = int(np.argmax(np.abs(got - ref)))
    print("%-42s peak ref %10.4f got %12.5g | max err/peak now %.3e "
          "(V=%+.4f) cell-averaged %.3e" % (tag, pk, np.max(np.abs(got)), e,
                                            Vs[k], f))
    return e, f


errs = {}
# 1. the chain and the call of the user guide (superconductors.md)
fc = ysr.kondo_chain(4, J=0.6, Delta=0.1, itensor_version="python")
fc.maxm, fc.nsweeps = 60, 15
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    p = zaverage.stm_poles(fc, U=0.3)
delta = 0.01
Ag = lorentz(p["omega"], p["weight"], delta)
es = np.linspace(-0.6, 0.6, 241)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    dI = ysr.get_stm_spectrum(fc, es, delta=delta, U=0.3)[1]
print("get_stm_spectrum against its poles, max diff/peak: %.2e"
      % (np.max(np.abs(dI - Ag(es)))/np.max(dI)))
Vs = es[np.abs(es) < 0.4]
errs["guide"] = show("guide chain, dw=delta/2, Dt=0.1", es, Ag, 0.1, Vs)
# 2. two YSR peaks (weights 0.2 and 1), other tip gaps on the same grid
Ay = lorentz([0.095, -0.095], [0.2, 1.0], delta)
for Dt in (0.1, 0.101, 0.102, 0.1024):
    errs["Dt%g" % Dt] = show("YSR peaks, dw=delta/2, Dt=%g" % Dt, es, Ay, Dt, Vs)
# 3. a grid finer than any structure: the error falls as sqrt(dw) only
for m in (2, 8, 32):
    e = np.linspace(-0.6, 0.6, 240*m + 1)
    errs["m%d" % m] = show("YSR peaks, Dt=0.1, dw=delta/%d" % (2*m), e, Ay, 0.1,
                           Vs[::4])
# 4. biases at the half points of the grid: es - V -+ dw/2 hits the edge to
#    rounding, where rho_tip is 1e7 to 1e8
Vh = np.linspace(-0.4, 0.4, 321)
errs["half"] = show("YSR peaks, Dt=0.1, Vs step dw/2", es, Ay, 0.1, Vh)
errs["halfgap"] = show("YSR peaks, Dt=0.1025 (20.5 dw), Vs=es", es, Ay, 0.1025, Vs)
bad = errs["guide"][0] > 0.05 or errs["half"][0] > 1.0
print("bounds: guide call off by > 5%% of the peak: %s; half-step biases off by "
      "> the peak: %s" % (errs["guide"][0] > 0.05, errs["half"][0] > 1.0))
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
get_stm_spectrum against its poles, max diff/peak: 2.62e-14
guide chain, dw=delta/2, Dt=0.1            peak ref     8.2165 got        7.132 | max err/peak now 1.965e-01 (V=-0.2000) cell-averaged 1.577e-01
YSR peaks, dw=delta/2, Dt=0.1              peak ref    96.2189 got        84.66 | max err/peak now 1.986e-01 (V=-0.2000) cell-averaged 1.569e-01
YSR peaks, dw=delta/2, Dt=0.101            peak ref    91.6740 got       95.729 | max err/peak now 4.778e-02 (V=-0.1950) cell-averaged 4.580e-02
YSR peaks, dw=delta/2, Dt=0.102            peak ref    97.8536 got       135.11 | max err/peak now 5.035e-01 (V=-0.1900) cell-averaged 3.559e-02
YSR peaks, dw=delta/2, Dt=0.1024           peak ref    99.5240 got        255.5 | max err/peak now 1.730e+00 (V=-0.1900) cell-averaged 5.586e-02
YSR peaks, Dt=0.1, dw=delta/4              peak ref    37.5156 got       31.217 | max err/peak now 3.668e-01 (V=-0.2000) cell-averaged 5.307e-02
YSR peaks, Dt=0.1, dw=delta/16             peak ref    37.3972 got       34.319 | max err/peak now 1.845e-01 (V=-0.2000) cell-averaged 4.184e-02
YSR peaks, Dt=0.1, dw=delta/64             peak ref    37.3898 got       35.859 | max err/peak now 1.418e-01 (V=-0.1000) cell-averaged 8.314e-02
YSR peaks, Dt=0.1, Vs step dw/2            peak ref    98.7463 got   4.0534e+08 | max err/peak now 4.105e+06 (V=-0.2025) cell-averaged 1.529e-01
YSR peaks, Dt=0.1025 (20.5 dw), Vs=es      peak ref    99.8579 got   1.2023e+08 | max err/peak now 1.204e+06 (V=-0.1800) cell-averaged 5.995e-02
bounds: guide call off by > 5% of the peak: True; half-step biases off by > the peak: True
VERDICT: BUG
````
**Reader**: tried a sample with a hard gap and no broadening. A plain
spline undershoots below zero next to the gap and gives a negative dI/dV
there. The committed code takes a straight line on those cells.

### 12. The thermal convolution samples wide poles on 64 points per T as well: a split grid is 2.1 times faster in the kernel, but only 1.13 in the whole call

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ysrkernel`

**Status**: OPEN, not taken. The whole call gains 1.13 (adaptive
broadening) and 1.09 (fixed kernel), which does not pay for a second
grid

**Where**: `src/dmrgpy/nrgspectral.py:3903-3955` (`thermal_didv`,
`_tip_convolution`), `src/dmrgpy/ysrtk/sparsekernel.py:31-77`

Only the poles narrower than T need the fine grid. With two grids the
kernel gains 2.11 and 1.27, with the same curve to 1.7e-15. The kernel
is 22 and 38 percent of the call.

Repro, `ysrkernel/c2.py`:

````python
"""OPTIMIZATION. nrgspectral._tip_convolution (all of dI/dV at T > 0) samples
A_b of every pole on 64 points per T. Only the poles whose line is narrower
than about T/4 need that; -f' itself and any wider line are summed exactly
(aliasing exp(-39)) with 8 points per T. The split below is timed against
the present code on the real poles of a default-type impurity_didv call."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, time, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral as ns
print("module", ns.__file__)

old_conv, old_thermal = ns._tip_convolution, ns.thermal_didv
COARSE = 8


def split_conv(V, g, omega, weight, T, kw):
    """_tip_convolution with the wide poles on a coarse grid."""
    omega, weight = np.asarray(omega, float), np.asarray(weight, float)
    b, w0, sens = kw["b"], kw["omega0"], kw["sens"]
    a = np.abs(omega)
    bk = (np.full(len(a), float(b)) if sens is None else
          ns.adaptive_widths(b, sens, omega, w0, kw["b_min"]))
    # the steep low side of a log-Gaussian, 3 widths down, still above T/4
    wide = (a >= w0) & (bk*a*np.exp(-3.0*bk) >= 0.25*T)
    out = np.zeros((len(V),) + weight.shape[1:])
    P = ns.THERMAL_POINTS
    for sel, pts in ((~wide, P), (wide, COARSE)):
        if not np.any(sel):
            continue
        k = dict(kw, sens=None if sens is None else np.asarray(sens)[sel])
        ns.THERMAL_POINTS = pts
        try:
            out = out + old_conv(V, None, omega[sel], weight[sel], T, k)
        finally:
            ns.THERMAL_POINTS = P
    return out


def level(ed, U):
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    cu, cd = np.kron(a, I), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        ed*(nu + nd) + U*nu @ nd, [cu], [cd]))


Gamma = 0.01
T = Gamma/2
es = np.linspace(-0.2, 0.2, 201)
calls, spent = [], [0.0]


def rec(*args, **kwargs):
    t = time.perf_counter()
    r = old_thermal(*args, **kwargs)
    spent[0] += time.perf_counter() - t
    calls.append((args, kwargs))
    return r


warnings.simplefilter("ignore")
# warm up (numba, caches)
ns.impurity_didv(es[::10], level(-0.05, 0.1), Gamma, T, nz=2, D=1.0, keep=60)
worst, ok = 0.0, True
for tag, ad, nz in (("adaptive (default)", "auto", 2), ("fixed kernel", False, 2)):
    calls.clear()
    spent[0] = 0.0
    ns.thermal_didv = rec
    t = time.perf_counter()
    ns.impurity_didv(es, level(-0.05, 0.1), Gamma, T, nz=nz, D=1.0, keep=1000,
                     adaptive=ad)
    whole = time.perf_counter() - t
    ns.thermal_didv = old_thermal
    run = {}
    for name, f in (("old", old_conv), ("new", split_conv)):
        ns._tip_convolution = f
        best = np.inf
        for _ in range(3):
            t = time.perf_counter()
            res = [old_thermal(*a, **k) for a, k in calls]
            best = min(best, time.perf_counter() - t)
        run[name] = (best, res)
        ns._tip_convolution = old_conv
    d = max(np.max(np.abs(x - y))/np.max(np.abs(x))
            for x, y in zip(run["old"][1], run["new"][1]))
    to, tn = run["old"][0], run["new"][0]
    print("%-20s calls %d, poles %s" % (tag, len(calls),
                                        [len(a[1]) for a, _ in calls][:4]))
    print("   whole call %.2f s, thermal_didv %.2f s = %.0f%% of it"
          % (whole, spent[0], 100*spent[0]/whole))
    print("   thermal_didv: present %.3f s, split grid %.3f s, ratio %.2f; "
          "max diff/peak %.2e" % (to, tn, to/tn, d))
    print("   whole call with the split: ratio %.2f"
          % (whole/(whole - spent[0] + tn*spent[0]/to)))
    worst = max(worst, d)
    if tag.startswith("adaptive"):
        gain = to/tn
print("bounds: ratio of the default route >= 1.3 and curves within 1e-10 of the "
      "peak (BUG here means: the optimization is worth taking)")
print("VERDICT:", "BUG" if gain >= 1.3 and worst < 1e-10 else "OK")
````
Observed:

````
module <src>/dmrgpy/nrgspectral.py
adaptive (default)   calls 2, poles [43590, 50466]
   whole call 7.85 s, thermal_didv 1.73 s = 22% of it
   thermal_didv: present 1.733 s, split grid 0.821 s, ratio 2.11; max diff/peak 1.69e-15
   whole call with the split: ratio 1.13
fixed kernel         calls 2, poles [3209, 3231]
   whole call 4.26 s, thermal_didv 1.60 s = 38% of it
   thermal_didv: present 1.713 s, split grid 1.347 s, ratio 1.27; max diff/peak 2.79e-16
   whole call with the split: ratio 1.09
bounds: ratio of the default route >= 1.3 and curves within 1e-10 of the peak (BUG here means: the optimization is worth taking)
VERDICT: BUG
````
### 13. dI/dV at T > 0 loses the weight of the poles when `omega0` is well below T: a single pole at T/1000 gives 0 to 0.89 of its closed form

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `ysrkernel`

**Status**: FIXED in 9dd9de56. `_line_poles` finds the poles narrower
than `THERMAL_LINE = 1.25` steps of the grid, and they enter as exact
lines through the Fermi function of the tip. NUMBERS CHANGE only for
`omega0` given well below T: the error of a pole at zero energy at
`omega0 = T/1000` went from 1.0 to 1.2e-7
(`tests/test_audit_2026_12_23_nrgflip.py::test_a_narrow_pole_through_the_fermi_function_of_the_tip`,
`tests/test_audit_2026_12_23_nrgflip.py::test_a_pole_with_a_wide_gaussian_share_is_not_a_line`).

**Where**: `src/dmrgpy/nrgspectral.py:3897-3955` (`thermal_didv`,
`_tip_convolution`, the step T/64)

The grid has a step of T/64 for any width, so a narrower line falls
between two points. In the public `impurity_didv` the same setting moved
the curve by 0.1075 of the peak, against 0.034 at the default. The
default `omega0` is not affected.

Repro, `ysrkernel/c3.py`:

````python
"""dI/dV at T > 0 with omega0 well below T: nrgspectral._tip_convolution sums
A_b on a fixed grid of step T/64 whatever omega0 is, so a line narrower than
the step falls between the points. Reference: a resonant level at the Fermi
level with Gamma << T, whose dI/dV is its Lorentzian seen through -f'
(quadrature in the angle), and the closed form -f'(w_k - V) of single poles."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import nrgspectral as ns
print("module", ns.__file__)


def mdf(x, T):
    return 1.0/(4*T*np.cosh(np.clip(x/(2*T), -300, 300))**2)


print("single pole of weight 1, T = 1, b = 0.15, V = 0: dI/dV / closed form")
for w in (0.0, 0.003, 0.01, 0.015, 0.02):
    row = [ns.thermal_didv(np.array([0.0]), np.array([w]), np.array([1.0]),
                           1.0, b=0.15, omega0=o)[0]/mdf(w, 1.0)
           for o in (0.25, 1e-2, 1e-3)]
    print("   w = %-6g omega0 = T/4: %.4f   T/100: %.4f   T/1000: %.4f"
          % ((w,) + tuple(row)))

a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
cu, cd = np.kron(a, I), np.kron(Z, a)
start = ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
    np.zeros((4, 4)), [cu], [cd])) # U = 0, level at the Fermi level
T, Gamma = 1e-3, 2e-5
es = np.linspace(-5*T, 5*T, 21)
th = (np.arange(40001) + 0.5)/40001*np.pi - np.pi/2
exact = 2.0*np.array([np.mean(mdf(Gamma*np.tan(th) - V, T)) for V in es])
pk = np.max(exact)
err = {}
for ad in (False, "auto"):
    for lab, o in (("T/4 (default)", None), ("T/100", T/100), ("T/1000", T/1000)):
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            _, out, info = ns.impurity_didv(es, start, Gamma, T, nz=4, n=36,
                                            Lambda=2.5, D=1.0, keep=128, su2=False, stop_omega=T/1000,
                                            omega0=o, adaptive=ad)
        A = next(iter(out.values()))
        err[ad, lab] = np.max(np.abs(A - exact))/pk
        said = [str(x.message)[:110] for x in rec
                if issubclass(x.category, RuntimeWarning)]
        print("impurity_didv adaptive=%-5s omega0=%-13s dI/dV(0) %.4g exact "
              "%.4g, max err/peak %.3e, comb %s" % (ad, lab, A[10], exact[10],
                                                   err[ad, lab], info["comb"]))
        for s in said:
            print("      warned:", s)
base = max(err[ad, "T/4 (default)"] for ad in (False, "auto"))
worst = max(err[ad, "T/1000"] for ad in (False, "auto"))
print("bounds: default within 5%% of the peak (%.3e), omega0 = T/1000 off by "
      "more than 10%% (%.3e)" % (base, worst))
print("VERDICT:", "BUG" if base < 0.05 and worst > 0.10 else "OK")
````
Observed:

````
<scratch>/hunt/ysrkernel/c3.py:30: ExperimentalWarning: dense_cluster_blocks() is experimental (capability 'stm.nrg_cluster'): its validation tests (ED on two models and a second MPS backend at a larger size) are not written down yet, so ch
  start = ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
module <src>/dmrgpy/nrgspectral.py
single pole of weight 1, T = 1, b = 0.15, V = 0: dI/dV / closed form
   w = 0      omega0 = T/4: 0.9923   T/100: 0.9649   T/1000: 0.0000
   w = 0.003  omega0 = T/4: 0.9923   T/100: 0.9875   T/1000: 0.0000
   w = 0.01   omega0 = T/4: 0.9923   T/100: 0.4425   T/1000: 0.4425
   w = 0.015  omega0 = T/4: 0.9923   T/100: 0.0004   T/1000: 0.0004
   w = 0.02   omega0 = T/4: 0.9923   T/100: 0.8861   T/1000: 0.8861
impurity_didv adaptive=False omega0=T/4 (default) dI/dV(0) 477.8 exact 494.6, max err/peak 3.405e-02, comb {'d_up': 0.004645529918689223}
impurity_didv adaptive=False omega0=T/100         dI/dV(0) 469.8 exact 494.6, max err/peak 5.009e-02, comb {'d_up': 0.008600579931737325}
impurity_didv adaptive=False omega0=T/1000        dI/dV(0) 457.5 exact 494.6, max err/peak 7.503e-02, comb {'d_up': 0.005900820906332409}
impurity_didv adaptive=auto  omega0=T/4 (default) dI/dV(0) 477.8 exact 494.6, max err/peak 3.407e-02, comb {'d_up': 0.38327639931238355}
      warned: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.383 of the maximum (d_up); raise nz at
impurity_didv adaptive=auto  omega0=T/100         dI/dV(0) 475.5 exact 494.6, max err/peak 3.871e-02, comb {'d_up': 0.8885146098046832}
      warned: impurity_didv: the comb of the twist average (halves at 2b) is up to 0.889 of the maximum (d_up); raise nz at
impurity_didv adaptive=auto  omega0=T/1000        dI/dV(0) 441.5 exact 494.6, max err/peak 1.075e-01, comb {'d_up': 2.456700343353116}
      warned: impurity_didv: the comb of the twist average (halves at 2b) is up to 2.46 of the maximum (d_up); raise nz at t
bounds: default within 5% of the peak (3.407e-02), omega0 = T/1000 off by more than 10% (1.075e-01)
VERDICT: BUG
````
**Reader**: found that the first form of the fix also took poles whose
Gaussian part is wide, with an error of 3.7e-2 at `omega0 = T/4` and b =
1. `THERMAL_SPAN = 0.1` was added for them, and the error there is now
2.4e-4.

### 14. The NRG tail of a DMRG head keeps the Hamiltonian of the builder after `set_hamiltonian`: dI/dV 5.57 instead of 0.80 in a small field, with no word about it

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgmps`

**Status**: FIXED in 7f66c785. `head_tail_poles` and
`get_stm_spectrum(submode="NRG")` call `check_built_hamiltonian` and
raise `ValueError`, as the exact head already did
(`tests/test_audit_2026_12_23_nrgside.py::test_a_dmrg_head_refuses_a_hamiltonian_its_tail_does_not_know`).

**Where**: `src/dmrgpy/nrgmps.py:128` (`head_state`), `:1012` and
`:1056` (`handover_shell`), `:1112` (`tail_chain`), `:1364`
(`head_tail_poles`), `:1725` (the check of the exact head only)

The head is solved with the Hamiltonian set on the chain. The tail takes
the field and the Wilson chain from what the builder recorded. When the
user adds a field by hand the two do not belong to the same problem. For
B = 0.05 the curve reads 1.906 instead of 0.265 at 2.5e-3, and a warning
about the spin flip appears. For B = 2e-8 it reads 5.567 instead of
0.7985 at 1e-9, and for a potential on a Wilson site it is 0.204 off,
and in these two cases nothing tells the user about the field or the
potential.

Repro, `nrgmps/c1.py`:

````python
"""c1: get_stm_spectrum(submode="NRG") with its default DMRG head and nz = 1
on a chain whose Hamiltonian was changed with set_hamiltonian.

development.md says this route needs no check of the built Hamiltonian since
it "solves the chain's own H". The hand-over and the tail read the record of
the builder too (fc.B_imp, fc.wilson_params). Every row compares two chains
with the SAME Hamiltonian (their difference is zero in canonical form):
`built` has the term from the builder, `hand` gets it by set_hamiltonian.

Rows 1, 2: a field B on the Kondo spin. B_imp = 0 on `hand` turns on the
average of the (Q,2Sz) and (Q,-2Sz) levels, which erases the Zeeman
splitting. Third reference: head="exact" on `built`. Row 1 (B = 0.05) is
expected to print the warning of the flip probe; row 2 (B = 2e-8, below the
relative bound 1e-7 of that probe) is not.
Row 3: a potential on the Wilson site 3, past the hand-over at k0 = 1. The
tail chain is rebuilt from the record, so the term is dropped there.
The verdict is read on the rows with no warning of the flip."""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import sys
import time
import warnings
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import ysr, nrgmps, nrgspectral

N, UPEN, KEEP = 6, 3.0, 200


def chain(JK, B=0.0, **kw):
    np.random.seed(1)
    fc = ysr.spin_chain_on_metal(1, N, JK=JK, B=B, Lambda=4.0, Upen=UPEN,
                                 itensor_version="python", **kw)
    fc.maxm, fc.nsweeps = 64, 12
    return fc


def record(f):
    """(result, messages, seconds) of f()"""
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = f()
    msg = sorted(set(str(w.message) for w in wl
                     if "Experimental" not in type(w.message).__name__))
    return out, msg, time.time() - t0


def public(fc, es, **kw):
    return lambda: np.asarray(ysr.get_stm_spectrum(
        fc, es, submode="NRG", keep=KEEP, **kw)[1])


rows = [] # (name, valid, distance of hand, distance of built, silent)


def report(name, es, curves, msgs, same, ref, low):
    print("\n%s; same Hamiltonian: %s" % (name, same))
    print("  %-22s" % "w", "  ".join("%10.2e" % x for x in es))
    for k, A in curves.items():
        print("  %-22s" % k, "  ".join("%10.3e" % x for x in A))
    for k, m in msgs.items():
        for x in m:
            print("  warning (%s): %s" % (k, x[:260]))
    scale = np.max(np.abs(curves[ref]))
    d = lambda k: float(np.max(np.abs(curves[k] - curves[ref])[low])/scale)
    silent = not any("flip" in x or "field" in x for x in msgs["hand"])
    base = max(d(k) for k in curves if k not in ("hand", ref)) \
        if len(curves) > 2 else 0.0
    print("  largest distance to %s: hand %.3f, the other reference %.3f; "
          "hand warns of the flip: %s" % (ref, d("hand"), base, not silent),
          flush=True)
    rows.append((name, bool(same) and base < 0.15, d("hand"), base, silent))


for JK, B in ((0.4, 0.05), (0.1, 2e-8)):
    built, hand = chain(JK, B), chain(JK)
    hand.set_hamiltonian(hand.hamiltonian + B*hand.Sz[0])
    same = (hand.hamiltonian - built.hamiltonian).is_zero()
    es = np.array([-10.0, -0.1, -0.05, 0.05, 0.1, 10.0])*B
    Ab, mb, tb = record(public(built, es, nkry=10))
    Ah, mh, th = record(public(hand, es, nkry=10))
    Ae, me, te = record(public(built, es, head="exact"))
    print("seconds: built %.1f, hand %.1f, exact %.1f" % (tb, th, te))
    report("field B = %g, JK = %g" % (B, JK), es,
           {"exact": Ae, "built": Ab, "hand": Ah},
           {"built": mb, "hand": mh, "exact": me}, same, "exact",
           np.abs(es) < 0.5*B)

# the potential V on the Wilson site 3: in `built` it is in the Wilson chain
# of the head and in the tail chain, both given by hand
JK, V, K = 0.4, 0.1, 3
hand = chain(JK)
eps, t = (np.array(x) for x in nrgmps.tail_chain(hand))
s = 1 + K # one spin, then the Wilson sites
hand.set_hamiltonian(hand.hamiltonian + V*(hand.Nup[s] + hand.Ndn[s]))
eps2 = eps.copy()
eps2[K] += V
built = chain(JK, wilson=(eps2[:N], t[:N-1]))
same = (hand.hamiltonian - built.hamiltonian).is_zero()
es = np.array([-1e-2, -1e-3, -1e-4, 1e-4, 1e-3, 1e-2])


def tail_curve(fc, **kw):
    r = nrgmps.head_tail_poles(fc, k0=1, keep=KEEP, nkry=10, **kw)
    return nrgspectral.curve(es, r.omega, r.weight, b=0.8, omega_N=r.omega_N,
                             floor=1e-6)


Ab, mb, tb = record(lambda: tail_curve(built, wilson_tail=(eps2, t)))
Ah, mh, th = record(lambda: tail_curve(hand))
Ap, mp, tp = record(public(hand, es, nkry=10))
print("seconds: built %.1f, hand %.1f, public %.1f" % (tb, th, tp))
print("  the public call on `hand`:", "  ".join("%10.3e" % x for x in Ap))
report("potential V = %g on the Wilson site %d, JK = %g" % (V, K, JK), es,
       {"built": Ab, "hand": Ah}, {"built": mb, "hand": mh}, same, "built",
       np.abs(es) > 0.0)

print()
hit = False
for name, valid, dh, base, silent in rows:
    wrong = valid and dh > 0.3 and dh > 3*base
    print("%s: references agree %s, wrong %s, silent %s"
          % (name, valid, wrong, silent))
    hit = hit or (wrong and silent)
print("VERDICT:", "BUG" if hit else "OK")
````
Observed:

````
seconds: built 4.4, hand 2.8, exact 0.4

field B = 0.05, JK = 0.4; same Hamiltonian: True
  w                       -5.00e-01   -5.00e-03   -2.50e-03    2.50e-03    5.00e-03    5.00e-01
  exact                   1.974e-01   2.481e-01   2.649e-01   2.649e-01   2.481e-01   1.974e-01
  built                   1.974e-01   2.481e-01   2.649e-01   2.649e-01   2.481e-01   1.974e-01
  hand                    1.973e-01   1.496e+00   1.906e+00   1.906e+00   1.496e+00   1.973e-01
  warning (built): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.167 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkry
  warning (built): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  warning (hand): _joined_basis: on a probe basis the operator differs by 4.76e-03 from the image under the spin flip R = exp(-i pi S^y_tot) it was given, or from its transpose (largest probe block 2.05e+00), so it does not have that image 
  warning (hand): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.208 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkry=
  warning (hand): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  largest distance to exact: hand 6.195, the other reference 0.000; hand warns of the flip: True
seconds: built 4.9, hand 3.1, exact 0.7

field B = 2e-08, JK = 0.1; same Hamiltonian: True
  w                       -2.00e-07   -2.00e-09   -1.00e-09    1.00e-09    2.00e-09    2.00e-07
  exact                   1.186e+00   9.247e-01   7.985e-01   7.985e-01   9.247e-01   1.186e+00
  built                   1.186e+00   9.247e-01   7.985e-01   7.985e-01   9.247e-01   1.186e+00
  hand                    1.165e+00   4.468e+00   5.567e+00   5.567e+00   4.468e+00   1.165e+00
  warning (built): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.0145 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkr
  warning (built): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  warning (hand): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.0145 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkry
  warning (hand): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  largest distance to exact: hand 4.022, the other reference 0.000; hand warns of the flip: False
seconds: built 2.5, hand 2.5, public 2.6
  the public call on `hand`:  9.879e-01   2.706e+00   2.842e+00   2.842e+00   2.706e+00   9.879e-01

potential V = 0.1 on the Wilson site 3, JK = 0.4; same Hamiltonian: True
  w                       -1.00e-02   -1.00e-03   -1.00e-04    1.00e-04    1.00e-03    1.00e-02
  built                   1.012e+00   2.481e+00   2.511e+00   2.774e+00   2.978e+00   1.597e+00
  hand                    9.879e-01   2.706e+00   2.842e+00   2.842e+00   2.706e+00   9.879e-01
  warning (built): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.194 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkry
  warning (built): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  warning (hand): head_tail_poles: the Krylov space of TASK does not pass its certificate at 10 blocks (nkry = 10): the curve TASK feeds changed by 0.201 of its peak at the last check (bound 0.003, at two checks in a row); raise nkry (nkry=
  warning (hand): head_tail_poles: the hand-over basis at the Wilson site 1 holds 32 states, below the about 100 the tail needs (measured on one spin at rho J = 0.2: 35% low with 16 states, 3% with 64); raise fc.maxm or m
  largest distance to built: hand 0.204, the other reference 0.000; hand warns of the flip: False

field B = 0.05, JK = 0.4: references agree True, wrong True, silent False
field B = 2e-08, JK = 0.1: references agree True, wrong True, silent True
potential V = 0.1 on the Wilson site 3, JK = 0.4: references agree True, wrong False, silent True
VERDICT: BUG
````
### 15. `submode="TASK"` of a real Hamiltonian on `"python"` runs its Lanczos in complex numbers: 2.4 to 2.5 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `task`

**Status**: FIXED in b8c6541c. `session_poles` brings the states to a
real gauge, and the phases of the starting vectors go back on the
weights
(`tests/test_audit_2026_12_23_task.py::test_a_real_h_runs_in_reals_and_gives_ed`,
`tests/test_audit_2026_12_23_task.py::test_the_real_mpo_of_a_correlator_loses_no_weak_channel`,
`tests/test_audit_2026_12_23_task.py::test_a_state_with_a_global_phase_runs_in_reals`).

**Where**: `src/dmrgpy/taskdmrg.py:141-159` (`session_poles`),
`src/dmrgpy/pyitensor/task.py` (`poles`)

The route of the spectrum with many operators already did this, and the
route of one correlator did not. The run went from 4.22 to 1.70 s for Sz
and from 4.15 to 1.75 s for Sy. The curve moved by 3.2e-10 and by 3.1e-6
of the peak.

Repro, `task/c1.py`:

````python
"""c1: get_dynamical_correlator(submode="TASK") on itensor_version="python"
runs the Lanczos of a real H in complex arithmetic: session_poles exports the
MPO of H as it is (S_y S_y has imaginary site tensors), while session_spectrum
and nrgmps.task_inputs go through the real gauge first. Proposed: the same
taskdmrg.real_gauge_state in session_poles, and task.real_starts on the start of
an adjoint pair (S_y|GS> is i times a real vector)."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, taskdmrg, cppext
from dmrgpy.pyitensor import task
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def best(f, n=3):
    f()  # warm up
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


def j1j2(n, version, maxm, J2=0.0, cutoff=1e-12, nsweeps=10, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for r, J in ((1, 1.0), (2, J2)):
        if J == 0.0:
            continue
        for i in range(n - r):
            h = h + J*(sc.Sx[i]*sc.Sx[i+r] + sc.Sy[i]*sc.Sy[i+r]
                       + sc.Sz[i]*sc.Sz[i+r])
    for i in range(n):
        if field:
            h = h + field*np.sin(1.7*i + 0.3)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, cutoff
    return sc


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))

orig_cp, orig_poles, orig_lz = task.correlator_poles, task.poles, task.lanczos
seen, spent = {}, [0.0]


def spy(ts, b, nkry, **k):
    t0 = time.perf_counter()
    r = orig_lz(ts, b, nkry, **k)
    spent[0] += time.perf_counter() - t0
    seen["A"], seen["H"] = str(ts.As[0].dtype), str(ts.Ws[0].dtype)
    seen["basis"] = str(r[2].dtype)
    return r


task.lanczos = spy


def new_cp(Ms, Ws, *a, **k):
    Mr, Wr, _ = taskdmrg.real_gauge_state(Ms, Ws)
    return orig_cp(Mr, Wr, *a, **k)


def new_poles(ts, b, nkry, a=None, info=None):
    if a is None:  # the phase of b drops out of |<alpha|b>|^2
        b = task.real_starts(ts, [b])[0]
    return orig_poles(ts, b, nkry, a=a, info=info)


def use(new):
    task.correlator_poles = new_cp if new else orig_cp
    task.poles = new_poles if new else orig_poles


ES = np.linspace(-0.5, 5.0, 201)


def call(sc, B, delta=0.1, nkry=50):
    return sc.get_dynamical_correlator(submode="TASK", name=(B, B), es=ES,
                                       delta=delta, nkry=nkry)[1]


# --- reference: a dense Lehmann sum built here, 8 sites
n = 8
sx = np.array([[0, .5], [.5, 0]], complex)
sy = np.array([[0, -.5j], [.5j, 0]])
sz = np.diag([.5, -.5]).astype(complex)


def site(o, i):
    return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n - i - 1)))


H = sum(site(o, i) @ site(o, i + 1) for i in range(n - 1) for o in (sx, sy, sz))
e, v = np.linalg.eigh(H)
small = j1j2(n, "python", 16, cutoff=0.0)
small.gs_energy()
for nm, o, B in (("Sz", sz, small.Sz[3]), ("Sy", sy, small.Sy[3])):
    m = np.abs(v.conj().T @ (site(o, 3) @ v[:, 0]))**2
    ref = (0.1/np.pi/((ES[:, None] - (e - e[0])[None, :])**2 + 0.01)) @ m
    for new in (False, True):
        use(new)
        print("8 sites, %s, %s: error against the dense sum %.2e"
              % (nm, "new" if new else "old", rel(call(small, B, nkry=100), ref)))

# --- timing
sc = j1j2(18, "python", 48)
sc.gs_energy()
gains, moved = [], []
for nm, B in (("Sz", sc.Sz[8]), ("Sy", sc.Sy[8])):
    out = {}
    for new in (False, True):
        use(new)
        spent[0] = 0.0
        t, y = best(lambda: call(sc, B), 3)
        out[new] = (t, y)
        print("18 sites maxm 48 %s, %s: %.2f s, share of the Lanczos %.2f, "
              "types %s" % (nm, "new" if new else "old", t,
                            spent[0]/4/t, seen))
    gains.append(out[False][0]/out[True][0])
    moved.append(rel(out[True][1], out[False][1]))
    print("  gain %.2fx, curve moved %.1e of the peak" % (gains[-1], moved[-1]))
bad = max(gains) > 1.3 and max(moved) < 1e-5
print("bound: gain above 1.3 with a curve moved by less than 1e-5")
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
8 sites, Sz, old: error against the dense sum 9.52e-13
8 sites, Sz, new: error against the dense sum 9.51e-13
8 sites, Sy, old: error against the dense sum 5.18e-13
8 sites, Sy, new: error against the dense sum 5.20e-13
18 sites maxm 48 Sz, old: 4.22 s, share of the Lanczos 0.63, types {'A': 'float64', 'H': 'complex128', 'basis': 'complex128'}
18 sites maxm 48 Sz, new: 1.70 s, share of the Lanczos 0.62, types {'A': 'float64', 'H': 'float64', 'basis': 'float64'}
  gain 2.48x, curve moved 3.2e-10 of the peak
18 sites maxm 48 Sy, old: 4.15 s, share of the Lanczos 0.63, types {'A': 'float64', 'H': 'complex128', 'basis': 'complex128'}
18 sites maxm 48 Sy, new: 1.75 s, share of the Lanczos 0.63, types {'A': 'float64', 'H': 'float64', 'basis': 'float64'}
  gain 2.37x, curve moved 3.1e-06 of the peak
bound: gain above 1.3 with a curve moved by less than 1e-5
VERDICT: BUG
````
**Reader**: followed the 3.1e-6 of Sy. It is the rounding of a Lanczos
that is not converged: the difference between the two versions is 1.7e-5
at `nkry=50`, 4.2e-9 at 100 and 4.8e-14 at 200.

### 16. The Lanczos of one TASK correlator applies H without the fused two-site blocks: 1.55 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `task`

**Status**: FIXED in b8c6541c, the fused product is used on this route
too
(`tests/test_audit_2026_12_23_task.py::test_the_fused_apply_gives_the_curve_of_the_plain_one`).

**Where**: `src/dmrgpy/pyitensor/task.py` (`lanczos`,
`TangentSpace.apply`, `_mixed_envs`)

One application of H went from 21.91 to 8.36 ms at 16 sites and from
59.64 to 24.59 ms at 20 sites. The whole call went from 2.42 to 1.57 s
and from 6.16 to 3.98 s. The script ends in `VERDICT: OK` because its
bound on the change of the curve was 1e-8, and the change at 20 sites is
1.1e-8. This is below what the same Lanczos moves by rounding in the
finding above, so the gain was taken.

Repro, `task/c2.py`:

````python
"""c2: the Lanczos of one correlator (task.lanczos, the route of every
get_dynamical_correlator(submode="TASK") and get_poles) applies H by
TangentSpace.apply_h, the old route of one contraction chain per term (six
products with W per site), while the block Krylov route takes the fused kernel
(two products with W). Proposed: apply_h through apply_h_many_flat on a stack
of one."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, taskdmrg, cppext
from dmrgpy.pyitensor import task
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def best(f, n=3):
    f()  # warm up
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


def j1j2(n, version, maxm, J2=0.0, cutoff=1e-12, nsweeps=10, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for r, J in ((1, 1.0), (2, J2)):
        if J == 0.0:
            continue
        for i in range(n - r):
            h = h + J*(sc.Sx[i]*sc.Sx[i+r] + sc.Sy[i]*sc.Sy[i+r]
                       + sc.Sz[i]*sc.Sz[i+r])
    for i in range(n):
        if field:
            h = h + field*np.sin(1.7*i + 0.3)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, cutoff
    return sc


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))

version = 3 if cppext.available(3) else "python"
old_apply = task.TangentSpace.apply_h
clock = [0.0, 0]


def fused(self, T):
    V = self.flat(T)[None, :]
    return self.unflat(self.apply_h_many_flat(V)[0])


def timed(f):
    def g(self, T):
        t0 = time.perf_counter()
        r = f(self, T)
        clock[0] += time.perf_counter() - t0
        clock[1] += 1
        return r
    return g


if version == "python":  # the real gauge, so that both runs are in float64
    cp = task.correlator_poles

    def real_cp(Ms, Ws, *a, **k):
        Mr, Wr, _ = taskdmrg.real_gauge_state(Ms, Ws)
        return cp(Mr, Wr, *a, **k)
    task.correlator_poles = real_cp

ES = np.linspace(-0.5, 5.0, 201)
gains, moved = [], []
for n, maxm, J2 in ((16, 64, 0.0), (20, 64, 0.3)):
    sc = j1j2(n, version, maxm, J2=J2, cutoff=1e-14)
    sc.gs_energy()
    B = sc.Sz[n//2]

    def call():
        return sc.get_dynamical_correlator(submode="TASK", name=(B, B), es=ES,
                                           delta=0.1, nkry=60)[1]
    out = []
    for f in (old_apply, fused):
        task.TangentSpace.apply_h = timed(f)
        clock[:] = [0.0, 0]
        t, y = best(call, 3)
        out.append((t, y, clock[0]/4, clock[0]/clock[1]))
    task.TangentSpace.apply_h = old_apply
    gains.append(out[0][0]/out[1][0])
    moved.append(rel(out[1][1], out[0][1]))
    print("backend %s, %d sites maxm %d J2 %.1f: call %.2f s old, %.2f s new "
          "(%.2fx); one apply %.2f ms old, %.2f ms new; share of the apply in "
          "the old call %.2f; curve moved %.1e"
          % (version, n, maxm, J2, out[0][0], out[1][0], gains[-1],
             1e3*out[0][3], 1e3*out[1][3], out[0][2]/out[0][0], moved[-1]))
bad = max(gains) > 1.3 and max(moved) < 1e-8
print("bound: gain of the whole call above 1.3 with a curve moved below 1e-8")
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backend 3, 16 sites maxm 64 J2 0.0: call 2.42 s old, 1.57 s new (1.55x); one apply 21.91 ms old, 8.36 ms new; share of the apply in the old call 0.55; curve moved 6.7e-09
backend 3, 20 sites maxm 64 J2 0.3: call 6.16 s old, 3.98 s new (1.55x); one apply 59.64 ms old, 24.59 ms new; share of the apply in the old call 0.59; curve moved 1.1e-08
bound: gain of the whole call above 1.3 with a curve moved below 1e-8
VERDICT: OK
````
### 17. `submode="EX"` contracts 4 nex^2 matrix elements for every pair of operators, also when the excited states are cached: 35 times the time of a pair on v3

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `task`, `groundstate`

**Status**: FIXED in b8c6541c. `dcex.py` keeps the overlaps, the matrix
of H and its levels with the cached states, and a new pair costs 2 nex
elements
(`tests/test_audit_2026_12_23_task.py::test_ex_from_each_member_of_a_degenerate_ground_state`,
`tests/test_audit_2026_12_23_task.py::test_ex_on_ed_vectors_is_the_lehmann_sum`).

**Where**: `src/dmrgpy/dcex.py` (`dynamical_correlator`),
`src/dmrgpy/mpscpp3/chain_session.h:2158` (`overlap_aMb` builds the MPO
at every call)

The matrices of H and of the overlaps do not depend on the operators,
and of A and B only the elements with the ground state enter. A pair
after the first one went from 1.404 to 0.040 s on v3, with the curve the
same to 2.6e-15 of the peak. In the second script a scan over the sites,
with the solve included, gains 1.37 on `"python"` and 1.71 on v3.

Repro, `task/c3.py`:

````python
"""c3: submode="EX" on DMRG with the basis cached (a loop over sites or
operator pairs): every call forms the nex x nex matrices of A, B, H and the
overlaps, 4 nex^2 sandwiches (1600 at nex=20), with the MPO of the operator
built from its terms at each one on v3. The correlator reads <n|A^dag|GS> and
<n|B|GS> only (2 nex), and H and the overlaps belong to the cached basis."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, taskdmrg, cppext
from dmrgpy.pyitensor import task
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def best(f, n=3):
    f()  # warm up
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


def j1j2(n, version, maxm, J2=0.0, cutoff=1e-12, nsweeps=10, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for r, J in ((1, 1.0), (2, J2)):
        if J == 0.0:
            continue
        for i in range(n - r):
            h = h + J*(sc.Sx[i]*sc.Sx[i+r] + sc.Sy[i]*sc.Sy[i+r]
                       + sc.Sz[i]*sc.Sz[i+r])
    for i in range(n):
        if field:
            h = h + field*np.sin(1.7*i + 0.3)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, cutoff
    return sc


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))

from scipy.linalg import eigh
from dmrgpy import dcex, operatornames
version = 3 if cppext.available(3) else "python"
old = dcex.dynamical_correlator
ES, DELTA, NEX = np.linspace(-0.5, 5.0, 300), 0.1, 20


def new(self, name="XX", i=0, j=0, delta=2e-2, nex=20, es=None, scale=10.0,
        **kwargs):
    """The Hermitian route with the matrices of the basis kept with it."""
    _, ws = dcex.get_cached_excited_states(self, n=nex, scale=scale, **kwargs)
    A, B = operatornames.str2MO(self, name, i=i, j=j)
    Ad, h, n = A.get_dagger(), self.hamiltonian, len(ws)
    base = self._dcex_excited_cache[1]
    kept = getattr(self, "_probe_kept", None)
    if kept is None or kept[0] is not base:
        S = np.array([[a.dot(b) for b in ws] for a in ws])
        Hm = np.array([[a.aMb(h, b) for b in ws] for a in ws])
        s, V = eigh(S)
        k = s > 1e-8*np.max(s)
        U = V[:, k]/np.sqrt(s[k])
        ex, vs = eigh(np.conjugate(U.T)@Hm@U)
        kept = self._probe_kept = (base, ex, U@vs)
    _, ex, C = kept
    d = dcex._reference_coefficients(self, ws, C)
    ref = self.get_gs()
    nrm = np.sqrt(np.real(ref.dot(ref)))
    a = np.conjugate(C.T)@np.array([w.aMb(Ad, ref) for w in ws])/nrm
    b = np.conjugate(C.T)@np.array([w.aMb(B, ref) for w in ws])/nrm
    eex = ex - float(np.real(np.vdot(d, ex*d)))
    es, adv = dcex.dcex(eex, np.conjugate(a), b, es=es, delta=delta)
    es, ret = dcex.dcex(eex, b, np.conjugate(a), es=es, delta=-delta)
    return es, 1j*(adv - ret)/(2.*np.pi)


sc = j1j2(10, version, 40, cutoff=1e-10, nsweeps=8, field=0.4)
sc.gs_energy()


def call(j, mode="DMRG"):
    return sc.get_dynamical_correlator(mode=mode, submode="EX", nex=NEX,
            name=(sc.Sz[2], sc.Sz[j]), es=ES, delta=DELTA)[1]


t0 = time.perf_counter()
call(0)
first = time.perf_counter() - t0
count = [0]
from dmrgpy import mps
aMb = mps.MPS.aMb


def counted(self, M, b):
    count[0] += 1
    return aMb(self, M, b)


mps.MPS.aMb = counted
res = {}
for lab, f in (("old", old), ("new", new)):
    dcex.dynamical_correlator = f
    call(1)  # warm up, and the matrices of the basis for the new route
    count[0] = 0
    ts = []
    for _ in range(3):
        t0 = time.perf_counter()
        y = call(5)
        ts.append(time.perf_counter() - t0)
    res[lab] = (min(ts), y)
    print("%s: %.3f s per operator pair with the basis cached, %d sandwiches "
          "<a|O|b>" % (lab, min(ts), count[0]//3))
dcex.dynamical_correlator = old
ed = call(5, mode="ED")
print("backend %s, 10 sites, nex %d: first call (with the excited states) "
      "%.1f s" % (version, NEX, first))
print("error against ED EX at the same nex: old %.1e, new %.1e of the peak"
      % (rel(res["old"][1], ed), rel(res["new"][1], ed)))
moved = rel(res["new"][1], res["old"][1])
gain = res["old"][0]/res["new"][0]
print("gain per pair %.1fx, new against old %.1e of the peak; a loop over 10 "
      "sites: %.1f s of %.1f s are these sandwiches"
      % (gain, moved, 10*res["old"][0], first + 9*res["old"][0]))
print("bound: gain above 1.3, moved below 1e-4")
print("VERDICT: BUG" if gain > 1.3 and moved < 1e-4 else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
old: 1.404 s per operator pair with the basis cached, 1200 sandwiches <a|O|b>
new: 0.040 s per operator pair with the basis cached, 40 sandwiches <a|O|b>
backend 3, 10 sites, nex 20: first call (with the excited states) 9.6 s
error against ED EX at the same nex: old 3.4e-02, new 3.4e-02 of the peak
gain per pair 35.0x, new against old 2.6e-15 of the peak; a loop over 10 sites: 14.0 s of 22.2 s are these sandwiches
bound: gain above 1.3, moved below 1e-4
VERDICT: BUG
````
Repro, `groundstate/c5.py`:

````python
"""c5: submode="EX" for many operator pairs, e.g. S_0j(omega) for every j.
The excited basis is cached, but for every pair dcex.dynamical_correlator
forms S_ab=<a|b> and H_ab=<a|H|b> again, nex^2 contractions each that depend
on the basis alone, and each <a|O|b> of a MultiOperator goes through
session.overlap_aMb(terms), which on v3 builds the MPO of O at every call.
Proposed: S and H kept with the basis, and one toMPO(O) per operator. It is
imitated here by patching MPS.dot and MPS.aMb, so the arithmetic of dcex is
the present one. VERDICT: BUG means the whole scan, the search for the basis
included, is at least 1.3 times faster with equal spectra."""
import os, sys, time, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)

from dmrgpy.mps import MPS
from dmrgpy.multioperator import MultiOperator
warnings.simplefilter("ignore")
n, NEX = 8, 12
es = np.linspace(-0.5, 5.0, 200)
dot0, amb0 = MPS.dot, MPS.aMb


def chain(v):
    sc = spinchain.Spin_Chain([2]*n)
    if v == "python": sc.setup_python()
    else: sc.setup_cpp(version=v)
    sc.maxm, sc.nsweeps = 20, 8
    h = 0
    for i in range(n-1): h = h + sc.SS(i, i+1)
    sc.set_hamiltonian(h + 0.3*sum((-1)**i*sc.Sz[i] for i in range(n)))
    return sc


def scan(sc):
    return np.array([sc.get_dynamical_correlator(submode="EX", nex=NEX,
        name=(sc.Sz[0], sc.Sz[j]), es=es, delta=0.1)[1] for j in range(n)])


class proposed:
    """S, H elements kept with the cached basis; one MPO per operator"""
    def __init__(self, sc): self.sc = sc
    def __enter__(self):
        sc, basis = self.sc, sc_basis(self.sc)
        ids, H = {id(w) for w in basis}, sc.hamiltonian
        S, HH, mpo = {}, {}, {}
        def dot(a, b):
            if id(a) in ids and id(b) in ids:
                k = (id(a), id(b))
                if k not in S: S[k] = dot0(a, b)
                return S[k]
            return dot0(a, b)
        def amb(a, M, b):
            if type(M) != MultiOperator or id(b) not in ids:
                return amb0(a, M, b)
            k = (id(a), id(b))
            if M is H and k in HH: return HH[k]
            if id(M) not in mpo: mpo[id(M)] = (M, sc.toMPO(M))
            out = amb0(a, mpo[id(M)][1], b)
            if M is H: HH[k] = out
            return out
        MPS.dot, MPS.aMb = dot, amb
    def __exit__(self, *a): MPS.dot, MPS.aMb = dot0, amb0


def sc_basis(sc): return sc._dcex_excited_cache[1][1]


ok = []
for v in BACKENDS:
    try:
        sc = chain(v)
        sc.gs_energy()
        t = time.time()
        sc.get_dynamical_correlator(submode="EX", nex=NEX,
            name=(sc.Sz[0], sc.Sz[0]), es=es, delta=0.1)
        t_first = time.time()-t               # the basis and one pair
        told, tnew = [], []
        for r in range(3):
            t = time.time(); y0 = scan(sc); told.append(time.time()-t)
        for r in range(3):
            t = time.time()
            with proposed(sc): y1 = scan(sc)  # its caches start empty
            tnew.append(time.time()-t)
        told, tnew = min(told), min(tnew)
        t_basis = max(t_first-told/n, 0.)     # the search for the basis
        whole = (t_basis+told)/(t_basis+tnew)
        diff = np.max(np.abs(y1-y0))
        print("%-6s basis search %.2f s; %d pairs: present %.2f s, proposed "
              "%.2f s, ratio %.2f; matrix elements are %.0f%% of the whole "
              "scan; whole scan %.2f times faster; max |diff| %.1e of max %.1e"
              % (v, t_basis, n, told, tnew, told/tnew,
                 100*told/(t_basis+told), whole, diff, np.max(np.abs(y0))),
              flush=True)
        ok.append(whole >= 1.3 and diff < 1e-10)
    except Exception:
        traceback.print_exc()
print("VERDICT: BUG" if any(ok) else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
python basis search 2.42 s; 8 pairs: present 4.04 s, proposed 2.29 s, ratio 1.76; matrix elements are 62% of the whole scan; whole scan 1.37 times faster; max |diff| 0.0e+00 of max 4.5e-01
3      basis search 2.28 s; 8 pairs: present 3.23 s, proposed 0.95 s, ratio 3.40; matrix elements are 59% of the whole scan; whole scan 1.71 times faster; max |diff| 0.0e+00 of max 4.5e-01
VERDICT: BUG
````
### 18. `expand_rounds="auto"` of TASK repeats the whole Lanczos when a round adds no state: 1.8 times the time

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `task`

**Status**: FIXED in b8c6541c, a round that adds nothing keeps the
Lanczos of the round before
(`tests/test_audit_2026_12_23_task.py::test_a_round_that_adds_nothing_keeps_its_lanczos`).

**Where**: `src/dmrgpy/pyitensor/task.py` (`expansion_rounds`)

The test for an empty round came after the new run. The time went from
5.78 to 3.17 s, and the curve did not move.

Repro, `task/c4.py`:

````python
"""c4: expand_rounds="auto" runs the whole Lanczos of the last space a second
time when a round adds nothing (task.expansion_rounds: res = run() ahead of the
test sum(add) == 0), against its docstring "no recursion runs twice". On a
space that is full or whose feeds are inside it the call is one Lanczos too
many. Proposed: keep the poles() tuple across ts.expand and return it. Emulated
here by a memo of task.poles on the identity of the isometries, which expand()
leaves in place when it adds nothing."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, taskdmrg, cppext
from dmrgpy.pyitensor import task
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def best(f, n=3):
    f()  # warm up
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


def j1j2(n, version, maxm, J2=0.0, cutoff=1e-12, nsweeps=10, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for r, J in ((1, 1.0), (2, J2)):
        if J == 0.0:
            continue
        for i in range(n - r):
            h = h + J*(sc.Sx[i]*sc.Sx[i+r] + sc.Sy[i]*sc.Sy[i+r]
                       + sc.Sz[i]*sc.Sz[i+r])
    for i in range(n):
        if field:
            h = h + field*np.sin(1.7*i + 0.3)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, cutoff
    return sc


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))

version = 3 if cppext.available(3) else "python"
orig = task.poles
runs, last = [0, 0.0], {}


def plain(ts, b, nkry, a=None, info=None):
    t0 = time.perf_counter()
    r = orig(ts, b, nkry, a=a, info=info)
    runs[0] += 1
    runs[1] += time.perf_counter() - t0
    return r


def memo(ts, b, nkry, a=None, info=None):
    if (last.get("ts") is ts and last["nkry"] == nkry
            and all(x is y for x, y in zip(last["As"], ts.As))
            and all(x is y for x, y in zip(last["Bs"], ts.Bs))):
        return last["res"]
    last.clear()
    r = plain(ts, b, nkry, a=a, info=info)
    last.update(ts=ts, nkry=nkry, As=list(ts.As), Bs=list(ts.Bs), res=r)
    return r


ES = np.linspace(-0.5, 5.0, 201)
gains, moved = [], []
for n, maxm, cutoff, nkry in ((12, 64, 0.0, 200), (12, 32, 1e-8, 100),
                              (10, 30, 1e-8, 100)):
    sc = j1j2(n, version, maxm, J2=0.3, cutoff=cutoff)
    sc.gs_energy()
    B = sc.Sz[n//2]

    def call():
        return sc.get_dynamical_correlator(submode="TASK", name=(B, B), es=ES,
            delta=0.1, nkry=nkry, expand_bonds=16, expand_rounds="auto",
            return_poles=True, variance="relevant")
    out = []
    for f in (plain, memo):
        task.poles = f
        last.clear()
        call()
        ts = []
        for _ in range(3):
            last.clear()
            runs[:] = [0, 0.0]
            t0 = time.perf_counter()
            _, y, info = call()
            ts.append(time.perf_counter() - t0)
        out.append((min(ts), y, runs[0], runs[1]))
    task.poles = orig
    last.clear()
    r = info["rounds"]
    g = out[0][0]/out[1][0]
    m = rel(out[1][1], out[0][1])
    print("backend %s, %d sites maxm %d cutoff %g nkry %d: stop %r, dims %s"
          % (version, n, maxm, cutoff, nkry, r["stop"], r["dimensions"]))
    print("   old %.2f s with %d Lanczos (%.0f%% of the call), new %.2f s with "
          "%d; gain %.2fx, curve moved %.1e"
          % (out[0][0], out[0][2], 100*out[0][3]/out[0][0], out[1][0],
             out[1][2], g, m))
    if r["stop"] == "nothing added":
        gains.append(g)
        moved.append(m)
bad = bool(gains) and max(gains) > 1.3 and max(moved) < 1e-10
print("bound: gain above 1.3 on a call that stops with 'nothing added', the "
      "curve moved below 1e-10")
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backend 3, 12 sites maxm 64 cutoff 0 nkry 200: stop 'nothing added', dims [4095]
   old 5.78 s with 2 Lanczos (89% of the call), new 3.17 s with 1; gain 1.82x, curve moved 0.0e+00
backend 3, 12 sites maxm 32 cutoff 1e-08 nkry 100: stop 'tolerance', dims [2499, 3695]
   old 1.98 s with 2 Lanczos (78% of the call), new 1.96 s with 2; gain 1.01x, curve moved 0.0e+00
backend 3, 10 sites maxm 30 cutoff 1e-08 nkry 100: stop 'tolerance', dims [923, 1023]
   old 0.94 s with 2 Lanczos (80% of the call), new 0.95 s with 2; gain 1.00x, curve moved 0.0e+00
bound: gain above 1.3 on a call that stops with 'nothing added', the curve moved below 1e-10
VERDICT: BUG
````
### 19. `info["scale"]` of TASK is not the operator scale that it documents: 1.33 instead of 6, and a correlator that vanishes gets a false warning about its sum rule

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `task`

**Status**: FIXED in b8c6541c, the scale is the one of the operators
everywhere. The curves do not change. What changes is `info["scale"]`,
1.33492 to 6 in the example, and the warnings
(`tests/test_audit_2026_12_23_task.py::test_a_vanishing_correlator_is_zero_and_silent`).

**Where**: `src/dmrgpy/taskdmrg.py` (`get_poles`), read by
`dynamical_correlator` and by `ysrtk/zaverage.py`

A local variable with the same name was overwritten by the weight of the
poles. In a polarized state, where S+ gives zero, the weight is only
rounding, and all four runs of this kind warned that the sum rule fails.

Repro, `task/c5.py`:

````python
"""c5: info["scale"] of submode="TASK" (taskdmrg.get_poles) is documented as
operator_scale(A, B), the product of the largest coefficients, but the local
name is written over by the scale of the sum-rule check, max(|<AB>|, ...). The
floor WEIGHT_FLOOR*scale of loose_poles is then relative to the weights
themselves, so with return_poles=True (every variance) rounding lines of a
correlator that vanishes can be flagged."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, taskdmrg, cppext
from dmrgpy.pyitensor import task
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def best(f, n=3):
    f()  # warm up
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        r = f()
        ts.append(time.perf_counter() - t0)
    return min(ts), r


def j1j2(n, version, maxm, J2=0.0, cutoff=1e-12, nsweeps=10, field=0.0):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for r, J in ((1, 1.0), (2, J2)):
        if J == 0.0:
            continue
        for i in range(n - r):
            h = h + J*(sc.Sx[i]*sc.Sx[i+r] + sc.Sy[i]*sc.Sy[i+r]
                       + sc.Sz[i]*sc.Sz[i+r])
    for i in range(n):
        if field:
            h = h + field*np.sin(1.7*i + 0.3)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, nsweeps, cutoff
    return sc


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))

sc = j1j2(6, "python", 8, cutoff=0.0)
sc.gs_energy()
A, B = 2*sc.Sz[0], 3*sc.Sz[1]
p = taskdmrg.get_poles(sc, name=(A, B), nkry=40)
doc = 6.0  # the largest coefficient of A times that of B, by hand
print("get_poles scale %.6g, documented 2*3 = %g, <AB> = %.6g"
      % (p["scale"], doc, sc.vev(A*B).real))

# the consequence: S+ on the polarized state, a correlator that vanishes
n, hits, warned = 8, [], []
for rep in range(4):
    fm = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - (fm.Sx[i]*fm.Sx[i+1] + fm.Sy[i]*fm.Sy[i+1] + fm.Sz[i]*fm.Sz[i+1])
    for i in range(n):
        h = h - 0.5*fm.Sz[i]
    fm.set_hamiltonian(h)
    fm.maxm, fm.nsweeps, fm.cutoff = 3, 8, 0.0
    fm.gs_energy()
    Sp = fm.Sx[3] + 1j*fm.Sy[3]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y, q = fm.get_dynamical_correlator(submode="TASK",
            name=(Sp.get_dagger(), Sp), es=np.linspace(-0.5, 4.0, 91),
            delta=0.02, nkry=40, return_poles=True)
    pole = [x for x in w if issubclass(x.category, taskdmrg.TaskPoleWarning)]
    sums = [x for x in w if "sum rule" in str(x.message)]
    print("polarized chain %d: total weight %.1e, scale %.1e (operators %.1f), "
          "loose lines %d, TaskPoleWarning %d, sum-rule warnings %d"
          % (rep, np.sum(np.abs(q["weight"])), q["scale"],
             taskdmrg.operator_scale(Sp.get_dagger(), Sp),
             len(q["loose_poles"] or []), len(pole), len(sums)))
bad = abs(p["scale"] - doc) > 1e-9
print("bound: |scale - 6| below 1e-9")
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
get_poles scale 1.33492, documented 2*3 = 6, <AB> = -1.33492
polarized chain 0: total weight 1.6e-27, scale 8.9e-16 (operators 1.0), loose lines 0, TaskPoleWarning 0, sum-rule warnings 1
polarized chain 1: total weight 4.4e-25, scale 8.9e-16 (operators 1.0), loose lines 0, TaskPoleWarning 0, sum-rule warnings 1
polarized chain 2: total weight 8.4e-26, scale 8.9e-16 (operators 1.0), loose lines 0, TaskPoleWarning 0, sum-rule warnings 1
polarized chain 3: total weight 1.3e-24, scale 8.9e-16 (operators 1.0), loose lines 0, TaskPoleWarning 0, sum-rule warnings 1
bound: |scale - 6| below 1e-9
VERDICT: BUG
````
### 20. `kpm_extrapolate=True` clips every Chebyshev moment to [-1, 1]: a correlator of weight 6.15 comes back with 1.14, on ED and on DMRG

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `kpmtd`, `ed`

**Status**: FIXED in 035555ee (DMRG) and c590604e (ED).
`extrapolate_bounded` works in units of the norms of the two vectors,
the computed moments stay as they are, and only the predicted ones are
bounded. NUMBERS CHANGE for the modes `"plain"` (the default) and
`"power"` when <A B> is above 1: the integrated weight was 1.137 for the
exact 6.154, and the test asks for the exact weight within 2 percent
(`tests/test_audit_2026_12_23_evolve.py::test_extrapolated_kpm_keeps_the_weight`).

**Where**: `src/dmrgpy/algebra/kpmextrapolate.py` (`no_transform`,
`fit_power_transform`, `extrapolate_moments`), called in `kpmdmrg.py`,
`edtk/dynamics.py` and `kpmsector.py`

A moment is bounded by the norms of A^dagger|GS> and B|GS>, and this is
above 1 for a sum over sites, such as the staggered magnetization at q =
pi. The clip then cuts the zeroth moment, which is the weight. The mode
`"1/n"` was right. The correlator was also not bilinear in A and B: the
same operators divided by 4 gave the right curve. In the second script
the integral over <M^2> is 0.1845 instead of 1. On the route of the
charged channels, `kpmsector.py`, the computed moments are kept too, and
only the bound of the predicted ones is still in absolute units.

Repro, `kpmtd/c2.py`:

````python
"""c2: kpm_extrapolate=True at its default mode ("plain") clips every
Chebyshev moment to [-1,1] (algebra/kpmextrapolate.py::restrict), but the
moments are bounded by ||A^dag GS|| ||B GS||, not by 1. For the staggered
spin operator B = sum_i (-1)^i Sz_i the total weight is <B^2> > 1.
Checks: the sum rule int C dw = <B^2>, with <B^2> from a dense matrix built
here, and the bilinearity C[sB,sB] = s^2 C[B,B] at s = 1/4, where nothing is
above 1."""
import os, sys
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain
print("dmrgpy from", dmrgpy.__file__)
try:
    import statsmodels
except ImportError:
    sys.exit("NOT RUN: kpm_extrapolate needs statsmodels, missing in "
             + sys.executable)
N, DELTA, BOUND = 8, 0.2, 0.05
ES = np.linspace(-1.5, 6.0, 1501)


def dense_weight(n):
    sz = np.diag([0.5, -0.5]); sp = np.array([[0., 1.], [0., 0.]])

    def at(ops):
        out = np.eye(1)
        for i in range(n): out = np.kron(out, ops.get(i, np.eye(2)))
        return out
    H = 0
    for i in range(n-1):
        f = at({i: sp, i+1: sp.T})
        H = H + at({i: sz, i+1: sz}) + 0.5*(f + f.T)
    B = sum((-1)**i*at({i: sz}) for i in range(n))
    w, U = np.linalg.eigh(H)
    v = B@U[:, 0]
    return float(v@v)


def curve(solver, s, extrapolate, mode="plain"):
    sc = spinchain.Spin_Chain(["S=1/2"]*N, itensor_version="python")
    sc.maxm, sc.nsweeps, sc.cutoff = 32, 12, 1e-12
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(N-1)))
    B = sum(s*(-1)**i*sc.Sz[i] for i in range(N))
    sc.kpm_extrapolate = extrapolate
    if mode is not None: sc.kpm_extrapolate_mode = mode
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y = sc.get_dynamical_correlator(submode="KPM", mode=solver,
                name=(B, B), es=ES, delta=DELTA)
    for x in w: print("   warned:", str(x.message)[:120])
    return np.real(y)


chain = spinchain.Spin_Chain(["S=1/2"]*N, itensor_version="python")
print("default kpm_extrapolate_mode:", chain.kpm_extrapolate_mode)
exact = dense_weight(N)
print("dense <B^2> = %.6f" % exact)
bad = False; sound = True
for solver in ("ED", "DMRG"):
    ref = curve(solver, 1.0, False)
    print("%s, no extrapolation: weight %.6f, peak %.4f"
          % (solver, np.trapezoid(ref, ES), ref.max()))
    if abs(np.trapezoid(ref, ES)/exact - 1) > BOUND: sound = False
    for mode in ("plain", "power", "1/n"):
        try:
            y = curve(solver, 1.0, True, mode)
            q = curve(solver, 0.25, True, mode)*16.0
        except Exception as e:
            if mode == "plain": raise
            print("%s, mode %s raised %r" % (solver, mode, e)); continue
        wt = np.trapezoid(y, ES)
        print("%s, extrapolated, mode %-5s: weight %.6f (error %.1f%%), peak "
              "%.4f; 16 C[B/4,B/4]: weight %.6f, peak %.4f; max difference "
              "over the unextrapolated peak %.3f"
              % (solver, mode, wt, 100*abs(wt/exact-1), y.max(),
                 np.trapezoid(q, ES), q.max(),
                 np.max(np.abs(y-q))/ref.max()))
        if mode == "plain" and abs(wt/exact - 1) > BOUND: bad = True
print("bound on the relative error of the weight in the default mode:", BOUND)
print("unextrapolated weight within the same bound (control):", sound)
print("VERDICT: BUG" if bad and sound else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
default kpm_extrapolate_mode: plain
dense <B^2> = 6.153681
ED, no extrapolation: weight 6.153523, peak 13.4567
ED, extrapolated, mode plain: weight 1.136966 (error 81.5%), peak 3.7546; 16 C[B/4,B/4]: weight 6.153523, peak 13.4562; max difference over the unextrapolated peak 0.721
ED, extrapolated, mode power: weight 1.137033 (error 81.5%), peak 3.7501; 16 C[B/4,B/4]: weight 6.153522, peak 13.4604; max difference over the unextrapolated peak 0.722
ED, extrapolated, mode 1/n  : weight 6.153464 (error 0.0%), peak 12.9323; 16 C[B/4,B/4]: weight 6.153464, peak 12.9323; max difference over the unextrapolated peak 0.000
DMRG, no extrapolation: weight 6.153625, peak 13.4518
DMRG, extrapolated, mode plain: weight 1.134222 (error 81.6%), peak 3.7509; 16 C[B/4,B/4]: weight 6.153625, peak 13.4456; max difference over the unextrapolated peak 0.721
DMRG, extrapolated, mode power: weight 1.133907 (error 81.6%), peak 3.7464; 16 C[B/4,B/4]: weight 6.153617, peak 13.4479; max difference over the unextrapolated peak 0.721
DMRG, extrapolated, mode 1/n  : weight 6.153660 (error 0.0%), peak 12.9238; 16 C[B/4,B/4]: weight 6.153660, peak 12.9238; max difference over the unextrapolated peak 0.000
bound on the relative error of the weight in the default mode: 0.05
unextrapolated weight within the same bound (control): True
VERDICT: BUG
````
Repro, `ed/c3.py`:

````python
"""c3: kpm_extrapolate=True cuts every Chebyshev moment to [-1,1], so a pair
with <A B> > 1 loses weight silently. kpmextrapolate.no_transform (mode "plain",
the default) and fit_power_transform ("power") send the measured AND the
predicted moments through restrict(); the bound of a moment is ||A^+|0>|| ||B|0>||,
not 1. Operators: the staggered magnetization M = sum (-1)^i Sz_i of 8 spins
1/2 (<M^2> > 1), and M/4, whose moments are below 1 (the control).
References: the sum rule int S dw = <M^2>, and the linearity
S[M,M] = 16 S[M/4,M/4]. Needs statsmodels (extra dmrgpy[stats])."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain
warnings.simplefilter("ignore")
import statsmodels
n, delta = 8, 0.1
es = np.linspace(-0.7, 6.0, 1341)


def trapz(y, x): return np.sum((y[1:]+y[:-1])*np.diff(x))/2.


sc = spinchain.Spin_Chain(["S=1/2"]*n)
sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
M = sum((-1)**i*sc.Sz[i] for i in range(n))
Q = 0.25*M
w = sc.vev(M*M, mode="ED").real
print("exact <M^2> = %.6f, <(M/4)^2> = %.6f" % (w, w/16))
curves = {}
for mode in (None, "plain", "1/n", "power"):
    sc.kpm_extrapolate = mode is not None
    if mode is not None: sc.kpm_extrapolate_mode = mode
    for lab, O, f in (("M", M, 1.), ("M/4", Q, 16.)):
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            y = sc.get_dynamical_correlator(mode="ED", submode="KPM",
                    name=(O, O), es=es, delta=delta)[1]
        y = f*np.real(y)
        curves[(mode, lab)] = y
        print("extrapolate %-6s %-4s int S/<M^2> = %.4f   peak %.4f  own warnings %d"
              % (mode, lab, trapz(y, es)/w, np.max(y),
                 sum("dmrgpy" in str(r.filename) for r in rec)))
full = curves[(None, "M")]
pk = np.max(np.abs(full))
for mode in ("plain", "1/n", "power"):
    print("mode %-6s max|S - full|/peak: M %.4f, 16 x (M/4) %.4f"
          % (mode, np.max(np.abs(curves[(mode, "M")]-full))/pk,
             np.max(np.abs(curves[(mode, "M/4")]-full))/pk))
lost = 1.-trapz(curves[("plain", "M")], es)/w
ctrl = abs(1.-trapz(curves[("plain", "M/4")], es)/w)
print("bound: the sum rule of M in the default mode off by more than 0.1 while"
      " the control M/4 is within 0.05")
print("VERDICT:", "BUG" if lost > 0.1 and ctrl < 0.05 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
exact <M^2> = 6.153681, <(M/4)^2> = 0.384605
extrapolate None   M    int S/<M^2> = 1.0000   peak 26.9018  own warnings 0
extrapolate None   M/4  int S/<M^2> = 1.0000   peak 26.9018  own warnings 0
extrapolate plain  M    int S/<M^2> = 0.1845   peak 7.4244  own warnings 0
extrapolate plain  M/4  int S/<M^2> = 1.0000   peak 26.7014  own warnings 0
extrapolate 1/n    M    int S/<M^2> = 1.0000   peak 26.6692  own warnings 0
extrapolate 1/n    M/4  int S/<M^2> = 1.0000   peak 26.6692  own warnings 0
extrapolate power  M    int S/<M^2> = 0.1845   peak 7.4238  own warnings 0
extrapolate power  M/4  int S/<M^2> = 1.0000   peak 26.6913  own warnings 0
mode plain  max|S - full|/peak: M 0.7240, 16 x (M/4) 0.0075
mode 1/n    max|S - full|/peak: M 0.0111, 16 x (M/4) 0.0111
mode power  max|S - full|/peak: M 0.7240, 16 x (M/4) 0.0078
bound: the sum rule of M in the default mode off by more than 0.1 while the control M/4 is within 0.05
VERDICT: BUG
````
### 21. `evolve_imaginary_time` of a state in another symmetry sector than the ground state climbs in energy at long times: <H> = -0.485 instead of -2.982

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `kpmtd`

**Status**: FIXED in 035555ee, `imaginarytime._GroundShift` follows the
lowest level that the state shows. NUMBERS CHANGE for a start with no
weight on the ground state: at tau = 1000 a spin chain with Sz = 1 went
from -0.485187 to -2.982240, and two fermions from +1.972642 to
-3.048917. The spin chain is exact to about 1e-14 at `nsteps` 2, 4 and
8, and the test holds both to 1e-6
(`tests/test_audit_2026_12_23_evolve.py::test_imaginary_time_ends_in_the_lowest_level_of_the_start`,
`tests/test_audit_2026_12_23_evolve.py::test_imaginary_time_leaves_a_state_with_a_small_admixture`).

**Where**: `src/dmrgpy/imaginarytime.py:62-71` (`step_factors`),
`:140-164` (`_shift`), `:190-262` (`evolve`)

The implicit steps are exact on the level at the shift, and the default
shift is the ground state of H. The steps of the grid grow with tau, and
the factor of a level far from the shift tends to minus one instead of
zero. A state whose lowest level is above the ground state is then not
cooled: all its levels keep their weight. The start in the sector of the
ground state was right to 2.2e-5, which is why the existing tests did
not see it.

Repro, `kpmtd/c1.py`:

````python
"""c1: evolve_imaginary_time (default keywords) of a start with no weight on
the ground state of H, i.e. in another symmetry sector: a product state of
Sz=+1 under the Heisenberg chain, and a product state of N=2 fermions under
a hopping chain whose ground state has N=3. Exact: e^{-tau H}|psi> goes to
the lowest level of the sector of |psi>. Reference: dense e^{-tau H} inside
the sector, built here with numpy. Also printed: the dense rational
propagator on the grid the call returned, with shift E0 (the mechanism),
and the same default call from a start INSIDE the ground-state sector (the
control, which must agree with the exact answer)."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
from dmrgpy.mps import MPS
print("dmrgpy from", dmrgpy.__file__)
BOUND = 1e-2      # error of <H>, in units of the coupling


def kron_at(ops, n):
    out = np.eye(1)
    for i in range(n):
        out = np.kron(out, ops.get(i, np.eye(2)))
    return out


def dense_spin(n):
    sz = np.diag([0.5, -0.5]); sp = np.array([[0., 1.], [0., 0.]])
    H = 0
    for i in range(n-1):
        H = H + kron_at({i: sz, i+1: sz}, n)
        f = kron_at({i: sp, i+1: sp.T}, n)
        H = H + 0.5*(f + f.T)
    return H


def dense_fermion(n):
    # nearest-neighbour hopping: the Jordan-Wigner strings cancel
    cd = np.array([[0., 0.], [1., 0.]])   # |occ><emp|, emp first
    H = 0
    for i in range(n-1):
        f = kron_at({i: cd, i+1: cd.T}, n)
        H = H - (f + f.T)
    return H


def references(H, occ, ts):
    """(exact <H> at ts[-1], <H> after the trapezoid steps np.diff(ts) with
    shift E0, E0, lowest level of the sector)"""
    idx = int("".join(str(s) for s in occ), 2)
    pop = np.array([bin(k).count("1") for k in range(len(H))])
    sec = np.where(pop == sum(occ))[0]
    e0 = np.linalg.eigvalsh(H)[0]
    w, U = np.linalg.eigh(H[np.ix_(sec, sec)])
    c = U[np.where(sec == idx)[0][0]]
    a = c*np.exp(-ts[-1]*(w-w[0]))
    b = c.copy()
    for dt in np.diff(ts):
        z = 0.5*dt*(w-e0)
        b = b*(1-z)/(1+z); b = b/np.linalg.norm(b)
    return (np.sum(w*a**2)/np.sum(a**2), np.sum(w*b**2), e0, w[0])


def product(chain, occ):
    arrays = []
    for s in occ:
        A = np.zeros((1, 2, 1), dtype=complex); A[0, s, 0] = 1.0
        arrays.append(A)
    return MPS(chain, cpp_handle=chain._session.mps_from_site_arrays(
        arrays)).copy()


def spin_case(backend, occ):
    n = len(occ)
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
            for i in range(n-1))
    return c, h, sum(c.Sz[i] for i in range(n)), occ, dense_spin(n)


def fermion_case(backend, occ):
    n = len(occ)
    c = fermionchain.Fermionic_Chain(n, itensor_version=backend)
    h = sum(-1.0*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
            for i in range(n-1))
    return c, h, sum(c.N[i] for i in range(n)), occ, dense_fermion(n)


# spins: 0 = up, 1 = down; fermions: 1 = occupied
SPIN = {"other": [0, 1, 0, 0, 1, 0, 1, 0], "ground": [0, 1]*4}
FERM = {"other": [0, 1, 0, 0, 1, 0], "ground": [0, 1]*3}
runs = [("python", "fermions", fermion_case, FERM, [100.]),
        ("python", "spins", spin_case, SPIN, [100.])]
if cppext.available(3):
    runs += [(3, "fermions", fermion_case, FERM, [10., 100., 1000.]),
             (3, "spins", spin_case, SPIN, [10., 100., 1000.])]
worst = dict(other=0.0, ground=0.0)
warned = []
for backend, tag, build, starts, taus in runs:
    for sector in ("other", "ground"):
        occ = starts[sector]
        c, h, Q, occ, H = build(backend, occ)
        c.maxm, c.nsweeps, c.cutoff = 40, 12, 1e-12
        c.set_hamiltonian(h)
        e0d = c.gs_energy()
        psi = product(c, occ)
        i = int("".join(map(str, occ)), 2)
        print("\n%s on %s, start in the %s sector: DMRG E0 %.8f, start <Q> "
              "%.4f, <H> %.6f (dense %.6f)" % (tag, backend, sector,
              np.real(e0d), psi.aMb(Q, psi).real, psi.aMb(h, psi).real,
              H[i, i]))
        for tau in taus:
            t0 = time.time()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                ts, v = c.evolve_imaginary_time_and_measure([h, Q], psi, tau)
            warned += [str(x.message)[:100] for x in w]
            ex, rat, e0, e1 = references(H, occ, np.asarray(ts))
            e = v[:, 0].real
            err = abs(e[-1] - ex)
            worst[sector] = max(worst[sector], err)
            print("tau %6g: <H> %.6f, exact %.6f, error %.2e | dense "
                  "trapezoid steps %.6f | dense E0 %.6f, sector minimum %.6f "
                  "| final <Q> %.6f | largest rise of <H> in a step %.2e | "
                  "%.1f s" % (tau, e[-1], ex, err, rat, e0, e1, v[-1, 1].real,
                              np.max(np.diff(e)), time.time()-t0))
print("\nwarnings of the calls:", sorted(set(warned)))
print("largest error: other sector %.3e, ground-state sector (control) %.3e; "
      "bound %g on the first, and the control must stay below it"
      % (worst["other"], worst["ground"], BOUND))
if worst["ground"] > BOUND:
    print("the control failed too: the script does not isolate the claim")
print("VERDICT: BUG" if worst["other"] > BOUND >= worst["ground"]
      else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py

fermions on python, start in the other sector: DMRG E0 -3.49395921, start <Q> 2.0000, <H> -0.000000 (dense 0.000000)
tau    100: <H> -2.978634, exact -3.048917, error 7.03e-02 | dense trapezoid steps -2.992068 | dense E0 -3.493959, sector minimum -3.048917 | final <Q> 2.000000 | largest rise of <H> in a step 5.14e-02 | 1.1 s

fermions on python, start in the ground sector: DMRG E0 -3.49395921, start <Q> 3.0000, <H> 0.000000 (dense 0.000000)
tau    100: <H> -3.493959, exact -3.493959, error 0.00e+00 | dense trapezoid steps -3.493959 | dense E0 -3.493959, sector minimum -3.493959 | final <Q> 3.000000 | largest rise of <H> in a step 2.22e-15 | 1.1 s

spins on python, start in the other sector: DMRG E0 -3.37493260, start <Q> 1.0000, <H> -1.250000 (dense -1.250000)
tau    100: <H> -2.813605, exact -2.982240, error 1.69e-01 | dense trapezoid steps -2.900840 | dense E0 -3.374933, sector minimum -2.982240 | final <Q> 1.000000 | largest rise of <H> in a step 1.28e-01 | 1.8 s

spins on python, start in the ground sector: DMRG E0 -3.37493260, start <Q> 0.0000, <H> -1.750000 (dense -1.750000)
tau    100: <H> -3.374933, exact -3.374933, error 2.22e-15 | dense trapezoid steps -3.374933 | dense E0 -3.374933, sector minimum -3.374933 | final <Q> 0.000000 | largest rise of <H> in a step 1.33e-15 | 1.7 s

fermions on 3, start in the other sector: DMRG E0 -3.49395921, start <Q> 2.0000, <H> 0.000000 (dense 0.000000)
tau     10: <H> -3.048917, exact -3.048917, error 6.60e-13 | dense trapezoid steps -3.048917 | dense E0 -3.493959, sector minimum -3.048917 | final <Q> 2.000000 | largest rise of <H> in a step -5.21e-13 | 0.2 s
tau    100: <H> -2.978634, exact -3.048917, error 7.03e-02 | dense trapezoid steps -2.992068 | dense E0 -3.493959, sector minimum -3.048917 | final <Q> 2.000000 | largest rise of <H> in a step 5.14e-02 | 0.3 s
tau   1000: <H> 1.972642, exact -3.048917, error 5.02e+00 | dense trapezoid steps 1.879314 | dense E0 -3.493959, sector minimum -3.048917 | final <Q> 2.000000 | largest rise of <H> in a step 1.20e+00 | 0.5 s

fermions on 3, start in the ground sector: DMRG E0 -3.49395921, start <Q> 3.0000, <H> 0.000000 (dense 0.000000)
tau     10: <H> -3.493959, exact -3.493959, error 1.19e-08 | dense trapezoid steps -3.493959 | dense E0 -3.493959, sector minimum -3.493959 | final <Q> 3.000000 | largest rise of <H> in a step -5.22e-08 | 0.2 s
tau    100: <H> -3.493959, exact -3.493959, error 0.00e+00 | dense trapezoid steps -3.493959 | dense E0 -3.493959, sector minimum -3.493959 | final <Q> 3.000000 | largest rise of <H> in a step 8.88e-16 | 0.3 s
tau   1000: <H> -3.493959, exact -3.493959, error 4.44e-16 | dense trapezoid steps -3.493959 | dense E0 -3.493959, sector minimum -3.493959 | final <Q> 3.000000 | largest rise of <H> in a step 2.22e-15 | 0.3 s

spins on 3, start in the other sector: DMRG E0 -3.37493260, start <Q> 1.0000, <H> -1.250000 (dense -1.250000)
tau     10: <H> -2.982238, exact -2.982234, error 4.51e-06 | dense trapezoid steps -2.982238 | dense E0 -3.374933, sector minimum -2.982240 | final <Q> 1.000000 | largest rise of <H> in a step -7.33e-06 | 0.4 s
tau    100: <H> -2.813605, exact -2.982240, error 1.69e-01 | dense trapezoid steps -2.900840 | dense E0 -3.374933, sector minimum -2.982240 | final <Q> 1.000000 | largest rise of <H> in a step 1.28e-01 | 0.6 s
tau   1000: <H> -0.485187, exact -2.982240, error 2.50e+00 | dense trapezoid steps -1.913104 | dense E0 -3.374933, sector minimum -2.982240 | final <Q> 1.000000 | largest rise of <H> in a step 3.99e-01 | 0.9 s

spins on 3, start in the ground sector: DMRG E0 -3.37493260, start <Q> 0.0000, <H> -1.750000 (dense -1.750000)
tau     10: <H> -3.374707, exact -3.374685, error 2.20e-05 | dense trapezoid steps -3.374707 | dense E0 -3.374933, sector minimum -3.374933 | final <Q> 0.000000 | largest rise of <H> in a step -3.89e-04 | 0.4 s
tau    100: <H> -3.374933, exact -3.374933, error 4.44e-16 | dense trapezoid steps -3.374933 | dense E0 -3.374933, sector minimum -3.374933 | final <Q> -0.000000 | largest rise of <H> in a step 1.33e-15 | 0.5 s
tau   1000: <H> -3.374933, exact -3.374933, error 1.33e-15 | dense trapezoid steps -3.374933 | dense E0 -3.374933, sector minimum -3.374933 | final <Q> 0.000000 | largest rise of <H> in a step 2.66e-15 | 0.6 s

warnings of the calls: []
largest error: other sector 5.022e+00, ground-state sector (control) 2.202e-05; bound 0.01 on the first, and the control must stay below it
VERDICT: BUG
````
**Reader**: found that a start that holds the lower state with an
amplitude below about 1e-3 stayed at the upper level, silently. Damped
substeps were added for it. Several small admixtures that take over one
after the other stay a documented limit. With `nsteps=16` at tau = 100
the truncation still leaks 1e-4 of energy on `"python"`, without a
warning, and this is open.

### 22. `exponential()` loses every coupling below about 2e-3 of the bandwidth: a spin does not cross a weak link at all, and at `cutoff=1e-8` a uniform chain stands still

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `interop`, `pychain`

**Status**: FIXED in 035555ee. `exponential_dmrg` takes ceil(|dt| W)
steps, W the bandwidth, of the order-8 Taylor polynomial in eight linear
factors, on v2, v3 and `"python"`. `evolve_WF` uses the same steps, and
`julia_live` keeps the second-order ones. NUMBERS CHANGE for
`exponential()` and `evolve_WF`: the spin that crosses a link of 0.005 J
was 4e-16 for the exact 1.695e-5, and the staggered moment of a Neel
state at `cutoff=1e-8` did not move where the exact change is -0.81. The
tests ask for the exact values within 2 percent and within 1e-2
(`tests/test_audit_2026_12_23_evolve.py::test_exponential_keeps_a_weak_bond`,
`tests/test_audit_2026_12_23_evolve.py::test_exponential_at_a_loose_cutoff`).

**Where**: `src/dmrgpy/mpsalgebra.py:96-146`,
`src/dmrgpy/mpscpp3/chain_session.h:2310`, `:15434` and `:15616`,
`src/dmrgpy/pyitensor/chain.py:1635`, `:3735` and `:3834`,
`src/dmrgpy/timeevolution.py` (`evolve_WF`)

The evolution was made of about 1000 W t tiny steps. The operator of one
step is the identity plus a term of size 1e-3, and it was compressed at
a relative cutoff. A weak coupling is then below the cutoff and
disappears from the operator, so more steps make it worse. The norm
stays at one and nothing warns. On 20 sites the bond of the step
operator at a link of 0.02 J is 1, meaning that the two halves of the
chain are decoupled.

Repro, `interop/c1.py`:

````python
"""c1: sc.exponential(-1j*T*H, wf) on DMRG takes 1000*W*T Taylor steps, W the
bandwidth, so one step operator is 1 + tau H + tau^2 H^2/2 with tau =
1/(1000 W) in units of H. That MPO is summed at the chain's cutoff (1e-12 by
default), relative to the weight of the identity, and a bond J' S.S has the
weight 3 (tau J'/4)^2: below J' = 2.3e-3 W (cutoff 1e-12), or 0.23 W (cutoff
1e-8), the bond is cut out of the step operator and never acts.

A. 6 spins, two J=1 trimers joined by a weak link J', from |uuuddd>. The
   spin that crosses the link, 1.5 - <Sz_left>, is exactly 0 without it.
B. a uniform 8-site Heisenberg chain from the Neel state at cutoff=1e-8.
Reference: dense expm built here. Control: the same call with fewer, larger
steps (nt0=), whose Taylor error is larger and where the bond survives."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BOUND = 0.1   # relative error of the transferred spin / of the change of m_st


def site_op(o, i, n):
    return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n-i-1)))


def dense(n, Js, ups, T, obs):
    """<sum_i obs_i Sz_i> after e^{-iTH} from the product state `ups`"""
    sx = np.array([[0, .5], [.5, 0]], complex)
    sy = np.array([[0, -.5j], [.5j, 0]])
    sz = np.diag([.5, -.5]).astype(complex)
    H = 0
    for i, J in enumerate(Js):
        for s in (sx, sy, sz):
            H = H + J*site_op(s, i, n) @ site_op(s, i+1, n)
    v = np.ones(1, complex)
    for u in ups:
        v = np.kron(v, [1, 0] if u else [0, 1])
    v = sla.expm(-1j*T*H) @ v
    O = sum(o*site_op(sz, i, n) for i, o in enumerate(obs))
    return np.vdot(v, O @ v).real


def dmrg(version, n, Js, ups, T, obs, cutoff=None, nt0=None):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    if cutoff is not None:
        sc.cutoff = cutoff
    sc.set_hamiltonian(sum((-1. if u else 1.)*sc.Sz[i]
                           for i, u in enumerate(ups)))
    wf = sc.get_gs()
    H = sum(J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
               + sc.Sz[i]*sc.Sz[i+1]) for i, J in enumerate(Js))
    O = sum(o*sc.Sz[i] for i, o in enumerate(obs))
    start = sc.aMb(wf, O, wf).real
    kw = {} if nt0 is None else {"nt0": nt0}
    t0 = time.time()
    w = sc.exponential(-1j*T*H, wf, **kw)
    dt = time.time() - t0
    n2 = sc.overlap(w, w).real
    return start, sc.aMb(w, O, w).real/n2, n2, dt


worst = 0.
versions = ([3] if cppext.available(3) else []) + ["python"]
print("A. weak link, T=2, transferred spin (exact 0 with no link)")
n, T, ups = 6, 2.0, [1, 1, 1, 0, 0, 0]
obs = [1, 1, 1, 0, 0, 0]
for v in versions:
    for Jp in ([0.05, 0.02, 0.01, 0.005] if v == 3 else [0.02, 0.005]):
        Js = [1, 1, Jp, 1, 1]
        ex = 1.5 - dense(n, Js, ups, T, obs)
        _, m, n2, dt = dmrg(v, n, Js, ups, T, obs)
        _, mc, n2c, _ = dmrg(v, n, Js, ups, T, obs, nt0=200)
        r = (1.5-m)/ex
        print("  v=%-6s J'=%.3f exact %.6e default %.6e ratio %.4f "
              "norm2 %.6f (%.1f s) | control nt0=200 ratio %.4f norm2 %.6f"
              % (v, Jp, ex, 1.5-m, r, n2, dt, (1.5-mc)/ex, n2c), flush=True)
        worst = max(worst, abs(r-1.))
print("B. uniform chain, cutoff=1e-8, T=0.5, change of the staggered moment")
n, T, ups = 8, 0.5, [1, 0]*4
obs = [(-1)**i for i in range(n)]
for v in versions:
    ex = dense(n, [1]*(n-1), ups, T, obs) - n/2.
    s, m, n2, dt = dmrg(v, n, [1]*(n-1), ups, T, obs, cutoff=1e-8)
    _, mc, _, _ = dmrg(v, n, [1]*(n-1), ups, T, obs, cutoff=1e-8, nt0=40)
    r = (m-s)/ex
    print("  v=%-6s exact %.6e default %.6e ratio %.4f norm2 %.6f (%.1f s) "
          "| control nt0=40 ratio %.4f" % (v, ex, m-s, r, n2, dt, (mc-s)/ex),
          flush=True)
    worst = max(worst, abs(r-1.))
print("largest relative error of the default call: %.3g (bound %.2g)"
      % (worst, BOUND))
print("VERDICT: %s" % ("BUG" if not worst <= BOUND else "OK"))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
A. weak link, T=2, transferred spin (exact 0 with no link)
  v=3      J'=0.050 exact 1.691421e-03 default 1.688567e-03 ratio 0.9983 norm2 1.000000 (1.2 s) | control nt0=200 ratio 1.0001 norm2 1.000000
  v=3      J'=0.020 exact 2.710787e-04 default 2.723964e-04 ratio 1.0049 norm2 1.000000 (1.1 s) | control nt0=200 ratio 1.0002 norm2 1.000000
  v=3      J'=0.010 exact 6.779904e-05 default 7.003710e-05 ratio 1.0330 norm2 1.000000 (1.0 s) | control nt0=200 ratio 1.0003 norm2 1.000000
  v=3      J'=0.005 exact 1.695304e-05 default 4.440892e-16 ratio 0.0000 norm2 1.000000 (0.8 s) | control nt0=200 ratio 1.0004 norm2 1.000000
  v=python J'=0.020 exact 2.710787e-04 default 2.723948e-04 ratio 1.0049 norm2 1.000000 (9.0 s) | control nt0=200 ratio 1.0002 norm2 1.000000
  v=python J'=0.005 exact 1.695304e-05 default 1.554312e-15 ratio 0.0000 norm2 1.000000 (8.4 s) | control nt0=200 ratio 1.0004 norm2 1.000000
B. uniform chain, cutoff=1e-8, T=0.5, change of the staggered moment
  v=3      exact -8.136644e-01 default 0.000000e+00 ratio -0.0000 norm2 0.999872 (2.2 s) | control nt0=40 ratio 1.0004
  v=python exact -8.136644e-01 default 1.332268e-15 ratio -0.0000 norm2 0.999872 (3.2 s) | control nt0=40 ratio 1.0004
largest relative error of the default call: 1 (bound 0.1)
VERDICT: BUG
````
Repro, `pychain/c1.py`:

````python
"""c1: exp(-iHt)|wf> on "python" loses every coupling below about 2.3e-3 of
the bandwidth: the step operator 1 + tau*H is compressed at a relative
weight of 1e-12 against the identity, and tau*W = 1e-3 by default.
Two spins, H = B (Sz0+Sz1) + c S0.S1, start |x+ y+>. The field is a common
rotation about z, so |<Sz_0>(t)| = |sin(c t)|/4 exactly."""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys, time
sys.path.insert(0, "<src>")
import numpy as np
from scipy.linalg import expm
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.pyitensor import chain as pch
from dmrgpy.pyitensor.tensor import commonIndex
print("dmrgpy from", dmrgpy.__file__)

B, t = 1.0, 6.0
sx = np.array([[0, 1], [1, 0]])/2; sy = np.array([[0, -1j], [1j, 0]])/2
sz = np.diag([1, -1])/2; one = np.eye(2)

def exact(c):
    H = B*(np.kron(sz, one) + np.kron(one, sz))
    for s in (sx, sy, sz): H = H + c*np.kron(s, s)
    v = np.kron([1, 1], [1, 1j])/2
    v = expm(-1j*t*H) @ v
    return (v.conj() @ np.kron(sz, one) @ v).real

def run(c, cutoff=None):
    sc = spinchain.Spin_Chain(["S=1/2"]*2, itensor_version="python")
    if cutoff is not None: sc.cutoff = cutoff
    sc.set_hamiltonian(-1*sc.Sx[0] - 1*sc.Sy[1]) # its ground state is |x+ y+>
    wf = sc.get_gs()
    h = B*(sc.Sz[0] + sc.Sz[1]) + c*sc.SS(0, 1)
    t0 = time.time()
    wf1 = sc.exponential(-1j*t*h, wf)
    return sc.vev(sc.Sz[0], wf=wf1).real, time.time() - t0

print("bandwidth about 2, t = %g, about %d steps of the default" % (t, 2000*t))
ec = exact(2e-2); vc, dt = run(2e-2)
print("control c=2e-2 (c/W=1e-2):  exact %+.6e  exponential %+.6e  (%.1f s)" % (ec, vc, dt))
e = exact(3e-3); v, dt = run(3e-3)
print("c=3e-3 (c/W=1.5e-3):        exact %+.6e  exponential %+.6e  (%.1f s)" % (e, v, dt))

old = pch.Chain._sum_mpo # proposed: the step operator kept at rounding
pch.Chain._sum_mpo = lambda self, a, b: pch.mps_sum(a, b, cutoff=1e-28, maxdim=self.maxm)
vp, dt = run(3e-3)
pch.Chain._sum_mpo = old
print("same, step operator at 1e-28: exponential %+.6e  (%.1f s)" % (vp, dt))

# the size of the effect on a chain: the weakest link that survives in the
# step operator of a 20-site Heisenberg chain with one weak link
n = 20; W = 0.6931*n # E_max - E_min of the uniform chain, per site ln 2
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
sc.maxm, sc.nsweeps = 10, 2
for c in (0.1, 0.05, 0.02):
    h = 0
    for i in range(n-1): h = h + (c if i == n//2-1 else 1.0)*sc.SS(i, i+1)
    sc.set_hamiltonian(h); sc.gs_energy()
    s = sc._session
    U = s._custom_exp(s._mpo(h.to_terms()), -1j/(1000*W))
    b = commonIndex(U.A(n//2), U.A(n//2+1))
    print("20 sites, weak link %.2f J: bond of the step operator there = %d "
          "(1 or 2 means the link is gone)" % (c, b.dim))

bad = abs(v - e) > 0.2*abs(e) and abs(vc - ec) < 0.05*abs(ec)
print("relative error: control %.2e, weak coupling %.2e, patched %.2e" %
      (abs(vc-ec)/abs(ec), abs(v-e)/abs(e), abs(vp-e)/abs(e)))
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
<scratch>/hunt/pychain/c1.py:60: RuntimeWarning: the DMRG ground state did not converge: the energy changed by 1.33e-06 over the last of 2 sweeps, above 1e-09 of the energy scale of H (54.3); the energy and state are returned as they are. R
  sc.set_hamiltonian(h); sc.gs_energy()
<scratch>/hunt/pychain/c1.py:60: RuntimeWarning: the DMRG ground state did not converge: the energy changed by 2.53e-07 over the last of 2 sweeps, above 1e-09 of the energy scale of H (54.2); the energy and state are returned as they are. R
  sc.set_hamiltonian(h); sc.gs_energy()
<scratch>/hunt/pychain/c1.py:60: RuntimeWarning: the DMRG ground state did not converge: the energy changed by 1.11e-06 over the last of 2 sweeps, above 1e-09 of the energy scale of H (54.1); the energy and state are returned as they are. R
  sc.set_hamiltonian(h); sc.gs_energy()
dmrgpy from <src>/dmrgpy/__init__.py
bandwidth about 2, t = 6, about 12000 steps of the default
control c=2e-2 (c/W=1e-2):  exact -2.992805e-02  exponential -2.992805e-02  (4.9 s)
c=3e-3 (c/W=1.5e-3):        exact -4.499757e-03  exponential -6.201630e-12  (2.6 s)
same, step operator at 1e-28: exponential -4.499878e-03  (5.0 s)
20 sites, weak link 0.10 J: bond of the step operator there = 4 (1 or 2 means the link is gone)
20 sites, weak link 0.05 J: bond of the step operator there = 2 (1 or 2 means the link is gone)
20 sites, weak link 0.02 J: bond of the step operator there = 1 (1 or 2 means the link is gone)
relative error: control 4.93e-11, weak coupling 1.00e+00, patched 2.70e-05
VERDICT: BUG
````
### 23. `exponential()` takes about 1000 W t applications of a second-order step: 5 and 13 times slower than an order-8 step, and less accurate

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `interop`

**Status**: FIXED in 035555ee, with the finding above. The times below
are those of the probe
(`tests/test_audit_2026_12_23_evolve.py::test_exponential_against_the_dense_matrix`,
`tests/test_audit_2026_12_23_evolve.py::test_too_few_steps_are_raised`,
`tests/test_audit_2026_12_23_evolve.py::test_number_of_steps_with_the_band_on_one_side`,
`tests/test_audit_2026_12_23_evolve.py::test_evolve_wf_at_times_in_any_order`).

**Where**: as in the finding above, and `src/dmrgpy/thermal.py:223-320`,
which had the scheme already

On v3 with 10 sites the call went from 2.355 to 0.447 s and the error
from 1.1e-4 to 7.0e-8. On `"python"` with 8 sites it went from 6.701 to
0.502 s and from 5.8e-5 to 3.2e-8.

Repro, `interop/c2.py`:

````python
"""c2 (optimization): sc.exponential(-1j*T*H, wf) makes 1000*W*T MPO
applications of a second-order Taylor step (plus two DMRG solves for W).
Proposed: the scheme thermal.anneal() already has, nst = ceil(W T) steps of
the order-8 Taylor polynomial of exp(-i T (H-E_ref)/nst), E_ref the middle
of the spectrum, applied as its 8 linear factors, times the phase
exp(-i T E_ref): 8 W T applications of an MPO of the bond of H.
Reference: dense expm (8 sites). Both timings include the bandwidth solves."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import cProfile, pstats
from math import factorial
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext, mpsalgebra
print("dmrgpy from", dmrgpy.__file__)


def proposed(sc, H, wf, T, order=8):
    lo = sc.lowest_eigenvalue(H)
    hi = -sc.lowest_eigenvalue(-1*H)
    eref, W = 0.5*(lo+hi), max(hi-lo, 0.)
    nst = max(1, int(np.ceil(W*abs(T))))
    z = -1j*T/nst                       # one step is p_k(z (H-eref))
    roots = np.roots([1./factorial(j) for j in range(order, -1, -1)])
    facs = [sc.toMPO((1.+z*eref/r) - (z/r)*H) for r in roots]
    for _ in range(nst):
        for f in facs:
            wf = f*wf
    return wf*np.exp(-1j*T*eref), nst*order


def setup(version, n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
    wf = sc.get_gs()                    # Neel state
    H = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    return sc, wf, H


def readings(sc, w, w0, n):
    n2 = sc.overlap(w, w).real
    return np.array([sc.overlap(w0, w)] +
                    [sc.aMb(w, sc.Sz[i], w)/n2 for i in range(n)])


def dense(n, T):
    import scipy.sparse as sp
    from scipy.sparse.linalg import expm_multiply
    sz = sp.diags([.5, -.5]).tocsr()
    pl = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
    at = lambda o, i: sp.kron(sp.kron(sp.identity(2**i), o),
                              sp.identity(2**(n-i-1)), format="csr")
    H = 0
    for i in range(n-1):
        f = at(pl, i) @ at(pl.T.tocsr(), i+1)
        H = H + at(sz, i) @ at(sz, i+1) + .5*(f + f.T)
    v0 = np.ones(1)
    for i in range(n):                  # ground state of (-1)^i Sz_i
        v0 = np.kron(v0, [0, 1] if i % 2 == 0 else [1, 0])
    v = expm_multiply(-1j*T*H.tocsc(), v0.astype(complex))
    return np.array([np.vdot(v0, v)] +
                    [np.vdot(v, at(sz, i) @ v) for i in range(n)])


ok = True
gains = []
versions = ([3] if cppext.available(3) else []) + ["python"]
for v in versions:
    n, T = (10, 0.5) if v == 3 else (8, 0.5)
    ref = dense(n, T)
    sc, w0, H = setup(v, n)
    sc.exponential(-1j*T*H, w0, nt0=5)  # warm up
    proposed(sc, H, w0, T)
    reps = 3 if v == 3 else 1
    told = tnew = np.inf
    for _ in range(reps):
        t0 = time.time(); a = sc.exponential(-1j*T*H, w0)
        told = min(told, time.time()-t0)
    for _ in range(3):
        t0 = time.time(); b, napp = proposed(sc, H, w0, T)
        tnew = min(tnew, time.time()-t0)
    ra, rb = readings(sc, a, w0, n), readings(sc, b, w0, n)
    ea, eb = np.abs(ra-ref).max(), np.abs(rb-ref).max()
    gains.append(told/tnew)
    ok = ok and eb <= max(ea, 1e-6)
    print("v=%-6s n=%d T=%.1f present %.3f s (error %.1e) proposed %.3f s "
          "(error %.1e, %d applications) speedup %.1fx max|diff| %.1e"
          % (v, n, T, told, ea, tnew, eb, napp, told/tnew,
             np.abs(ra-rb).max()), flush=True)
# where the time of one present call goes
sc, w0, H = setup(versions[0], 10)
pr = cProfile.Profile(); pr.enable()
sc.exponential(-0.5j*H, w0)
pr.disable()
st = pstats.Stats(pr)
app = sum(x[3] for k, x in st.stats.items() if "exponential_apply" in k[2])
print("share of exponential_apply in one present call: %.2f"
      % (app/max(st.total_tt, 1e-12)))
print("smallest speedup %.1fx, accuracy no worse than present or 1e-6: %s"
      % (min(gains), ok))
print("VERDICT: %s (bound: 1.3x with the accuracy kept)"
      % ("BUG" if min(gains) >= 1.3 and ok else "OK"))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
v=3      n=10 T=0.5 present 2.355 s (error 1.1e-04) proposed 0.447 s (error 7.0e-08, 32 applications) speedup 5.3x max|diff| 1.1e-04
v=python n=8 T=0.5 present 6.701 s (error 5.8e-05) proposed 0.502 s (error 3.2e-08, 24 applications) speedup 13.4x max|diff| 5.8e-05
share of exponential_apply in one present call: 0.79
smallest speedup 5.3x, accuracy no worse than present or 1e-6: True
VERDICT: BUG (bound: 1.3x with the accuracy kept)
````
**Reader**: looked at `nt0=`, the number of steps given by the user. The
centre of the band is used when it had to be solved, and the call warns
and takes more steps when a step would leave the range where the
polynomial is good. For a spin of 5/2 with `nt0=9` the error was 2.8e-2,
against 3.2e-6 with the default.

### 24. The two-particle density matrix applies one four-fermion MPO per entry: 182 times the time of one four-point tensor on `"python"`

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `interop`

**Status**: FIXED in 6c8f0ae7, from the four-point tensor by one
anticommutation. NUMBERS CHANGE in one case: a state given by `wf=` is
now read as a normalized one
(`tests/test_audit_2026_12_23_readers2.py::test_two_particle_density_matrix_is_the_ed_one`,
`tests/test_audit_2026_12_23_readers2.py::test_two_particle_density_matrix_of_a_spinful_chain`,
`tests/test_audit_2026_12_23_readers2.py::test_two_particle_density_matrix_in_a_spin_sector`).

**Where**: `src/dmrgpy/entropytk/correlationentropy.py:203-243`,
`src/dmrgpy/fermionchain.py` (`get_two_particle_density_matrix`)

There are (n(n-1)/2)^2 entries. On `"python"` the call went from 3.780
to 0.0207 s. On v3 it went from 0.953 to 0.2547 s at 8 sites and from
4.530 to 0.7673 s at 10 sites.

Repro, `interop/c3.py`:

````python
"""c3 (optimization): fc.get_two_particle_density_matrix() applies one
four-fermion MPO and takes one overlap per entry, (n(n-1)/2)^2 entries. The
same matrix follows from the four-point tensor T[i,j,k,l] =
<c+_i c_j c+_k c_l>, which has a batched or one-sweep engine, and the
correlation matrix C:
   <c+_i c+_j c_l c_k> = T[i,k,j,l] - delta_jk C[i,l].
Reference for both: ED at n=5 and the trace N(N-1)/2."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import itertools
import numpy as np
import dmrgpy
from dmrgpy import fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)


def chain(n, version):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n-1):   # complex hoppings: a wrong index order shows
        h = h + np.exp(0.3j*(i+1))*fc.Cdag[i]*fc.C[i+1] \
            + 0.7*fc.N[i]*fc.N[i+1]
    for i in range(n-2):
        h = h + 0.4j*fc.Cdag[i]*fc.C[i+2]
    for i in range(n):
        h = h + (0.2*(-1)**i - 0.5)*fc.N[i]
    fc.set_hamiltonian(h + h.get_dagger())
    fc.maxm = 40
    return fc


def proposed(fc, wf):
    T = np.asarray(wf.get_four_correlation_tensor())
    C = np.asarray(fc.get_correlation_matrix(wf=wf))
    n = C.shape[0]
    G = np.transpose(T, (0, 2, 1, 3)).copy()   # G[i,j,k,l] = T[i,k,j,l]
    for j in range(n):
        G[:, j, j, :] -= C
    I, J = np.triu_indices(n, 1)               # pairs i<j, row-major
    return G[I[:, None], J[:, None], I[None, :], J[None, :]]


ok, gains = True, []
versions = ([3] if cppext.available(3) else []) + ["python"]
for v in versions:
    fc = chain(5, v)
    wf = fc.get_gs()
    we = fc.get_gs(mode="ED")
    ref = np.array([[we.dot((fc.Cdag[i]*fc.Cdag[j]*fc.C[l]*fc.C[k])*we)
                     for k, l in itertools.combinations(range(5), 2)]
                    for i, j in itertools.combinations(range(5), 2)])
    a = fc.get_two_particle_density_matrix(wf=wf)
    b = proposed(fc, wf)
    print("v=%-6s n=5 against ED: present %.1e proposed %.1e"
          % (v, np.abs(a-ref).max(), np.abs(b-ref).max()), flush=True)
    ok = ok and np.abs(b-ref).max() < 1e-5
    for n in ([8, 10] if v == 3 else [8]):
        fc = chain(n, v)
        wf = fc.get_gs()
        proposed(fc, wf)                       # warm up
        tnew = np.inf
        for _ in range(3):
            t0 = time.time(); b = proposed(fc, wf)
            tnew = min(tnew, time.time()-t0)
        told = np.inf
        for _ in range(3 if (v == 3 and n == 8) else 1):
            t0 = time.time(); a = fc.get_two_particle_density_matrix(wf=wf)
            told = min(told, time.time()-t0)
        N = sum(fc.N[i] for i in range(n))
        npair = (wf.aMb(N*N, wf) - wf.aMb(N, wf)).real/2
        d = np.abs(a-b).max()
        gains.append(told/tnew)
        ok = ok and d < 1e-6
        print("v=%-6s n=%d present %.3f s proposed %.4f s speedup %.0fx "
              "max|diff| %.1e trace - pairs: %.1e %.1e"
              % (v, n, told, tnew, told/tnew, d, np.trace(a).real-npair,
                 np.trace(b).real-npair), flush=True)
print("the timed function is the whole call (share 1.0); smallest speedup "
      "%.1fx, agreement %s" % (min(gains), ok))
print("VERDICT: %s (bound: 1.3x with max|diff| < 1e-6)"
      % ("BUG" if min(gains) >= 1.3 and ok else "OK"))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
v=3      n=5 against ED: present 4.3e-13 proposed 4.3e-13
v=3      n=8 present 0.953 s proposed 0.2547 s speedup 4x max|diff| 1.5e-15 trace - pairs: 1.8e-15 -8.9e-16
v=3      n=10 present 4.530 s proposed 0.7673 s speedup 6x max|diff| 3.3e-09 trace - pairs: 0.0e+00 -8.9e-15
v=python n=5 against ED: present 3.0e-11 proposed 3.0e-11
v=python n=8 present 3.780 s proposed 0.0207 s speedup 182x max|diff| 1.3e-15 trace - pairs: -1.5e-14 -2.1e-14
the timed function is the whole call (share 1.0); smallest speedup 3.7x, agreement True
VERDICT: BUG (bound: 1.3x with max|diff| < 1e-6)
````
### 25. The entropies of all the cuts of a v3 state move the orthogonality centre once per bond: 19 times the time of one sweep at 40 sites

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `interop`

**Status**: FIXED in 6c8f0ae7, `entropy._array_entropies` reads all the
cuts from one sweep over the arrays
(`tests/test_audit_2026_12_23_readers2.py::test_bond_entropies_of_a_v3_state_from_one_sweep`).

**Where**: `src/dmrgpy/entropy.py:16-88`,
`src/dmrgpy/mpscpp3/chain_session.h:2405-2417`

The time went from 0.761 to 0.0403 s at 40 sites, and the gain is 28 at
60 sites. The entropies agree to 3.1e-15.

Repro, `interop/c4.py`:

````python
"""c4 (optimization): on itensor_version=3, the default backend, the entropy
of every cut (wf.get_entropy(), get_CFT_central_charge()) takes, per bond,
one overlap, one copy and one position(b) from the site 1: O(L^2 chi^3).
Proposed: read the site arrays once (mpsinterop.export_arrays) and take the
Schmidt values of every cut from one sweep, O(L chi^3), as "python" has done
since 2026-12-13 (entropy.all_bond_entropies). Reference: the per-bond
values themselves and, at 10 sites, the SVD of the dense ED vector."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, cppext, entropy, mpsinterop
print("dmrgpy from", dmrgpy.__file__)


def one_sweep(wf):
    """The entropy of the cuts 1..L-1 of the normalized state"""
    A = [np.asarray(a) for a in mpsinterop.export_arrays(wf)]
    if all(np.abs(a.imag).max() == 0. for a in A):
        A = [a.real for a in A]
    L = len(A)
    R = np.ones((1, 1))
    for k in range(L-1, 0, -1):         # right-orthonormal, nothing cut
        M = np.tensordot(A[k], R, axes=(2, 0))
        l, d, r = M.shape
        Q, X = sla.qr(M.reshape(l, d*r).conj().T, mode="economic",
                      check_finite=False)
        A[k] = Q.conj().T.reshape(-1, d, r)
        R = X.conj().T
    C = np.tensordot(A[0], R, axes=(2, 0))
    out = []
    for k in range(L-1):                # C is the centre tensor of site k
        l, d, r = C.shape
        U, s, Vh = sla.svd(C.reshape(l*d, r), full_matrices=False,
                           check_finite=False)
        p = s**2/np.sum(s**2)
        p = p[p > 1e-12]
        out.append(-np.sum(p*np.log(p)))
        C = np.tensordot(s[:, None]*Vh, A[k+1], axes=(1, 0))
    return np.abs(np.array(out))


def chain(L, maxm):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=3)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(L-1)))
    sc.maxm, sc.nsweeps = maxm, 6
    return sc


if not cppext.available(3):
    print("v3 is not compiled here\nVERDICT: OK")
    sys.exit(0)
sc = chain(10, 40)
wf = sc.get_gs()
v = np.asarray(sc.get_gs(mode="ED").v).reshape(-1)
ref = []
for b in range(1, 10):
    p = np.linalg.svd(v.reshape(2**b, -1), compute_uv=False)**2
    p = p[p > 1e-12]
    ref.append(-np.sum(p*np.log(p)))
# the cut b against the left or right block gives the same entropy, and the
# open chain is symmetric, so the order of the ED basis does not matter
print("L=10 against ED: per bond %.1e one sweep %.1e"
      % (np.abs(entropy.all_bond_entropies(sc, wf)-ref).max(),
         np.abs(one_sweep(wf)-ref).max()), flush=True)
gains, ok = [], True
for L, m in ((20, 64), (40, 64), (60, 64)):
    sc = chain(L, m)
    wf = sc.get_gs()
    one_sweep(wf); wf.get_bond_entropy(0, 1)   # warm up
    told = tnew = np.inf
    for _ in range(3):
        t0 = time.time(); a = entropy.all_bond_entropies(sc, wf)
        told = min(told, time.time()-t0)
        t0 = time.time(); b = one_sweep(wf)
        tnew = min(tnew, time.time()-t0)
    d = np.abs(a-b).max()
    ok = ok and d < 1e-9
    gains.append(told/tnew)
    print("L=%d maxm=%d per bond %.3f s one sweep %.4f s speedup %.1fx "
          "max|diff| %.1e" % (L, m, told, tnew, told/tnew, d), flush=True)
print("the timed function is the whole of get_entropy() (share 1.0)")
print("VERDICT: %s (bound: 1.3x at L=40 with max|diff| < 1e-9)"
      % ("BUG" if gains[1] >= 1.3 and ok else "OK"))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
L=10 against ED: per bond 7.3e-12 one sweep 7.3e-12
L=20 maxm=64 per bond 0.089 s one sweep 0.0095 s speedup 9.4x max|diff| 2.6e-15
L=40 maxm=64 per bond 0.761 s one sweep 0.0403 s speedup 18.9x max|diff| 2.9e-15
L=60 maxm=64 per bond 1.990 s one sweep 0.0712 s speedup 28.0x max|diff| 3.1e-15
the timed function is the whole of get_entropy() (share 1.0)
VERDICT: BUG (bound: 1.3x at L=40 with max|diff| < 1e-9)
````
**Reader**: changed the chain of the test, which was symmetric under a
mirror. Entropies in the reversed order would have passed.

### 26. The mutual information contracts the whole chain once per matrix element of a density matrix: 94 times the time of one contraction

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `pychain`

**Status**: FIXED in 2b9fea0c. `densitymatrix.site_and_pair_dms` gives
the density matrices of two sites and of the pair from one contraction,
and it works for spins above 1/2 too
(`tests/test_audit_2026_12_23_pyreal.py::test_density_matrices_of_spin_one_half`,
`tests/test_audit_2026_12_23_pyreal.py::test_density_matrices_of_mixed_spins`,
`tests/test_audit_2026_12_23_pyreal.py::test_density_matrices_of_fermions`,
`tests/test_audit_2026_12_23_pyreal.py::test_singlets_of_spin_five_halves`).

**Where**: `src/dmrgpy/densitymatrix.py` (`reduced_dm_projective`),
`src/dmrgpy/entropy.py` (`site_entropy`, `pair_entropy`,
`mutual_information`)

A pair of spins 1/2 needs 24 matrix elements, each with its own MPO. Six
pairs went from 0.6891 to 0.0074 s in the probe, with a difference of
4.7e-15. The ED column of the output counts the sites from the other
end.

Repro, `pychain/c3.py`:

````python
"""c3: get_site_entropy, get_pair_entropy and get_mutual_information build
one MPO and contract the whole chain per matrix element (4 + 4 + 16 for one
mutual information). One contraction of the sites between i and j gives the
three density matrices."""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
import sys, time
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import spinchain
from dmrgpy.pyitensor.tensor import commonIndex
from dmrgpy.entropy import entropy_dm

def site_array(psi, k): # (left link, site, right link)
    A = psi.A(k); n = psi.length()
    l = commonIndex(psi.A(k-1), A) if k > 1 else None
    r = commonIndex(A, psi.A(k+1)) if k < n else None
    s = next(x for x in A.inds if x.hastags("Site"))
    a = np.asarray(A.transpose_to([x for x in (l, s, r) if x is not None]))
    return a.reshape(l.dim if l else 1, s.dim, r.dim if r else 1)

def pair_dm(wf, i, j): # i < j, from 0; rho[s,t,s',t']
    psi = wf.cpp_handle.copy()
    psi.position(i+1)
    T = site_array(psi, i+1)
    E = np.einsum("lsa,ltb->stab", T, T.conj())
    E = E/np.einsum("ssaa->", E).real
    for k in range(i+2, j+1):
        A = site_array(psi, k)
        X = np.tensordot(E, A, axes=(2, 0))               # s s' b u c
        E = np.tensordot(X, A.conj(), axes=([2, 3], [0, 1])) # s s' c d
    A = site_array(psi, j+1)
    X = np.tensordot(E, A, axes=(2, 0))                   # s s' b t r
    R = np.tensordot(X, A.conj(), axes=([2, 4], [0, 2]))  # s s' t t'
    return R.transpose(0, 2, 1, 3)

def mutual(wf, i, j):
    R = pair_dm(wf, i, j); d, e = R.shape[:2]
    return (entropy_dm(np.einsum("atbt->ab", R)) + entropy_dm(np.einsum("sasb->ab", R))
            - entropy_dm(R.reshape(d*e, d*e)))

n = 10
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
h = 0
for i in range(n-1): h = h + sc.SS(i, i+1)
h = h + 0.3*sc.Sx[0] + 0.2*sc.Sz[3] + 0.1*sc.Sy[6]
sc.set_hamiltonian(h)
t0 = time.time(); wf = sc.get_gs(); tgs = time.time()-t0
pairs = [(0, 1), (0, 5), (0, 9), (2, 7), (4, 5), (8, 9)]

def best(f):
    f(); ts = []
    for _ in range(3):
        t0 = time.time(); out = f(); ts.append(time.time()-t0)
    return np.array(out), min(ts)

a, ta = best(lambda: [sc.get_mutual_information(wf, i, j) for i, j in pairs])
b, tb = best(lambda: [mutual(wf, i, j) for i, j in pairs])
# exact reference: the density matrices of the dense vector of ED
v = np.asarray(sc.get_gs(mode="ED").v).reshape([2]*n)
def exact(i, j):
    def S(keep):
        M = np.moveaxis(v, keep, range(len(keep))).reshape(2**len(keep), -1)
        p = np.linalg.svd(M, compute_uv=False)**2
        p = p[p > 1e-15]; return -np.sum(p*np.log(p))
    return S([i]) + S([j]) - S([i, j])
ed = np.array([exact(i, j) for i, j in pairs])
d = np.max(np.abs(a-b))
print("mutual information, now   :", np.round(a.real, 8))
print("mutual information, sweep :", np.round(b.real, 8))
print("ED                        :", np.round(ed, 8), " (site order of ED assumed 0..n-1)")
print("max|now-sweep| %.1e, max|sweep-ED| %.1e" % (d, np.max(np.abs(b-ed))))
print("%d pairs: now %.4f s, sweep %.4f s, ratio %.1f; ground state %.2f s" % (len(pairs), ta, tb, ta/tb, tgs))
print("the whole %d-pair map would take %.2f s now and %.2f s by the sweep" %
      (n*(n-1)//2, ta/len(pairs)*n*(n-1)/2, tb/len(pairs)*n*(n-1)/2))
print("VERDICT: BUG" if d < 1e-8 and ta/tb >= 1.3 else "VERDICT: OK")
````
Observed:

````
mutual information, now   : [0.84775493 0.02745441 0.00700218 0.02922003 0.66254845 0.97057199]
mutual information, sweep : [0.84775493 0.02745441 0.00700218 0.02922003 0.66254845 0.97057199]
ED                        : [0.97057199 0.03494126 0.00700218 0.02922003 0.66254845 0.84775493]  (site order of ED assumed 0..n-1)
max|now-sweep| 4.7e-15, max|sweep-ED| 1.2e-01
6 pairs: now 0.6891 s, sweep 0.0074 s, ratio 93.6; ground state 0.38 s
the whole 45-pair map would take 5.17 s now and 0.06 s by the sweep
VERDICT: BUG
````
**Reader**: made the tests check that the contracted route is the one
that ran.

### 27. The excited states of a conserved sector on `"python"` run in complex numbers for a real Hamiltonian: 1.9 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `pydmrg`

**Status**: FIXED in 2b9fea0c, real start and real MPO in a sector as
without one
(`tests/test_audit_2026_12_23_pyreal.py::test_excited_states_of_a_sector`).

**Where**: `src/dmrgpy/pyitensor/chain.py:1324-1332` (`excited_states`),
`:3441-3459` (`_default_mps`)

The time went from 1.68 to 0.89 s, with the same error of 1.3e-11
against ED. `submode="SECTOR"` gains too, since it solves these states.

Repro, `pydmrg/c2.py`:

````python
"""pydmrg c2 (optimization): the excited states of a conserved sector on
itensor_version="python" run in complex128 for a real H, because
Chain.excited_states turns real arithmetic on only outside a sector. The
reason given (a complex sector start) is gone: sector.sector_mps has
real=True since the block route. The patch below is excited_states with the
sector start, H + penalty and the penalty taken real. Reference: ED in the
same sector."""
import time
import numpy as np
from dmrgpy import spinchain
from dmrgpy.pyitensor import chain as C
from dmrgpy.pyitensor import backend as bk, sector as sectortk, dmrg as D
from dmrgpy.pyitensor.mpsalgebra import real_copy, complex_copy_inplace, inner

present = C.Chain.excited_states
USED, SPENT = [], []
# every solve runs exactly nsweeps sweeps (no early stop, no extension), so
# that the two versions are timed on the same number of sweeps
D.EXCITED_STOP_TOL = 0
_sweeps = C.dmrg_excited
def timed(*a, **k):
    t0 = time.perf_counter(); e = _sweeps(*a, **k); SPENT.append(time.perf_counter() - t0)
    return e
C.dmrg_excited = timed
PROD = sectortk.sector_product_mps

def real_start(self):
    """The sector start with real coefficients, in float64: built so from
    float64 product states, or else built complex and taken real, as
    qndmrg.sector_gs does"""
    args = (self.sites, self.sector, int(self.maxm))
    seed = self._sector_seed()
    try:
        with bk.real_arithmetic():
            sectortk.sector_product_mps = lambda st, p: real_copy(PROD(st, p))
            psi = sectortk.sector_mps(*args, seed=seed, real=True)
        if psi.A(2).array.dtype == np.float64: return psi
    except Exception as e:
        print("  float64 build of the start failed:", repr(e))
    finally:
        sectortk.sector_product_mps = PROD
    psi = sectortk.sector_mps(*args, seed=seed, real=True)
    with bk.real_arithmetic():
        out = real_copy(psi)
    return psi if out is None else out

def patched(self, n, scale_lagrange=1.0, do_gram_schmidt=False):
    if self.wf0 is None: self.gs_energy()
    sweeps = self._make_sweeps()
    psi0 = self.wf0.copy(); psi0.normalize()
    bandwidth = self._bandwidth()
    weight = bandwidth*scale_lagrange
    Hs, P = self._solve_H(), self._penalty_mpo()
    with bk.real_arithmetic():
        Hr, Pr, p0 = C._real_mpo(Hs), C._real_mpo(P), real_copy(psi0)
    if Hr is None or Pr is None or p0 is None:
        USED.append("complex"); return present(self, n, scale_lagrange, do_gram_schmidt)
    wfs = [p0]
    for _ in range(1, n):
        for attempt in range(C._EXCITED_SECTOR_TRIES):
            self._sector_draws += 1
            psi1 = real_start(self)
            USED.append(str(psi1.A(2).array.dtype))
            with bk.real_arithmetic():
                C.dmrg_excited(psi1, Hr, wfs, weight, sweeps, penalty=Pr,
                               stop_scale=bandwidth, record=[],
                               shift=self._h_constant())
                psi1.normalize()
            if self._sector_deviation(psi1) <= 1e-6: break
        self._check_in_sector(psi1, "excited_states")
        wfs.append(psi1)
    wfs = [complex_copy_inplace(w.copy()) for w in wfs]
    if do_gram_schmidt: wfs = self._gram_schmidt(wfs)
    for w in wfs: self._grade(w, "excited_states")
    return ([inner(w, self.H, w).real for w in wfs],
            [self._energy_fluctuation(w, self.H) for w in wfs], wfs)

n, two_sz, nex = 14, 0, 2
np.random.seed(3)
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
sc.maxm, sc.nsweeps = 48, 5
h = 0
for i in range(n - 1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.6*sc.Sz[i]*sc.Sz[i+1]
for i in range(n): h = h + 0.15*np.cos(1.7*i)*sc.Sz[i]
sc.set_hamiltonian(h)
sc.set_conserved_sector(Sz=two_sz)
sc.gs_energy()

def call(): return np.sort(np.real(sc.get_excited(n=nex, purify=False)))
t, r = {0: [], 1: []}, {}
for rep in range(3):          # the first pair also warms the band edges up
    for on in (0, 1):
        C.Chain.excited_states = patched if on else present
        del SPENT[:]
        t0 = time.perf_counter(); r[on] = call(); t[on].append(time.perf_counter() - t0)
        print("  rep %d %s %.2f s, %d solves of %d sweeps, %.0f%% of the call in them"
              % (rep, "float64" if on else "present", t[on][-1], len(SPENT), sc.nsweeps,
                 100*sum(SPENT)/t[on][-1]), flush=True)
C.Chain.excited_states = present
print("route of the patched solves:", sorted(set(USED)))

ref = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
ref.set_hamiltonian(h); ref.set_conserved_sector(Sz=two_sz)
ed = np.sort(np.real(ref.get_excited(n=nex, mode="ED")))
sp = min(t[0])/min(t[1])
d0, d1 = np.max(np.abs(r[0] - ed)), np.max(np.abs(r[1] - ed))
print("ED levels", ed)
print("max |E - ED|: present %.1e, float64 %.1e" % (d0, d1))
print("get_excited(n=%d) in Sz=0, %d spins, maxm %d: present %.2f s, float64 %.2f s, speedup %.2f"
      % (nex, n, sc.maxm, min(t[0]), min(t[1]), sp))
ok = sp >= 1.3 and d1 < max(1e-6, 3*d0) and set(USED) == {"float64"}
print("VERDICT: %s (bound: speedup >= 1.3, float64 levels on ED as the present ones)"
      % ("BUG" if ok else "OK"))
````
Observed:

````
  rep 0 present 3.15 s, 1 solves of 5 sweeps, 36% of the call in them
  rep 0 float64 0.89 s, 1 solves of 5 sweeps, 54% of the call in them
  rep 1 present 1.68 s, 1 solves of 5 sweeps, 67% of the call in them
  rep 1 float64 0.94 s, 1 solves of 5 sweeps, 61% of the call in them
  rep 2 present 1.76 s, 1 solves of 5 sweeps, 64% of the call in them
  rep 2 float64 0.90 s, 1 solves of 5 sweeps, 58% of the call in them
route of the patched solves: ['float64']
ED levels [-5.29602554 -5.0332603 ]
max |E - ED|: present 1.3e-11, float64 1.3e-11
get_excited(n=2) in Sz=0, 14 spins, maxm 48: present 1.68 s, float64 0.89 s, speedup 1.90
VERDICT: BUG (bound: speedup >= 1.3, float64 levels on ED as the present ones)
````
### 28. State-averaged DMRG on `"python"` runs in complex numbers for a real Hamiltonian: 2.0 times the time

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `pydmrg`

**Status**: FIXED in 2b9fea0c
(`tests/test_audit_2026_12_23_pyreal.py::test_state_averaged_states`).

**Where**: `src/dmrgpy/pyitensor/chain.py:1374-1395`
(`excited_states_sa`), `src/dmrgpy/pyitensor/sadmrg.py`

The random start was always complex. The time went from 2.43 to 1.21 s,
and the levels are those of ED to 1.6e-9.

Repro, `pydmrg/c3.py`:

````python
"""pydmrg c3 (optimization): get_excited_states(method="state_averaged") runs in
complex128 for a real H: Chain.excited_states_sa draws a complex start and never
enters backend.real_arithmetic(), which gs_energy, the penalty excited states and
the KPM recursion do. It also keeps the transposing matvec plan and the Gram
attempt of the split that dmrg() dropped. Present code against (a) float64 and
(b) float64 + in-place block matvec + thin SVD. Reference: ED."""
import time
import numpy as np
from dmrgpy import spinchain
from dmrgpy.pyitensor import chain as C
from dmrgpy.pyitensor import backend as bk, sadmrg as SA, kernels
from dmrgpy.pyitensor.mpsalgebra import inner, complex_copy_inplace

O = dict(sa=C.Chain.excited_states_sa, rnd=SA._random_vector,
         dense=SA._dense_lowest, svd=SA.svd, kern=SA.kernels)
DTYPES, SHARE = [], []

def n_rnd(dim, rng):
    return bk.asarray(rng.standard_normal(dim)) if bk.real_ok() else O["rnd"](dim, rng)

def n_dense(op, nb):
    if not bk.real_ok(): return O["dense"](op, nb)
    Hm = op.apply(np.eye(op.dim))           # backend.eye is always complex
    w, v = np.linalg.eigh((Hm + Hm.conj().T)/2)
    return np.asarray(w[:nb], dtype=float), v[:, :nb]

def n_sa(self, n, nguard=0):
    Hr = self._real_operator(self.H)
    if Hr is None: return O["sa"](self, n, nguard)
    with bk.real_arithmetic():
        start = self._default_mps(real=True)
        _, wfs = SA.dmrg_state_averaged(start, Hr, n, self._make_sweeps(), nguard=nguard)
    DTYPES.extend(str(w.A(i).array.dtype) for w in wfs for i in range(1, w.length() + 1))
    wfs = [complex_copy_inplace(w) for w in wfs]
    return ([inner(w, self.H, w).real for w in wfs],
            [self._energy_fluctuation(w, self.H) for w in wfs], wfs)

class InPlaceKernels:                       # the block plan, vector never transposed
    @staticmethod
    def make_matvec(pieces, order_in, shape, order_out, in_place=False):
        return kernels.make_matvec(pieces, order_in, shape, order_out, in_place=True)

def thin(T, left, **kw): return O["svd"](T, left, gram=False, **kw)

def install(v):
    C.Chain.excited_states_sa = n_sa if v else O["sa"]
    SA._random_vector = n_rnd if v else O["rnd"]
    SA._dense_lowest = n_dense if v else O["dense"]
    SA.kernels = InPlaceKernels if v == 2 else O["kern"]
    SA.svd = thin if v == 2 else O["svd"]

def chain(n, maxm, nsweeps):
    np.random.seed(11)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm, sc.nsweeps = maxm, nsweeps
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.6*sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h = h + 0.15*np.cos(1.7*i)*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc

n, k = 14, 3
def call(): return np.sort(np.real(chain(n, 48, 5).get_excited(n=k, method="state_averaged")))
names = {0: "present (complex128)", 1: "float64", 2: "float64 + in place + thin SVD"}
t, r = {0: [], 1: [], 2: []}, {}
for rep in range(3):
    for v in (0, 1, 2):
        install(v)
        t0 = time.perf_counter(); r[v] = call(); t[v].append(time.perf_counter() - t0)
        if v == 0: SHARE.append(SA.LAST_STATS["solve_seconds"]/t[0][-1])
install(0)
ed = np.sort(np.real(chain(n, 48, 5).get_excited(n=k, mode="ED")))
print("ED levels", ed)
err = {v: float(np.max(np.abs(r[v] - ed))) for v in t}
for v in t:
    print("%-32s %.2f s, speedup %.2f, max |E - ED| %.1e"
          % (names[v], min(t[v]), min(t[0])/min(t[v]), err[v]), flush=True)
print("dtype of the solved states in the patched runs:", sorted(set(DTYPES)))
print("share of the present call inside dmrg_state_averaged: %.0f%%" % (100*max(SHARE)))
sp = min(t[0])/min(min(t[1]), min(t[2]))
ok = sp >= 1.3 and max(err[1], err[2]) < max(1e-6, 3*err[0]) and set(DTYPES) == {"float64"}
print("VERDICT: %s (bound: speedup >= 1.3, levels on ED as the present ones, states float64)"
      % ("BUG" if ok else "OK"))
````
Observed:

````
ED levels [-5.29602554 -5.10645973 -5.10519217]
present (complex128)             2.43 s, speedup 1.00, max |E - ED| 1.6e-09
float64                          1.21 s, speedup 2.01, max |E - ED| 1.6e-09
float64 + in place + thin SVD    1.17 s, speedup 2.08, max |E - ED| 1.6e-09
dtype of the solved states in the patched runs: ['float64']
share of the present call inside dmrg_state_averaged: 91%
VERDICT: BUG (bound: speedup >= 1.3, levels on ED as the present ones, states float64)
````
### 29. A constant in H breaks imaginary-time TDVP: with C = 1000 the METTS energy is -0.04 instead of -0.67, and the lowest Krylov level -1.36 instead of -2.49 already at C = 100

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `pytdvp`

**Status**: FIXED on `"python"` and in the Krylov spectrum in 9431689f
(a relative goal in `_krylov_verdict`, and H measured from the energy of
the state, `metts._step_shift`), on v3 in b66a3b05
(`Chain::metts_tdvp_step`), in CLIK in cb7f5dde, and for METTS on
`julia_live` in f7f260ac. NUMBERS CHANGE for Hamiltonians with large
positive energies: `metts_vev` at C = 1000 from -0.0375 to -0.66747, the
value without the constant, and `get_krylov_spectrum` at C = 100 from
-1.3618 to the exact -2.493577, both as the script measures them with
the relative goal
(`tests/test_audit_2026_12_23_pytdvp.py::test_local_exponential_with_a_constant`,
`tests/test_audit_2026_12_23_pytdvp.py::test_one_metts_sample_with_a_constant`,
`tests/test_audit_2026_12_23_pytdvp.py::test_metts_average_does_not_see_a_constant`,
`tests/test_audit_2026_12_23_pytdvp.py::test_krylov_spectrum_of_positive_energies`,
`tests/test_audit_2026_12_23_pytdvp.py::test_krylov_step_restores_the_norm`,
`tests/test_audit_2026_12_23_pytdvp.py::test_expansion_of_a_metts_sample_with_a_constant`,
`tests/test_audit_2026_12_23_julia.py::test_metts_average_does_not_see_a_constant`).

**Where**: `src/dmrgpy/pyitensor/tdvp.py:257` (`_krylov_verdict`) and
`:274`, `src/dmrgpy/pyitensor/metts.py`, `src/dmrgpy/pyitensor/clik.py`

The local exponential e^(-tau H) is stopped when its last Krylov vector
is small in absolute terms. With positive energies the whole result is
small, so the stop comes at once and the state does not evolve. No
constant by hand is needed for this: a spin 1 chain with an easy-plane
anisotropy D = 40 gave 92.389 for a lowest level of -0.075925. A single
sample with the exact energy -2.02524 stayed at -1.25 on `"python"` for
C = 800 and 1000, and on v3 it read -2.068, -0.740 and -0.063 for C =
400, 800 and 1000.

Repro, `pytdvp/c1.py`:

````python
"""c1: imaginary-time TDVP with a Hermitian H whose energies are positive.

tdvp._krylov_verdict stops the Lanczos exponential when
  |coeff| beta_k |(e^{coeff T_k})_{k1}| < 1e-10,
an error measured against the INPUT vector. For e^{-tau H} with tau E >> 1 the
result is e^{-tau E} times the input, so the test passes at k=1 and the forward
local step returns e^{-tau <H>} v: no evolution. The backward local step,
e^{+tau H}, is still done in full, so the state is evolved the wrong way.
A constant added to H must change nothing in a normalized thermal state.

Parts: (0) the local exponential against scipy expm; (1) one METTS sample
e^{-H/2T}|Neel>, normalized, against the dense one (no sampling), on "python"
and v3; (2) metts_vev, public, same seed, against ED; (3) get_krylov_spectrum,
public, with a constant and with no constant at all (spin 1 with a large
D Sz^2) against ED. Control: the same with the estimate taken relative to the
result, as tdvp._arnoldi_estimate_ok already does."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, multioperator, cppext
from dmrgpy.pyitensor import tdvp
print("dmrgpy from", dmrgpy.__file__, flush=True)
BOUND = 1e-2    # error in units of J
T0 = time.time()

old_verdict, old_sub = tdvp._krylov_verdict, tdvp._largest_converged_substep


def new_verdict(alphas, betas, coeff, k, m, n, tol, errgoal):
    beta = betas[k-1]
    scale = max(max(abs(a) for a in alphas[:k]), max(betas[:k]))
    c = tdvp._exp_first_column(alphas, betas, coeff, k)
    if beta <= tol*scale or k >= n: return True, c
    if abs(coeff)*beta*abs(c[-1]) < errgoal*np.linalg.norm(c): return True, c
    if k == m: return False, c
    return None, None


def new_sub(alphas, betas, k, coeff, frac, errgoal):
    s = frac
    for _ in range(60):
        s = s/2.
        c = tdvp._exp_first_column(alphas, betas, coeff*s, k)
        if abs(coeff*s)*betas[k-1]*abs(c[-1]) < errgoal*np.linalg.norm(c):
            return s, c
    raise RuntimeError("no substep")


def patched(on):
    tdvp._krylov_verdict = new_verdict if on else old_verdict
    tdvp._largest_converged_substep = new_sub if on else old_sub


# (0) the local exponential
rng = np.random.default_rng(1)
A = rng.standard_normal((60, 60)) + 1j*rng.standard_normal((60, 60))
A = (A + A.conj().T)/2; A *= 4./np.abs(np.linalg.eigvalsh(A)).max()
v = rng.standard_normal(60) + 0j; v /= np.linalg.norm(v)
for C in (0., 400., 1000.):
    M = A + C*np.eye(60)
    ex = sla.expm(-0.025*A)@v; ex /= np.linalg.norm(ex)
    out = []
    for on in (False, True):
        patched(on)
        cnt = [0]
        def mv(x):
            cnt[0] += 1; return M@x
        w = tdvp._lanczos_expm_multiply(mv, v, -0.025, niter=30)
        w = w/np.linalg.norm(w)
        out.append((np.linalg.norm(w - ex), cnt[0]))
    print("(0) exp(-0.025 (A+C)) v, C=%6.0f: error now %.2e (%d matvecs), "
          "relative goal %.2e (%d matvecs)" % (C, *out[0], *out[1]), flush=True)
patched(False)

S = {2: None, 3: None}
S[2] = (np.array([[0, 1], [1, 0]])/2., np.array([[0, -1j], [1j, 0]])/2.,
        np.diag([.5, -.5]))
r = 1/np.sqrt(2)
S[3] = (np.array([[0, r, 0], [r, 0, r], [0, r, 0]]),
        np.array([[0, -1j*r, 0], [1j*r, 0, -1j*r], [0, 1j*r, 0]]),
        np.diag([1., 0., -1.]))


def dense(n, d, D=0.):
    def at(op, i): return np.kron(np.kron(np.eye(d**i), op), np.eye(d**(n-1-i)))
    H = sum(at(s, i)@at(s, i+1) for i in range(n-1) for s in S[d])
    H = H + sum(D*at(S[d][2]@S[d][2], i) for i in range(n))
    return H


def chain(n, d, C, version="python", D=0.):
    sc = spinchain.Spin_Chain([d]*n, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    if D: h = h + sum(D*sc.Sz[i]*sc.Sz[i] for i in range(n))
    h0 = h
    if C: h = h + C*multioperator.identity()
    sc.set_hamiltonian(h)
    return sc, h0


worst = 0.
# (1) one METTS sample from the Neel state, no sampling noise
n, T = 6, 1.0
Hd = dense(n, 2)
neel = np.zeros(2**n); neel[int("01"*(n//2), 2)] = 1.
x = sla.expm(-Hd/(2*T))@neel
Eex = (x@Hd@x).real/(x@x).real
print("(1) dense <H> of e^{-H/2T}|Neel>, n=6, T=1: %.8f; of |Neel>: %.4f"
      % (Eex, neel@Hd@neel), flush=True)
for version in ["python"] + ([3] if cppext.available(3) else []):
    for C in (0., 400., 800., 1000.):
        row = []
        for on in ((False, True) if version == "python" else (False,)):
            patched(on)
            sc, h0 = chain(n, 2, C, version)
            s = sc._session
            s.set_sweep_params(sc.maxm, sc.nsweeps, sc.cutoff, sc.noise)
            s.set_hamiltonian(sc.hamiltonian.to_terms())
            p = s.product_mps([[1.+0j, 0j] if i % 2 else [0j, 1.+0j]
                               for i in range(n)])
            t = time.time()
            q = s.metts_evolve(p, T, 0.05, 30, gse_order=0)
            t = time.time() - t
            e = (s.overlap_aMb(q, h0.to_terms(), q)/s.overlap(q, q)).real
            row.append("%s %.8f (err %.1e, %.1f s)" % (
                "relative goal" if on else "now", e, abs(e - Eex), t))
            if not on and version == "python":
                worst = max(worst, abs(e - Eex))
        print("(1) %-8s C=%5.0f: %s" % (version, C, "; ".join(row)), flush=True)
patched(False)

# (2) the public thermal average, same seed, with and without the constant
n = 4
Hd = dense(n, 2)
w = np.linalg.eigvalsh(Hd); b = np.exp(-(w - w[0])/T)
print("(2) thermal <H>, n=4, T=1, dense: %.5f" % ((w*b).sum()/b.sum()))
for C in (0., 1000.):
    for on in (False, True):
        patched(on)
        sc, h0 = chain(n, 2, C)
        m, err = sc.metts_vev(h0, T=T, nsamples=40, nwarmup=5, seed=3)
        print("(2) metts_vev python C=%5.0f %-13s <H> = %.5f +- %.5f  [%.0f s]"
              % (C, "relative goal" if on else "now", m.real, err,
                 time.time() - T0), flush=True)
patched(False)

# (3) the slowest eigenvalues of -H from imaginary-time snapshots
for label, d, nn, C, D in (("spin 1/2, C=0", 2, 6, 0., 0.),
                           ("spin 1/2, C=100", 2, 6, 100., 0.),
                           ("spin 1, no constant, D=40", 3, 4, 0., 40.)):
    Ed = np.linalg.eigvalsh(dense(nn, d, D))
    for on in (False, True):
        patched(on)
        sc, h0 = chain(nn, d, C, D=D)
        ev, res, obs = sc.get_krylov_spectrum(nk=10)
        E = np.sort((-ev).real) - C
        k = min(2, len(E))
        dE = np.abs(E[:k] - Ed[:k])
        if not on: worst = max(worst, dE[0])
        print("(3) %-26s %-13s E0 = %.6f (dense %.6f), error of E0 %.1e, of "
              "E1 %.1e, returned change of E0 %.1e  [%.0f s]" % (label,
              "relative goal" if on else "now", E[0], Ed[0], dE[0],
              dE[-1], res[0], time.time() - T0), flush=True)
patched(False)
print("largest error of the present code (parts 1 python and 3): %.3e, bound %.0e"
      % (worst, BOUND))
print("VERDICT:", "BUG" if worst > BOUND else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
(0) exp(-0.025 (A+C)) v, C=     0: error now 1.37e-13 (7 matvecs), relative goal 1.37e-13 (7 matvecs)
(0) exp(-0.025 (A+C)) v, C=   400: error now 2.87e-07 (4 matvecs), relative goal 1.38e-13 (7 matvecs)
(0) exp(-0.025 (A+C)) v, C=  1000: error now 4.64e-02 (1 matvecs), relative goal 1.38e-13 (7 matvecs)
<scratch>/hunt/pytdvp/c1.py:114: ComplexWarning: Casting complex values to real discards the imaginary part
  print("(1) dense <H> of e^{-H/2T}|Neel>, n=6, T=1: %.8f; of |Neel>: %.4f"
(1) dense <H> of e^{-H/2T}|Neel>, n=6, T=1: -2.02524371; of |Neel>: -1.2500
(1) python   C=    0: now -2.02524178 (err 1.9e-06, 0.1 s); relative goal -2.02524178 (err 1.9e-06, 0.1 s)
(1) python   C=  400: now -2.02524141 (err 2.3e-06, 0.1 s); relative goal -2.02524178 (err 1.9e-06, 0.1 s)
(1) python   C=  800: now -1.25000000 (err 7.8e-01, 0.1 s); relative goal -2.02524178 (err 1.9e-06, 0.1 s)
(1) python   C= 1000: now -1.25000000 (err 7.8e-01, 0.1 s); relative goal -2.02524178 (err 1.9e-06, 0.1 s)
(1) 3        C=    0: now -2.02524178 (err 1.9e-06, 0.1 s)
(1) 3        C=  400: now -2.06795003 (err 4.3e-02, 0.1 s)
(1) 3        C=  800: now -0.74017617 (err 1.3e+00, 0.1 s)
(1) 3        C= 1000: now -0.06281915 (err 2.0e+00, 0.1 s)
(2) thermal <H>, n=4, T=1, dense: -0.63302
(2) metts_vev python C=    0 now           <H> = -0.66747 +- 0.09016  [4 s]
(2) metts_vev python C=    0 relative goal <H> = -0.66747 +- 0.09016  [7 s]
(2) metts_vev python C= 1000 now           <H> = -0.03750 +- 0.06672  [9 s]
(2) metts_vev python C= 1000 relative goal <H> = -0.66747 +- 0.09016  [11 s]
(3) spin 1/2, C=0              now           E0 = -2.493577 (dense -2.493577), error of E0 2.9e-08, of E1 1.5e-07, returned change of E0 3.4e-08  [12 s]
(3) spin 1/2, C=0              relative goal E0 = -2.493577 (dense -2.493577), error of E0 2.9e-08, of E1 1.5e-07, returned change of E0 3.4e-08  [12 s]
(3) spin 1/2, C=100            now           E0 = -1.361773 (dense -2.493577), error of E0 1.1e+00, of E1 1.0e+00, returned change of E0 2.2e-02  [13 s]
(3) spin 1/2, C=100            relative goal E0 = -2.493577 (dense -2.493577), error of E0 2.9e-08, of E1 1.5e-07, returned change of E0 3.4e-08  [13 s]
(3) spin 1, no constant, D=40  now           E0 = 92.388885 (dense -0.075925), error of E0 9.2e+01, of E1 6.7e+01, returned change of E0 6.2e-04  [13 s]
(3) spin 1, no constant, D=40  relative goal E0 = -0.075925 (dense -0.075925), error of E0 1.3e-12, of E1 7.2e+01, returned change of E0 2.9e-16  [14 s]
largest error of the present code (parts 1 python and 3): 9.246e+01, bound 1e-02
VERDICT: BUG
````
**Reader**: found that the subspace expansion of a sample needs the same
shift, since its Krylov vectors H|phi> are dominated by the constant
too. A test was added for it.

### 30. Two-site TDVP evolves the ends of the chain forward and then backward by the same step: 2.0 times the time at 10 and 12 sites

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `pytdvp`

**Status**: FIXED in 9431689f, `SKIP_FULL_ENDS`. The gain is 1.98 at 10
and 12 sites and 1.05 at 16 sites
(`tests/test_audit_2026_12_23_pytdvp.py::test_skipping_the_full_ends_is_exact`).

**Where**: `src/dmrgpy/pyitensor/tdvp.py:978-1000` (`_half_sweep_lr`)
and `:1013-1033` (`_half_sweep_rl`)

Where the bond next to the end is already the full one, the forward step
of two sites and the backward step of one site act on the same space and
cancel. The runs went from 3.67 to 1.86 s and from 9.49 to 4.79 s, and
the curve moved by at most 9.7e-8 of the peak.

Repro, `pytdvp/c2.py`:

````python
"""c2: two-site TDVP does local steps that cancel exactly at the chain ends.

In the left-to-right half-sweep, bond i: forward e^{-i tau H2} on
theta(i,i+1), split theta' = U C, backward e^{+i tau H1} on C at site i+1,
with H1 = U^dagger H2 U. When chi_i = chi_{i-1} d, U is a SQUARE unitary, so
U e^{+i tau H1} U^dagger = e^{+i tau H2} and the two steps cancel: the state
after them is the state before them. Both exponentials and the SVD can be
replaced by one QR of A(i). The same holds in the right-to-left half-sweep when
A(i+1) is square (chi_i = d chi_{i+1}). No approximation enters; the results
differ only by the truncation (cutoff 1e-12) that the skipped SVD made.

Variants: "skip" = the rule above; "skip+keep" = in addition the bonds whose
left or right part has at most CAP states are split without the cutoff, so
that they stay full once they are (exact there, bounded bond).
Timed: the public submode="TD" call at 10 and 12 spins, and TDVP steps of a
saturated state at 16 spins, maxm 64."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.pyitensor import tdvp as T
from dmrgpy.pyitensor.mpsalgebra import inner, mpo_is_hermitian
print("dmrgpy from", dmrgpy.__file__, flush=True)
T0 = time.time()
BOUND, GAIN = 1e-5, 1.3   # results in units of the peak; wanted speedup
old_lr, old_rl, old_svd = T._half_sweep_lr, T._half_sweep_rl, T.svd
KEEP = [0]      # CAP of the "keep" variant, 0 = off
COUNT = [0, 0]  # bonds skipped, bonds done
FULL = {}


def _d(psi, i):
    return next(x for x in psi.A(i).inds if x.hastags("Site")).dim


def _chi(psi, i, j):
    l = T._link_at(psi, i, j)
    return 1 if l is None else l.dim


def _cut(psi, i, cutoff):
    if not KEEP[0]: return cutoff
    ds = [_d(psi, k) for k in range(1, psi.length() + 1)]
    full = min(np.prod([float(x) for x in ds[:i]]),
               np.prod([float(x) for x in ds[i:]]))
    return 0.0 if full <= KEEP[0] else cutoff


def new_lr(psi, H, tau, cutoff, maxdim, niter, hermitian=True, right_env=None):
    if not hermitian:
        return old_lr(psi, H, tau, cutoff, maxdim, niter, hermitian, right_env)
    n = psi.length()
    if right_env is None: right_env = T._all_right_environments(H, psi)
    left_env = {0: (None, None)}
    for i in range(1, n):
        L, Lb = left_env[i-1]
        if (i < n-1 and _chi(psi, i, i+1) <= maxdim
                and _chi(psi, i, i+1) == _chi(psi, i, i-1)*_d(psi, i)):
            COUNT[0] += 1
            T._shift_center_right(psi, i)
            left_env[i] = T._extend_left(L, Lb, H, psi, i)
            continue
        COUNT[1] += 1
        R2, R2b = right_env[i+2]
        theta = T._evolve_two_site(L, Lb, H, psi, i, R2, R2b, tau, niter, True)
        ll = T._link_at(psi, i, i-1)
        s = next(x for x in psi.A(i).inds if x.hastags("Site"))
        U, Sv, V, _ = T.svd(theta, ([ll] if ll else []) + [s],
                            cutoff=_cut(psi, i, cutoff), maxdim=maxdim, gram=False)
        psi.set_A(i, U); psi.set_A(i+1, Sv*V)
        left_env[i] = T._extend_left(L, Lb, H, psi, i)
        if i < n-1:
            Ln, Lnb = left_env[i]
            psi.set_A(i+1, T._evolve_one_site(Ln, Lnb, H, psi, i+1, R2, R2b,
                                              tau, niter, True))
    psi.center = n
    return left_env


def new_rl(psi, H, tau, cutoff, maxdim, niter, hermitian=True, left_env=None):
    if not hermitian:
        return old_rl(psi, H, tau, cutoff, maxdim, niter, hermitian, left_env)
    n = psi.length()
    if left_env is None: left_env = T._all_left_environments(H, psi)
    right_env = {n+1: (None, None)}
    for i in range(n-1, 0, -1):
        L2, L2b = left_env[i-1]
        R, Rb = right_env[i+2]
        if (i > 1 and _chi(psi, i+1, i) <= maxdim
                and _chi(psi, i+1, i) == _chi(psi, i+1, i+2)*_d(psi, i+1)):
            COUNT[0] += 1
            T._shift_center_left(psi, i+1)
            right_env[i+1] = T._extend_right(R, Rb, H, psi, i+1)
            continue
        COUNT[1] += 1
        theta = T._evolve_two_site(L2, L2b, H, psi, i, R, Rb, tau, niter, True)
        rl = T._link_at(psi, i+1, i+2)
        s = next(x for x in psi.A(i+1).inds if x.hastags("Site"))
        right = [s] + ([rl] if rl else [])
        left = [x for x in theta.inds if x not in right]
        U, Sv, V, _ = T.svd(theta, left, cutoff=_cut(psi, i, cutoff),
                            maxdim=maxdim, gram=False)
        psi.set_A(i+1, V); psi.set_A(i, U*Sv)
        right_env[i+1] = T._extend_right(R, Rb, H, psi, i+1)
        if i > 1:
            Rn, Rnb = right_env[i+1]
            psi.set_A(i, T._evolve_one_site(L2, L2b, H, psi, i, Rn, Rnb, tau,
                                            niter, True))
    psi.center = 1
    return right_env


def use(kind, maxm=64):
    COUNT[:] = [0, 0]
    KEEP[0] = maxm if kind == "skip+keep" else 0
    if kind == "now": T._half_sweep_lr, T._half_sweep_rl = old_lr, old_rl
    else: T._half_sweep_lr, T._half_sweep_rl = new_lr, new_rl


def heisenberg(n):
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    return sc


worst, gains = 0., []
KINDS = ("now", "skip", "skip+keep")
es = np.linspace(-0.5, 4., 91)
for n in (10, 12):
    np.random.seed(1)
    sc = heisenberg(n)
    use("now"); sc.gs_energy()
    name = (sc.Sz[n//2], sc.Sz[n//2])
    kw = dict(name=name, submode="TD", es=es, delta=0.3)
    # warm up, once
    sc.get_dynamical_correlator(name=name, submode="TD", es=es, delta=0.3, nt=20)
    ref = None
    if n == 10:
        ref = sc.get_dynamical_correlator(mode="ED", **kw)[1]
    y0 = None
    for kind in KINDS:
        use(kind)
        best = 1e9
        for _ in range(2):
            t = time.time()
            y = sc.get_dynamical_correlator(**kw)[1]
            best = min(best, time.time() - t)
        if y0 is None: y0, t0 = y, best
        d = np.abs(y - y0).max()/np.abs(y0).max()
        worst = max(worst, d)
        if kind != "now": gains.append((n, kind, t0/best))
        print("TD, n=%d, %-9s: %.2f s (x%.2f), change %.1e of the peak%s, "
              "bonds skipped/done %d/%d  [%.0f s]" % (n, kind, best, t0/best, d,
              "" if ref is None else ", error to ED %.1e"
              % (np.abs(y - ref).max()/np.abs(ref).max()),
              COUNT[0], COUNT[1], time.time() - T0), flush=True)

# 16 spins: steps of a saturated state, A = Sz_8 on the ground state
n = 16
np.random.seed(1)
sc = heisenberg(n); use("now"); sc.gs_energy()
s = sc._session
e0 = sc.gs_energy()
from dmrgpy import multioperator
Hop = s.build_operator((sc.hamiltonian - e0*multioperator.identity()).to_terms())
psi = s.apply_operator(sc.Sz[8].to_terms(), sc.wf0.cpp_handle)
herm = mpo_is_hermitian(Hop)
use("skip")
env = {}
for _ in range(60):
    psi = s.tdvp_step(Hop, psi, 0.1, hermitian=herm, env_cache=env)
print("n=16, bonds after t=6:", [T._link_at(psi, i, i+1).dim for i in range(1, n)],
      "[%.0f s]" % (time.time() - T0), flush=True)
out = {}
for kind in KINDS:
    use(kind)
    best = 1e9
    for _ in range(2):
        q, env = psi, {}
        # one untimed step, so that kept bonds and environments are in place
        q = s.tdvp_step(Hop, q, 0.1, hermitian=herm, env_cache=env)
        t = time.time()
        for _ in range(6):
            q = s.tdvp_step(Hop, q, 0.1, hermitian=herm, env_cache=env)
        best = min(best, time.time() - t)
    out[kind] = (q, best)
    f = abs(inner(out["now"][0], q))/np.sqrt(abs(inner(q, q)*inner(out["now"][0], out["now"][0])))
    print("n=16 %-9s: %.3f s per step (x%.2f), 1-overlap with now %.1e, bonds %s"
          "  [%.0f s]" % (kind, best/6, out["now"][1]/best, 1 - f,
          [T._link_at(q, i, i+1).dim for i in range(1, n)], time.time() - T0),
          flush=True)
    if kind != "now": gains.append((n, kind, out["now"][1]/best))
use("now")
print("largest change of a spectrum: %.2e of the peak (bound %.0e)" % (worst, BOUND))
for g in gains: print("speedup n=%d %s: %.2f" % g)
good = worst < BOUND and any(g[2] >= GAIN for g in gains)
print("OPTIMIZATION", "CONFIRMED" if good else "NOT CONFIRMED",
      "(same result, and x%.1f or more somewhere)" % GAIN)
print("VERDICT:", "BUG" if good else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
TD, n=10, now      : 3.67 s (x1.00), change 0.0e+00 of the peak, error to ED 7.4e-08, bonds skipped/done 0/0  [11 s]
TD, n=10, skip     : 1.86 s (x1.98), change 5.0e-10 of the peak, error to ED 7.3e-08, bonds skipped/done 1976/1624  [15 s]
TD, n=10, skip+keep: 1.89 s (x1.95), change 6.9e-08 of the peak, error to ED 4.6e-09, bonds skipped/done 1998/1602  [18 s]
TD, n=12, now      : 9.49 s (x1.00), change 0.0e+00 of the peak, bonds skipped/done 0/0  [39 s]
TD, n=12, skip     : 4.79 s (x1.98), change 9.7e-08 of the peak, bonds skipped/done 2218/2182  [49 s]
TD, n=12, skip+keep: 4.45 s (x2.13), change 2.8e-07 of the peak, bonds skipped/done 2398/2002  [58 s]
n=16, bonds after t=6: [2, 4, 8, 16, 32, 64, 64, 64, 64, 64, 32, 16, 8, 4, 2] [81 s]
n=16 now      : 0.483 s per step (x1.00), 1-overlap with now 0.0e+00, bonds [2, 4, 8, 16, 32, 64, 64, 64, 64, 64, 32, 16, 8, 4, 2]  [90 s]
n=16 skip     : 0.460 s per step (x1.05), 1-overlap with now 8.9e-16, bonds [2, 4, 8, 16, 32, 64, 64, 64, 64, 64, 32, 16, 8, 4, 2]  [98 s]
n=16 skip+keep: 0.399 s per step (x1.21), 1-overlap with now 8.9e-16, bonds [2, 4, 8, 16, 32, 64, 64, 64, 64, 64, 32, 16, 8, 4, 2]  [103 s]
largest change of a spectrum: 2.78e-07 of the peak (bound 1e-05)
speedup n=10 skip: 1.98
speedup n=10 skip+keep: 1.95
speedup n=12 skip: 1.98
speedup n=12 skip+keep: 2.13
speedup n=16 skip: 1.05
speedup n=16 skip+keep: 1.21
OPTIMIZATION CONFIRMED (same result, and x1.3 or more somewhere)
VERDICT: BUG
````
### 31. The conjugate gradient of `submode="CVM"` on `"python"` runs in complex numbers for a real problem: 1.68 times the time per iteration

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `pyalgebra`

**Status**: FIXED in d010a38b (`cvm._conjugate_gradient`, `_RealState`).
Finding 37 made another solver the default, so this one counts for
`cvm_solver="cg"` and for the cases that still take it
(`tests/test_audit_2026_12_23_resolvent.py::test_real_conjugate_gradient_equals_the_complex_one`).

**Where**: `src/dmrgpy/cvm.py:484` (`cvm_correction_vector`)

An iteration went from 81.2 to 48.3 ms. At the full bond dimension the
value moved by 3.2e-13, and at a truncated one from 0.081297 to
0.081290.

Repro, `pyalgebra/c1.py`:

````python
"""c1 (optimization): submode="CVM" (cg, the default) on "python" runs its
whole conjugate gradient in complex128 although H, B and the ground state
are real, so that every number of (H-E0-w)^2 + eta^2 is real. The 64575
small eighs of the profile are the density matrices of the MPS sums (4 per
iteration, 15 bonds each) and the third sweep of the sketched applies (2 per
iteration), all of them complex Hermitian. KPM and gs_energy already run
such a case in float64 (backend.real_arithmetic, chain._real_mpo).
Proposed: the same loop on float64 arrays. Reference: ED (INV)."""
import os, sys, time, io, contextlib, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain, cvm
from dmrgpy.mps import MPS
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor.chain import _real_mpo
from dmrgpy.pyitensor.mpsalgebra import (real_copy, complex_copy_inplace,
                                         inner, sketched_sum)
from dmrgpy.pyitensor.mpsalgebra import sum as mps_sum

PRESENT = cvm.cvm_correction_vector


def heis(n, maxm, nsweeps=10):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm, sc.nsweeps = maxm, nsweeps
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    return sc


def make_point(real, fused):
    """cvm.cvm_correction_vector on the session's own primitives, the same
    start, steps, exits and final value. real: float64 arrays. fused: alpha
    from <p|Ap> = |Hs p|^2 + eta^2 |p|^2, and r - alpha (Hs^2 + eta^2) p as
    one sketched sum of three terms instead of one apply and two sums."""
    def point(self, A, B, omega, eta, tol=1e-5, max_it=1000, b=None):
        wf0, ses = self.get_gs(), self._session
        with cvm._cvm_sweep_params(self):
            H = self.toMPO(self.hamiltonian-(self.e0+omega)).cpp_handle
            Bm, g = self.toMPO(B).cpp_handle, wf0.cpp_handle
            if real:
                with bk.real_arithmetic():
                    H, Bm, g = _real_mpo(H), _real_mpo(Bm), real_copy(g)
                if H is None or Bm is None or g is None:
                    raise RuntimeError("H, B or the state is not real: no "
                                       "float64 route for this case")
            with bk.real_arithmetic(real):
                rng = np.random.default_rng(0)
                e2 = float(eta)**2

                def add(x, y):
                    return mps_sum(x, y, cutoff=ses.cutoff, maxdim=ses.maxm)

                def app(v):
                    return ses._apply_mpo(H, v)

                def dot(x, y):
                    return float(inner(x, y).real)
                b = ses._apply_mpo(Bm, g)*(-float(eta))
                if real and any(np.iscomplexobj(b.A(i).array)
                                for i in range(1, b.length()+1)):
                    raise RuntimeError("complex array on the real route")
                rs = dot(b, b)
                bn = np.sqrt(rs)
                xc, r, p = None, b, b
                best, best_res, best_phi, since, nit = None, bn, 0., 0, 0
                for k in range(max_it):
                    if best_res <= tol*bn:
                        break
                    if fused:
                        q = app(p)
                        al = rs/(dot(q, q) + e2*dot(p, p))
                        r = sketched_sum([(1.0, None, r), (-al, H, q),
                                          (-al*e2, None, p)],
                                         cutoff=ses.cutoff, maxdim=ses.maxm,
                                         rng=rng)
                    else:
                        Ap = add(app(app(p)), p*e2)
                        al = rs/dot(p, Ap)
                        r = add(r, Ap*(-al))
                    xc = p*al if xc is None else add(xc, p*al)
                    new = dot(r, r)
                    res, nit = np.sqrt(abs(new)), k+1
                    phi = -0.5*(dot(xc, b) + dot(xc, r))
                    if res <= tol*bn:
                        best, best_res = xc, res
                        break
                    s = 1e-12*abs(best_phi)
                    since = 0 if phi < best_phi-s else since+1
                    if phi <= best_phi+s:
                        best, best_res, best_phi = xc, res, phi
                    if since >= int(self.cvm_patience):
                        break
                    if phi > best_phi and res > self.cvm_blowup*best_res:
                        break
                    p = add(r, p*(new/rs))
                    rs = new
            x = MPS(self, cpp_handle=complex_copy_inplace(best.copy()))
            return -wf0.dot(A*x)/np.pi, x, nit, best_res
    return point


def curve(sc, s, es, delta, point, reps):
    """The public call with `point` as the solver of one frequency"""
    cvm.cvm_correction_vector = point
    t = []
    try:
        for _ in range(reps):
            with contextlib.redirect_stdout(io.StringIO()), \
                    warnings.catch_warnings():
                warnings.simplefilter("ignore")
                t0 = time.perf_counter()
                _, y, inf = sc.get_dynamical_correlator(
                    submode="CVM", name=(sc.Sz[s], sc.Sz[s]), es=es,
                    delta=delta, info=True)
                t.append(time.perf_counter()-t0)
    finally:
        cvm.cvm_correction_vector = PRESENT
    return np.asarray(y), min(t), inf["iterations"]


def compare(routes, name):
    """routes: [(label, point)], the first one the present code. Returns
    the worst error against ED at exact bond dimension, and the speedup of
    each route at 16 sites, maxm 30 (the profiled case)"""
    n, es, delta = 10, np.array([0.3, 0.75, 1.6]), 0.2
    sc = heis(n, 32)
    with contextlib.redirect_stdout(io.StringIO()):
        _, ref = sc.get_dynamical_correlator(
            mode="ED", submode="INV", name=(sc.Sz[4], sc.Sz[4]), es=es,
            delta=delta)
    ref = np.asarray(ref)
    peak = np.max(np.abs(ref))
    sc.gs_energy()
    curve(sc, 4, es[:1], delta, PRESENT, 1)     # warm up
    errs, t0, y0 = [], None, None
    print("A. %d sites, maxm 32 (exact), ED:" % n, np.real(ref))
    for lab, pt in routes:
        y, t, it = curve(sc, 4, es, delta, pt, 3)
        t0, y0 = (t, y) if t0 is None else (t0, y0)
        errs.append(np.max(np.abs(y-ref))/peak)
        print("  %-22s %.2f s  x%.2f  iterations %s  |y-ED|/peak %.1e  "
              "|y-present|/peak %.1e" % (lab, t, t0/t, it, errs[-1],
                                        np.max(np.abs(y-y0))/peak))
    sc = heis(16, 30, 6)
    t = time.perf_counter()
    sc.gs_energy()
    print("B. 16 sites, maxm 30 (as profiled); ground state %.2f s"
          % (time.perf_counter()-t))
    per, y0 = [], None
    for lab, pt in routes:
        y, t, it = curve(sc, 8, np.array([1.3]), 0.1, pt, 2)
        y0 = y if y0 is None else y0
        per.append(t/max(1, it[0]))
        print("  %-22s %.2f s per frequency  iterations %s  %.1f ms per "
              "iteration  x%.2f per iteration  value %.6f" % (
                  lab, t, it, 1e3*per[-1], per[0]/per[-1], np.real(y[0])))
    return errs, [per[0]/p for p in per]


if __name__ == "__main__":
    errs, gain = compare([("present, complex", PRESENT),
                          ("same loop, complex", make_point(False, False)),
                          ("same loop, float64", make_point(True, False))],
                         "c1")
    ok = errs[0] < 1e-4 and errs[2] < 1e-4
    print("bounds: |y-ED|/peak < 1e-4 on both, per-iteration gain >= 1.3")
    print("VERDICT: %s (gain x%.2f)"
          % ("BUG" if ok and gain[2] >= 1.3 else "OK", gain[2]))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
A. 10 sites, maxm 32 (exact), ED: [0.12167252 0.05820064 0.11538579]
  present, complex       5.93 s  x1.00  iterations [54, 72, 102]  |y-ED|/peak 2.6e-10  |y-present|/peak 0.0e+00
  same loop, complex     5.87 s  x1.01  iterations [54, 72, 102]  |y-ED|/peak 2.6e-10  |y-present|/peak 0.0e+00
  same loop, float64     4.55 s  x1.30  iterations [54, 72, 102]  |y-ED|/peak 2.6e-10  |y-present|/peak 3.2e-13
B. 16 sites, maxm 30 (as profiled); ground state 0.29 s
  present, complex       5.20 s per frequency  iterations [64]  81.2 ms per iteration  x1.00 per iteration  value 0.081297
  same loop, complex     4.96 s per frequency  iterations [64]  77.5 ms per iteration  x1.05 per iteration  value 0.081297
  same loop, float64     3.09 s per frequency  iterations [64]  48.3 ms per iteration  x1.68 per iteration  value 0.081290
bounds: |y-ED|/peak < 1e-4 on both, per-iteration gain >= 1.3
VERDICT: BUG (gain x1.68)
````
**Reader**: asked for a state that belongs to another chain, which now
keeps the complex route.

### 32. The four-point tensor of `"python"` runs in complex numbers and computes both members of every conjugate pair: 6.4 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `pyalgebra`

**Status**: FIXED in 2b9fea0c
(`tests/test_audit_2026_12_23_pyreal.py::test_four_point_tensor`,
`tests/test_audit_2026_12_23_pyreal.py::test_four_point_tensor_of_native_spinful_sites`).

**Where**: `src/dmrgpy/pyitensor/fourpoint.py`
(`four_correlation_tensor_batched`)

The element with the operators in the reversed order is the complex
conjugate, so half of the elements are enough. The time went from 1.71
to 0.27 s, with a difference of 3.3e-16.

Repro, `pyalgebra/c3.py`:

````python
"""c3 (optimization): the default four-point tensor of "python"
(ctmode="batched", pyitensor/fourpoint.py) contracts in complex128 also for
a real state, and computes both members of every conjugate pair
T[l,k,j,i] = conj(T[i,j,k,l]). Its caller says that there is nothing to
skip, since the environments are shared; but the environment of a path of
operators is the adjoint of the one of the daggered path, so half of the
trie can go. Proposed: the same source with (a) float64 arrays when the
state and the local matrices are real, (b) only the paths whose matrix ids
are not larger than those of their daggered partner, the other half filled
by conjugation. References: ED on 6 sites (real and complex hopping), and
the independent ctmode="sweep" on 10 sites."""
import os, sys, time, io, contextlib, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
import inspect, types
from dmrgpy import fermionchain
from dmrgpy.pyitensor import fourpoint


def swap(src, old, new):
    if src.count(old) != 1:
        raise RuntimeError("patch does not apply: %r" % old[:60])
    return src.replace(old, new)


def patched(real, half):
    src = inspect.getsource(fourpoint)
    if real:
        src = swap(src, "    psi = wf.copy()\n    psi.position(1)\n"
                        "    arrays = _arrays_lpr(psi)\n", """
    from .mpsalgebra import real_copy
    with bk.real_arithmetic():
        psi = real_copy(wf)
        if psi is not None:
            psi.position(1)
            arrays = _arrays_lpr(psi)
    if psi is None:
        psi = wf.copy()
        psi.position(1)
        arrays = _arrays_lpr(psi)
    is_real = not any(np.iscomplexobj(a) for a in arrays)
    ROUTES.append("float64" if is_real else "complex")
""")
        src = swap(src, "    mats = [xp.asarray(mm) for mm in reg.mats]\n",
                   "    mats = [xp.asarray(mm.real if is_real and not "
                   "np.any(mm.imag) else mm) for mm in reg.mats]\n")
        src = swap(src, "E0 = [xp.eye(1, dtype=complex)[None, :, :]]",
                   "E0 = [xp.eye(1, dtype=arrays[0].dtype)[None, :, :]]")
    if half:
        src = swap(src, "    trie = {}          # node key", """
    dagname = {}
    for (na, _s), (nb, _t) in zip(cdag_ops, c_ops):
        dagname[na], dagname[nb] = nb, na
    trie = {}          # node key""")
        src = swap(src, "                            key = ()\n", """
                            pn = tuple(dagname[names[3 - p]] for p in range(4))
                            pa = tuple(assign[3 - p] for p in range(4))
                            pids = [reg.intern(mat) for mat, _p in
                                    _shape_program(pa, pn, site_matrix, F)]
                            if ids > pids:
                                continue  # the conjugate partner is kept
                            key = ()
""")
        src = swap(src, "= sign * got[ok]\n", "= sign * got[ok]\n"
                   "                out[idx[3], idx[2], idx[1], idx[0]] = "
                   "np.conj(sign * got[ok])\n")
        src = swap(src, "= sign * got\n", "= sign * got\n"
                   "                out[idx[3], idx[2], idx[1], idx[0]] = "
                   "np.conj(sign * got)\n")
    mod = types.ModuleType("dmrgpy.pyitensor._fourpoint_c3")
    mod.__package__ = "dmrgpy.pyitensor"
    mod.ROUTES = []
    exec(compile(src, "fourpoint_c3", "exec"), mod.__dict__)
    return mod


PRESENT = fourpoint.four_correlation_tensor_batched
ROUTES = [("present", None), ("float64", patched(True, False)),
          ("half trie", patched(False, True)),
          ("float64 + half trie", patched(True, True))]


def chain(n, maxm, phase=0.0, version="python"):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = maxm, 10
    h = 0
    for i in range(n-1):
        h = h + np.exp(1j*phase*(i+1))*(1.0+0.1*i)*fc.Cdag[i]*fc.C[i+1]
    if phase == 0.0:
        h = 0
        for i in range(n-1):
            h = h + (1.0+0.1*i)*fc.Cdag[i]*fc.C[i+1]
    else:   # a ring bond, so that the phase is not a gauge
        h = h + 0.7*fc.Cdag[0]*fc.C[2]
    h = h + h.get_dagger()
    for i in range(n-1):
        h = h + 0.8*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    for i in range(n):
        h = h + 0.15*(-1)**i*fc.N[i]
    fc.set_hamiltonian(h)
    return fc


def tensor(wf, mod, reps):
    """The public call, with the kernel of `mod`"""
    if mod is not None:
        fourpoint.four_correlation_tensor_batched = \
            mod.four_correlation_tensor_batched
    t = []
    try:
        for _ in range(reps):
            t0 = time.perf_counter()
            out = wf.get_four_correlation_tensor()
            t.append(time.perf_counter()-t0)
    finally:
        fourpoint.four_correlation_tensor_batched = PRESENT
    return np.asarray(out), min(t)


worst = 0.0
for phase in (0.0, 0.6):
    fc = chain(6, 16, phase)
    with contextlib.redirect_stdout(io.StringIO()):
        wf = fc.get_gs()
        ref = np.asarray(fc.get_gs(mode="ED").get_four_correlation_tensor())
    print("A. 6 sites, hopping phase %.1f, max|Im T| of ED %.1e"
          % (phase, np.max(np.abs(ref.imag))))
    for lab, mod in ROUTES:
        d = np.max(np.abs(tensor(wf, mod, 1)[0]-ref))
        worst = max(worst, d)
        print("   %-20s max|T-ED| %.1e" % (lab, d))

fc = chain(10, 32)
wf = fc.get_gs()
ref = np.asarray(wf.get_four_correlation_tensor(ctmode="sweep"))
for lab, mod in ROUTES:
    d = np.max(np.abs(tensor(wf, mod, 1)[0]-ref))
    worst = max(worst, d)
    print("B. 10 sites, %-20s max|T-sweep| %.1e" % (lab, d))

fc = chain(18, 40)
wf = fc.get_gs()
y0, times, dmax = None, [], 0.0
tensor(wf, None, 1)
for lab, mod in ROUTES:
    y, t = tensor(wf, mod, 3)
    y0 = y if y0 is None else y0
    times.append(t)
    dmax = max(dmax, np.max(np.abs(y-y0)))
    print("C. 18 sites, maxm 40, %-20s %.2f s  x%.2f  max|T-present| %.1e%s"
          % (lab, t, times[0]/t, np.max(np.abs(y-y0)),
             "" if mod is None or not mod.ROUTES else
             "  arithmetic " + mod.ROUTES[-1]))
gain = times[0]/times[-1]
print("bounds: max|T-reference| < 1e-4 (ground state error), "
      "max|T-present| < 1e-10, gain >= 1.3")
print("VERDICT: %s (gain x%.2f)" % (
    "BUG" if worst < 1e-4 and dmax < 1e-10 and gain >= 1.3 else "OK", gain))
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
A. 6 sites, hopping phase 0.0, max|Im T| of ED 0.0e+00
   present              max|T-ED| 1.3e-13
   float64              max|T-ED| 1.3e-13
   half trie            max|T-ED| 1.3e-13
   float64 + half trie  max|T-ED| 1.3e-13
A. 6 sites, hopping phase 0.6, max|Im T| of ED 3.7e-01
   present              max|T-ED| 2.4e-13
   float64              max|T-ED| 2.4e-13
   half trie            max|T-ED| 2.4e-13
   float64 + half trie  max|T-ED| 2.4e-13
B. 10 sites, present              max|T-sweep| 6.4e-15
B. 10 sites, float64              max|T-sweep| 6.1e-15
B. 10 sites, half trie            max|T-sweep| 6.4e-15
B. 10 sites, float64 + half trie  max|T-sweep| 6.1e-15
C. 18 sites, maxm 40, present              1.71 s  x1.00  max|T-present| 0.0e+00
C. 18 sites, maxm 40, float64              0.50 s  x3.42  max|T-present| 1.4e-16  arithmetic float64
C. 18 sites, maxm 40, half trie            0.86 s  x1.99  max|T-present| 3.1e-16
C. 18 sites, maxm 40, float64 + half trie  0.27 s  x6.41  max|T-present| 3.3e-16  arithmetic float64
bounds: max|T-reference| < 1e-4 (ground state error), max|T-present| < 1e-10, gain >= 1.3
VERDICT: BUG (gain x6.41)
````
**Reader**: made the test check the type of the arrays, since a complex
run gives the same numbers.

### 33. `gs_energy_generalized` on a chain that was solved before stays in the charge sector of the stored state: -2.494 for a smallest eigenvalue of -2.860, in 20 of 24 runs, with no warning

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `groundstate`

**Status**: FIXED in 657328dc. The solve starts from a random state, and
a certificate checks the result: the lowest eigenvalue of H - lambda A
has to be zero (`GENERALIZED_TOL = 1e-6`, in units of the coefficients).
When it is negative the solve goes on from that state. The certificate
is in `chain.generalized_certificate`. NUMBERS CHANGE for a solved
chain: -2.49357713 where the exact value is -2.85999337 (6 sites, A = 1
+ 0.3 Sz), -3.37493260 for -3.72780061 (8 sites, A = 1 + 0.2 Sz), and
-1.46366795 for -1.52553236 (spinless fermions with repulsion, 6 sites,
A = 1 + N)
(`tests/test_audit_2026_12_23_gslayer.py::test_generalized_eigenvalue_of_a_solved_chain`,
`tests/test_audit_2026_12_23_gslayer.py::test_generalized_certificate_leaves_a_wrong_sector`).

**Where**: `src/dmrgpy/groundstate.py` (`gs_energy_generalized`),
`src/dmrgpy/pyitensor/chain.py:1293`,
`src/dmrgpy/mpscpp3/chain_session.h` (`Chain::gs_energy_generalized`)

When H and A conserve a charge, a DMRG sweep that starts from a state of
one charge does not leave it. The ground state of H has Sz = 0, and the
metric moves the smallest lambda to another sector. A chain that was
never solved starts from a random state, and it was wrong in 1 of 24
runs.

Repro, `groundstate/c1.py`:

````python
"""c1: gs_energy_generalized(A) on a chain that has been solved before
(gs_energy(), or the same call with another A) starts from the state left in
the session. H and A conserve a charge, a two-site sweep then stays in the
charge sector of that state, and lambda is the lowest one of that sector and
not the smallest one. Reference: dense H and A, scipy.linalg.eigh(H,A), whole
space and block by block. Controls: the same call on a chain never solved,
and after _session.clear_wavefunction() (the proposed fix)."""
import os, sys, time, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)

import scipy.linalg as sla
BOUND = 1e-3        # error of lambda that counts as wrong
DRAWS = 3


def site(op, i, n):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n-1-i)))


sz = np.diag([0.5, -0.5]); sp = np.array([[0., 1.], [0., 0.]])


def dense_heisenberg(n):
    H = 0
    for i in range(n-1):
        f = site(sp, i, n) @ site(sp.T, i+1, n)
        H = H + site(sz, i, n) @ site(sz, i+1, n) + 0.5*(f + f.T)
    return H, sum(site(sz, i, n) for i in range(n))


def dense_tv(n, V):
    # spinless fermions, first-neighbor hopping on an open chain: the
    # Jordan-Wigner string drops out, so hard-core bosons give H exactly
    N = [site(np.diag([0., 1.]), i, n) for i in range(n)]
    c = [site(sp, i, n) for i in range(n)]   # |0> first, |1> second
    H = 0
    for i in range(n-1):
        f = c[i].T @ c[i+1]
        H = H - (f + f.T) + V*(N[i]-0.5*np.eye(2**n)) @ (N[i+1]-0.5*np.eye(2**n))
    return H, sum(N)


def reference(H, Q, a):
    """smallest lambda, its charge, that of the ground state of H, blocks"""
    A = np.eye(len(H)) + a*Q
    q = np.round(np.diag(Q), 6)
    lam, e = {}, {}
    for c in np.unique(q):
        s = np.where(q == c)[0]
        h = H[np.ix_(s, s)]
        lam[float(c)] = sla.eigh(h, A[np.ix_(s, s)], eigvals_only=True)[0]
        e[float(c)] = np.linalg.eigvalsh(h)[0]
    full = sla.eigh(H, A, eigvals_only=True)[0]
    return full, min(lam, key=lam.get), min(e, key=e.get), lam


def setup(ch, v):
    if v == "python": ch.setup_python()
    else: ch.setup_cpp(version=v)
    ch.maxm, ch.nsweeps, ch.cutoff = 40, 12, 1e-12


def spin(n, v):
    sc = spinchain.Spin_Chain([2]*n)
    setup(sc, v)
    h = 0
    for i in range(n-1): h = h + sc.SS(i, i+1)
    sc.set_hamiltonian(h)
    return sc, sum(sc.Sz)


def fermion(n, v, V=3.0):
    fc = fermionchain.Fermionic_Chain(n)
    setup(fc, v)
    h = 0
    for i in range(n-1):
        h = h - fc.Cdag[i]*fc.C[i+1] - fc.Cdag[i+1]*fc.C[i]
        h = h + V*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h)
    return fc, sum(fc.N)


# (label, builder, dense, n, a of A=1+a*Q, a of an earlier A or None)
CASES = [
    ("Heisenberg n=6, A=1+0.3*Sz", spin, dense_heisenberg, 6, 0.3, None),
    ("Heisenberg n=8, A=1+0.2*Sz", spin, dense_heisenberg, 8, 0.2, None),
    ("Heisenberg n=6, A=1-0.3*Sz then A=1+0.3*Sz", spin, dense_heisenberg,
        6, 0.3, -0.3),
    ("t-V n=6 (guide), A=1+0.5*N", fermion, lambda n: dense_tv(n, 3.0),
        6, 0.5, None),
    ("t-V n=6, A=1+1.0*N", fermion, lambda n: dense_tv(n, 3.0), 6, 1.0, None),
]
wrong = []
t0 = time.time()
for label, build, dense, n, a, aprev in CASES:
    H, Q = dense(n)
    lam, qlam, qgs, blocks = reference(H, Q, a)
    if aprev is not None:   # the sector the earlier call ends in
        qgs = reference(H, Q, aprev)[1]
    print("\n==", label)
    print("  exact lambda %.8f in charge %+.1f; the start has charge %+.1f, "
          "whose lowest lambda is %.8f" % (lam, qlam, qgs, blocks[qgs]))
    if qlam == qgs:
        print("  this case does not discriminate"); continue
    for v in BACKENDS:
        for d in range(DRAWS):
            try:
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    ch, q = build(n, v)
                    if aprev is None: ch.gs_energy()
                    else: ch.gs_energy_generalized(1 + aprev*q)
                    warm = ch.gs_energy_generalized(1 + a*q)
                    qwarm = np.real(ch.vev(q))
                    ch, q = build(n, v)
                    fresh = ch.gs_energy_generalized(1 + a*q)
                    ch, q = build(n, v)
                    ch.gs_energy()
                    ch._session.clear_wavefunction()
                    fixed = ch.gs_energy_generalized(1 + a*q)
            except Exception:
                traceback.print_exc(); continue
            print("  %-6s draw %d solved-before %.8f (err %.1e, <Q>=%+.3f) | "
                  "never-solved %.8f (err %.1e) | cleared %.8f (err %.1e) | "
                  "warnings %s" % (v, d, warm, warm-lam, qwarm, fresh,
                  fresh-lam, fixed, fixed-lam,
                  sorted({str(x.message)[:50] for x in w})), flush=True)
            wrong.append((abs(warm-lam) > BOUND, abs(fresh-lam) > BOUND,
                          abs(fixed-lam) > BOUND))
W = np.array(wrong, dtype=int).reshape(-1, 3)
print("\nwrong by more than %g, out of %d: solved before %d, never solved %d, "
      "cleared %d; %.0f s" % ((BOUND, len(W)) + tuple(W.sum(axis=0))
      + (time.time()-t0,)))
# a call on a valid chain with an error above the bound, silently
print("VERDICT: BUG" if W[:, 0].any() or W[:, 1].any() else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]

== Heisenberg n=6, A=1+0.3*Sz
  exact lambda -2.85999337 in charge -1.0; the start has charge +0.0, whose lowest lambda is -2.49357713
  python draw 0 solved-before -2.49357713 (err 3.7e-01, <Q>=-0.000) | never-solved -2.85999337 (err -7.1e-15) | cleared -2.85999337 (err -5.3e-15) | warnings []
  python draw 1 solved-before -2.49357713 (err 3.7e-01, <Q>=-0.000) | never-solved -2.85999337 (err -8.0e-15) | cleared -2.85999337 (err -7.5e-15) | warnings []
  python draw 2 solved-before -2.49357713 (err 3.7e-01, <Q>=-0.000) | never-solved -2.85999337 (err -8.0e-15) | cleared -2.85999337 (err -8.4e-15) | warnings []
  3      draw 0 solved-before -2.49357713 (err 3.7e-01, <Q>=-0.000) | never-solved -2.85999337 (err 1.5e-14) | cleared -2.49357713 (err 3.7e-01) | warnings []
  3      draw 1 solved-before -2.49357713 (err 3.7e-01, <Q>=+0.000) | never-solved -2.85999337 (err -4.4e-15) | cleared -2.49357713 (err 3.7e-01) | warnings []
  3      draw 2 solved-before -2.49357713 (err 3.7e-01, <Q>=+0.000) | never-solved -2.49357713 (err 3.7e-01) | cleared -2.49357713 (err 3.7e-01) | warnings []

== Heisenberg n=8, A=1+0.2*Sz
  exact lambda -3.72780061 in charge -1.0; the start has charge +0.0, whose lowest lambda is -3.37493260
  python draw 0 solved-before -3.37493260 (err 3.5e-01, <Q>=+0.000) | never-solved -3.72780061 (err 4.0e-15) | cleared -3.72780061 (err 6.7e-15) | warnings []
  python draw 1 solved-before -3.37493260 (err 3.5e-01, <Q>=+0.000) | never-solved -3.72780061 (err 3.6e-15) | cleared -3.72780061 (err 6.2e-15) | warnings []
  python draw 2 solved-before -3.37493260 (err 3.5e-01, <Q>=+0.000) | never-solved -3.72780061 (err 6.2e-15) | cleared -3.72780061 (err 6.2e-15) | warnings []
  3      draw 0 solved-before -3.37493260 (err 3.5e-01, <Q>=-0.000) | never-solved -3.72780061 (err -8.4e-15) | cleared -3.72780061 (err -6.7e-15) | warnings []
  3      draw 1 solved-before -3.37493260 (err 3.5e-01, <Q>=+0.000) | never-solved -3.72780061 (err -7.5e-15) | cleared -3.72780061 (err -7.1e-15) | warnings []
  3      draw 2 solved-before -3.37493260 (err 3.5e-01, <Q>=+0.000) | never-solved -3.72780061 (err -5.3e-15) | cleared -3.72780061 (err -5.8e-15) | warnings []

== Heisenberg n=6, A=1-0.3*Sz then A=1+0.3*Sz
  exact lambda -2.85999337 in charge -1.0; the start has charge +1.0, whose lowest lambda is -1.53999643
  python draw 0 solved-before -2.85999337 (err -8.0e-15, <Q>=-1.000) | never-solved -2.85999337 (err -7.5e-15) | cleared -2.85999337 (err -6.2e-15) | warnings []
  python draw 1 solved-before -2.85999337 (err -8.4e-15, <Q>=-1.000) | never-solved -2.85999337 (err -7.1e-15) | cleared -2.85999337 (err -7.1e-15) | warnings []
  python draw 2 solved-before -2.85999337 (err -6.2e-15, <Q>=-1.000) | never-solved -2.85999337 (err -8.0e-15) | cleared -2.85999337 (err -6.7e-15) | warnings []
  3      draw 0 solved-before -2.85999337 (err -5.3e-15, <Q>=-1.000) | never-solved -2.85999337 (err -4.4e-15) | cleared -2.49357713 (err 3.7e-01) | warnings []
  3      draw 1 solved-before -2.49357713 (err 3.7e-01, <Q>=+0.000) | never-solved -2.85999337 (err -4.9e-15) | cleared -2.85999337 (err -3.6e-15) | warnings []
  3      draw 2 solved-before -2.49357713 (err 3.7e-01, <Q>=+0.000) | never-solved -2.85999337 (err -4.4e-15) | cleared -2.49357713 (err 3.7e-01) | warnings []

== t-V n=6 (guide), A=1+0.5*N
  exact lambda -2.34186871 in charge +3.0; the start has charge +3.0, whose lowest lambda is -2.34186871
  this case does not discriminate

== t-V n=6, A=1+1.0*N
  exact lambda -1.52553236 in charge +2.0; the start has charge +3.0, whose lowest lambda is -1.46366795
  python draw 0 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -5.1e-15) | cleared -1.52553236 (err -5.6e-15) | warnings []
  python draw 1 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -5.6e-15) | cleared -1.52553236 (err -5.8e-15) | warnings []
  python draw 2 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -4.9e-15) | cleared -1.52553236 (err -5.3e-15) | warnings []
  3      draw 0 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -4.4e-16) | cleared -1.52553236 (err -4.4e-16) | warnings []
  3      draw 1 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -2.2e-16) | cleared -1.46366795 (err 6.2e-02) | warnings []
  3      draw 2 solved-before -1.46366795 (err 6.2e-02, <Q>=+3.000) | never-solved -1.52553236 (err -4.4e-16) | cleared -1.52553236 (err -4.4e-16) | warnings []

wrong by more than 0.001, out of 24: solved before 20, never solved 1, cleared 6; 16 s
VERDICT: BUG
````
**Reader**: ran the certificate 40 times in each of four cases, on both
backends: no run is wrong. The cost is 2.3 to 4.4 times that of
`gs_energy()` on v3 and 1.0 to 2.5 times on `"python"`. The reader also
found that a refused sector dropped the Hamiltonian of the session,
which is fixed in the same commit
(`test_a_refused_sector_leaves_the_session_usable`).

### 34. `mode="ED"` stays in the conserved sector after `promote_to_dense()`: `get_excited` misses the ground state

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `groundstate`

**Status**: FIXED in 657328dc, `_drop_ED_obj` at every change of the
sector or of H. NUMBERS CHANGE for this sequence of calls: the lowest
level went from -2.00199536 to -2.49357713
(`tests/test_audit_2026_12_23_gslayer.py::test_ed_leaves_the_sector_with_promote_to_dense`).

**Where**: `src/dmrgpy/manybodychain.py:710-813` (`promote_to_dense`),
`get_ED_obj` of the four chain modules

The ED object was built in the sector and kept. After the promotion the
chain has no sector, but ED gave [-2.00199536, -1.42146154, -1.01420703,
-0.87278875] instead of the singlet at -2.49357713 and the triplet at
-2.00199536.

Repro, `groundstate/c2.py`:

````python
"""c2: after promote_to_dense() the chain has no conserved sector, but the ED
object built while the sector was set is kept, so mode="ED" goes on answering
inside the old sector. Two chains make the same public calls and differ only
in one gs_energy(mode="ED") made while the sector was on. Reference: dense
matrices built here."""
import os, sys, time, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)

BOUND = 1e-6
n = 6
sz = np.diag([0.5, -0.5]); sp = np.array([[0., 1.], [0., 0.]])


def site(op, i):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n-1-i)))


H = 0
for i in range(n-1):
    f = site(sp, i) @ site(sp.T, i+1)
    H = H + site(sz, i) @ site(sz, i+1) + 0.5*(f + f.T)
Q = np.diag(sum(site(sz, i) for i in range(n)))
full = np.linalg.eigvalsh(H)[:4]
s = np.where(np.abs(Q-1.) < 1e-9)[0]
print("dense, whole space ", np.round(full, 8))
print("dense, Sz=1 sector ", np.round(np.linalg.eigvalsh(H[np.ix_(s, s)])[:4], 8))
bug = False
for v in BACKENDS:
    res = {}
    for ed_before in (False, True):
        try:
            sc = spinchain.Spin_Chain([2]*n)
            if v == "python": sc.setup_python()
            else: sc.setup_cpp(version=v)
            sc.maxm, sc.nsweeps = 30, 12
            h = 0
            for i in range(n-1): h = h + sc.SS(i, i+1)
            sc.set_hamiltonian(h)
            sc.set_conserved_sector(Sz=2)     # 2*Sz, so Sz=1
            e_sector = sc.gs_energy()
            if ed_before: sc.gs_energy(mode="ED")
            sc.promote_to_dense()
            es = np.real(np.array(sc.get_excited(n=4, mode="ED")))
            print("%-6s ED used in the sector: %-5s sector now %r, "
                  "get_excited(n=4,mode='ED') = %s" % (v, ed_before,
                  sc.conserved_sector, np.round(es, 8)))
            res[ed_before] = es
            # an operator that leaves the sector, legal after the promotion
            try:
                x = sc.vev(sc.Sx[0]*sc.Sz[1] + sc.Sz[1]*sc.Sx[0], mode="ED")
                print("        vev of an Sx Sz operator on ED:", np.round(x, 8))
            except Exception as e:
                print("        vev of an Sx Sz operator on ED raises",
                      type(e).__name__, str(e)[:150])
        except Exception:
            traceback.print_exc()
    if len(res) == 2:
        e0 = np.max(np.abs(res[False]-full))
        e1 = np.max(np.abs(res[True]-full))
        print("%-6s max error against the whole space: %.2e without, %.2e "
              "with the earlier ED call" % (v, e0, e1), flush=True)
        # same calls, same chain, two answers, one of them exact
        bug = bug or (e0 < BOUND and e1 > 1e3*BOUND)
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
dense, whole space  [-2.49357713 -2.00199536 -2.00199536 -2.00199536]
dense, Sz=1 sector  [-2.00199536 -1.42146154 -1.01420703 -0.87278875]
python ED used in the sector: False sector now None, get_excited(n=4,mode='ED') = [-2.49357713 -2.00199536 -2.00199536 -2.00199536]
        vev of an Sx Sz operator on ED: 0j
python ED used in the sector: True  sector now None, get_excited(n=4,mode='ED') = [-2.00199536 -1.42146154 -1.01420703 -0.87278875]
        vev of an Sx Sz operator on ED raises ValueError this operator (Sx[0]*Sz[1] + Sz[1]*Sx[0]) does not conserve ['Sz'], which the conserved sector {'Sz': 2} fixes. Measure it after clearing the sector w
python max error against the whole space: 0.00e+00 without, 1.13e+00 with the earlier ED call
3      ED used in the sector: False sector now None, get_excited(n=4,mode='ED') = [-2.49357713 -2.00199536 -2.00199536 -2.00199536]
        vev of an Sx Sz operator on ED: 0j
3      ED used in the sector: True  sector now None, get_excited(n=4,mode='ED') = [-2.00199536 -1.42146154 -1.01420703 -0.87278875]
        vev of an Sx Sz operator on ED raises ValueError this operator (Sx[0]*Sz[1] + Sz[1]*Sx[0]) does not conserve ['Sz'], which the conserved sector {'Sz': 2} fixes. Measure it after clearing the sector w
3      max error against the whole space: 0.00e+00 without, 1.13e+00 with the earlier ED call
VERDICT: BUG
````
### 35. `get_gs(best=True, n=k)` makes none of its k solves when the chain already holds a state: 0 solves in 6 of 6 cases

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `groundstate`

**Status**: FIXED in 657328dc, `best=True` always solves. NUMBERS CHANGE
where the stored state was a bad one, in the example from -2.00199536 to
-2.49357713
(`tests/test_audit_2026_12_23_gslayer.py::test_best_of_n_solves_replaces_a_stored_state`).

**Where**: `src/dmrgpy/manybodychain.py:1850-1873` (`get_gs`)

The user calls this when the first answer looks wrong, and it returned
that same answer. In the example the chain holds the state found in a
field, and the field is then removed. In one of the six cases, on v3,
the warm start had ended at the wrong level, and the call kept it.

Repro, `groundstate/c3.py`:

````python
"""c3: get_gs(best=True, n=k) on a chain that holds a solved state returns
that state and makes none of the k solves. The guide (solver.md) offers this
call for a solve that ended in an excited state. Here a warm start from a
state in a field leaves the solve in the wrong Sz sector, and best=True is
called to repair it. Reference: dense diagonalization. Control: the same call
after restart()."""
import os, sys, time, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)

from dmrgpy import groundstate
BOUND = 1e-3
n = 6
sz = np.diag([0.5, -0.5]); sp = np.array([[0., 1.], [0., 0.]])


def site(op, i):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n-1-i)))


H = 0
for i in range(n-1):
    f = site(sp, i) @ site(sp.T, i+1)
    H = H + site(sz, i) @ site(sz, i+1) + 0.5*(f + f.T)
exact = np.linalg.eigvalsh(H)[0]
print("exact ground state energy %.8f" % exact)

calls = [0]
original = groundstate.best_gs
def counted(sc, n=1, **kwargs):
    calls[0] += n
    return original(sc, n=n, **kwargs)
groundstate.best_gs = counted

rows = []
for v in BACKENDS:
    for B in (0.8, 1.2, 3.0):      # the start: ground state in the field B
        try:
            sc = spinchain.Spin_Chain([2]*n)
            if v == "python": sc.setup_python()
            else: sc.setup_cpp(version=v)
            sc.maxm, sc.nsweeps = 30, 10
            h = 0
            for i in range(n-1): h = h + sc.SS(i, i+1)
            sc.set_hamiltonian(h + B*sum(sc.Sz))
            sc.gs_energy()
            wf = sc.get_gs()
            sc.set_hamiltonian(h)
            e_warm = sc.gs_energy(wf0=wf, reconverge=True)
            calls[0] = 0
            sc.get_gs(best=True, n=3)
            solves, e_best = calls[0], sc.gs_energy()
            sc.restart()
            calls[0] = 0
            sc.get_gs(best=True, n=3)
            e_ref = sc.gs_energy()
            print("%-6s B=%.1f warm-started %.8f | best of 3: %d solves, "
                  "%.8f (err %.1e) | after restart(): %d solves, %.8f "
                  "(err %.1e)" % (v, B, e_warm, solves, e_best, e_best-exact,
                  calls[0], e_ref, e_ref-exact), flush=True)
            rows.append((solves, e_best-exact, e_ref-exact))
        except Exception:
            traceback.print_exc()
# the wrong energy survives best=True where three real solves find the exact one
bug = any(r[0] == 0 and r[1] > BOUND and abs(r[2]) < BOUND for r in rows)
print("cases where best=True made no solve: %d of %d"
      % (sum(r[0] == 0 for r in rows), len(rows)))
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
exact ground state energy -2.49357713
python B=0.8 warm-started -2.49357713 | best of 3: 0 solves, -2.49357713 (err -4.4e-16) | after restart(): 3 solves, -2.49357713 (err 4.4e-16)
python B=1.2 warm-started -2.49357713 | best of 3: 0 solves, -2.49357713 (err 0.0e+00) | after restart(): 3 solves, -2.49357713 (err 8.9e-16)
python B=3.0 warm-started -2.49357713 | best of 3: 0 solves, -2.49357713 (err 1.3e-15) | after restart(): 3 solves, -2.49357713 (err 4.4e-16)
3      B=0.8 warm-started -2.49357713 | best of 3: 0 solves, -2.49357713 (err -4.4e-16) | after restart(): 3 solves, -2.49357713 (err -1.8e-15)
3      B=1.2 warm-started -2.00199536 | best of 3: 0 solves, -2.00199536 (err 4.9e-01) | after restart(): 3 solves, -2.49357713 (err -1.8e-15)
3      B=3.0 warm-started -2.49357713 | best of 3: 0 solves, -2.49357713 (err -1.8e-15) | after restart(): 3 solves, -2.49357713 (err -4.4e-16)
cases where best=True made no solve: 6 of 6
VERDICT: BUG
````
**Reader**: found the same after `promote_to_dense()` on `"python"`: the
state of the sector was still given back as the solution. This is fixed
in cb7f5dde.

### 36. `excited_vev` compresses O|n> to `maxm` before the overlap: 23.91 where the same states give 24.43 at `maxm=6`

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `groundstate`

**Status**: FIXED in 657328dc, the sandwich <n|O|n> is contracted
without compression, as in `vev()`. NUMBERS CHANGE on truncated states:
on `"python"` 23.913367 to 24.427701 at `maxm=6`, 24.709864 to 24.787621
at 10, and 24.798457 to 24.799693 at 16, where ED gives 24.799775
(`tests/test_audit_2026_12_23_gslayer.py::test_excited_vev_is_the_exact_sandwich`).

**Where**: `src/dmrgpy/manybodychain.py:1222-1228` (`excited_vev_MB`)

The state O|n> of a sum over all pairs needs a larger bond dimension
than |n>. The script ends in `VERDICT: OK` because its bound asks at
once for an error ten times that of the states and above 1e-3 of the
value, and no row has both. The error of the compression is larger than
the one of the states in every row of the table, and it is avoidable, so
we keep the finding.

Repro, `groundstate/c4.py`:

````python
"""c4: excited_vev(MO,n) forms <n|(MO|n>), with MO|n> compressed to the
chain's maxm, where vev() contracts <n|MO|n> with no compression. The same
states give two numbers. Reference: the exact sandwich wf.aMb(MO,wf) on the
very states excited_vev used, and vev(MO,wf=wf); and ED for the size of the
error of the states themselves."""
import os, sys, time, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)

n, NST = 10, 3
rows = []
t0 = time.time()
for v in BACKENDS:
    for maxm in (6, 10, 16):
        try:
            sc = spinchain.Spin_Chain([2]*n)
            if v == "python": sc.setup_python()
            else: sc.setup_cpp(version=v)
            sc.maxm, sc.nsweeps = maxm, 12
            h = 0
            for i in range(n-1):
                h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
                      + 0.7*sc.Sz[i]*sc.Sz[i+1]
            sc.set_hamiltonian(h)
            # n*S(q=pi), the staggered structure factor
            MO = 0
            for i in range(n):
                for j in range(n):
                    MO = MO + (-1)**(i-j)*sc.SS(i, j)
            kept = {}
            get = sc.get_excited_states
            def spy(**kw):           # keep the states excited_vev reads
                kept["r"] = get(**kw)
                return kept["r"]
            sc.get_excited_states = spy
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                got = np.real(sc.excited_vev(MO, n=NST))
            wfs = kept["r"][1]
            del sc.get_excited_states
            exact = np.array([np.real(x.aMb(MO, x)/x.dot(x)) for x in wfs])
            check = np.array([np.real(sc.vev(MO, wf=x)) for x in wfs])
            ed = np.real(sc.excited_vev(MO, n=NST, mode="ED"))
        except Exception:
            traceback.print_exc(); continue
        d_ev = np.max(np.abs(got-exact)); d_ed = np.max(np.abs(exact-ed))
        d_ck = np.max(np.abs(check-exact))
        print("%-6s maxm=%2d excited_vev %s\n              same states  %s "
              "(vev agrees to %.1e)\n              ED           %s" % (v,
              maxm, np.round(got, 6), np.round(exact, 6), d_ck, np.round(ed, 6)))
        print("              error of excited_vev on its own states %.2e, error "
              "of the states against ED %.2e, warnings %s" % (d_ev, d_ed,
              sorted({str(x.message)[:60] for x in w})), flush=True)
        rows.append((d_ev, d_ed, d_ck, np.max(np.abs(exact))))
# the compression, not the state, sets the error: 10 times the error of the
# state itself and above 1e-3 of the value
bug = any(r[0] > 10*r[1] and r[0] > 1e-3*r[3] and r[2] < 1e-8*r[3]
          for r in rows)
print("%.0f s" % (time.time()-t0))
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
python maxm= 6 excited_vev [23.913367 21.418757 21.405628]
              same states  [24.427701 21.73609  21.736103] (vev agrees to 7.1e-15)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 5.14e-01, error of the states against ED 3.72e-01, warnings ['excited_states: state 0 (E=-3.84552) has energy fluctuation ', 'excited_states: state 1 (E=-3.57802) has energy fluctuation '
python maxm=10 excited_vev [24.709864 21.82542  21.81646 ]
              same states  [24.787621 21.822056 21.82202 ] (vev agrees to 7.1e-15)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 7.78e-02, error of the states against ED 2.55e-02, warnings ['excited_states: state 0 (E=-3.84711) has energy fluctuation ', 'excited_states: state 1 (E=-3.57856) has energy fluctuation '
python maxm=16 excited_vev [24.798457 21.847351 21.846404]
              same states  [24.799693 21.847246 21.847246] (vev agrees to 7.1e-15)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 1.24e-03, error of the states against ED 2.63e-04, warnings ['excited_states: state 1 (E=-3.57857) has energy fluctuation ', 'excited_states: state 2 (E=-3.57857) has energy fluctuation '
3      maxm= 6 excited_vev [23.907349 21.400959 21.394967]
              same states  [24.426139 21.728467 21.724637] (vev agrees to 7.1e-15)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 5.19e-01, error of the states against ED 3.74e-01, warnings ['excited_states: state 0 (E=-3.84552) has energy fluctuation ', 'excited_states: state 1 (E=-3.57802) has energy fluctuation '
3      maxm=10 excited_vev [24.708475 21.83396  21.842864]
              same states  [24.787632 21.84223  21.841411] (vev agrees to 1.1e-14)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 7.92e-02, error of the states against ED 1.21e-02, warnings ['excited_states: state 0 (E=-3.84711) has energy fluctuation ', 'excited_states: state 1 (E=-3.57856) has energy fluctuation '
3      maxm=16 excited_vev [24.798803 21.844579 21.843342]
              same states  [24.799693 21.847248 21.847249] (vev agrees to 3.6e-15)
              ED           [24.799775 21.847509 21.847509]
              error of excited_vev on its own states 3.91e-03, error of the states against ED 2.61e-04, warnings ['excited_states: state 1 (E=-3.57857) has energy fluctuation ', 'excited_states: state 2 (E=-3.57857) has energy fluctuation '
24 s
VERDICT: OK
````
### 37. The default solver of `submode="CVM"` is 7 to 31 times slower than the two-site sweeps, and at a truncated bond dimension it is 1.1 of the peak off

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `cvm`

**Status**: FIXED in d010a38b and 657328dc. `cvm_solver="direct"`, the
sweeps of `submode="CVM_explicit"`, is the default on v3 and `"python"`.
In a conserved sector and for operators already compiled as MPOs the
conjugate gradient is taken, with a warning. v2 and `julia_live` keep
the conjugate gradient. NUMBERS CHANGE for `submode="CVM"` on truncated
states: on 8 sites with a ground state kept at `maxm=4`, 0.61918812 to
0.63892941, where the exact value for that state is 0.6389294136
(`tests/test_audit_2026_12_23_resolvent.py::test_cvm_default_is_accurate_at_a_truncated_bond`,
`tests/test_audit_2026_12_23_resolvent.py::test_cvm_default_returns_the_density_of_complex_weights`,
`tests/test_audit_2026_12_23_resolvent.py::test_cvm_in_a_sector_takes_the_conjugate_gradient_and_says_so`).

**Where**: `src/dmrgpy/cvm.py` (`cvm_correction_vector`,
`dynamical_correlator`), `src/dmrgpy/manybodychain.py` (`cvm_solver`)

The conjugate gradient adds and truncates whole states about 100 times
per frequency. Its operator is the square of H - E0 - omega, so it is
badly conditioned, and the truncation errors grow along the recursion.
At the full bond dimension both solvers are exact, and the three
frequencies went from 7.21 to 0.23 s and from 7.73 to 0.27 s. At 12
sites and `maxm=30` they went from 13.96 to 2.11 s, and the error from
1.1 to 9.4e-6 of the peak. The other proposal of the script, a fused
step of the conjugate gradient, was refuted by the same run: it takes
1000 iterations on the truncated state.

Repro, `cvm/c4.py`:

````python
"""c4 (optimization): submode="CVM" on "python". Each frequency is a global
conjugate gradient (CG) on M = (H-w-E0)^2+eta^2, with 2 truncated MPO
applies, 4 truncated MPS sums and 4 overlaps per iteration. Two proposals,
both through the public call:
 (i) fused CG: w = (H-w-E0) p gives <p|M|p> = <w|w> + eta^2 <p|p> with no
     second apply, and r - alpha*M p = r - alpha*(H-w-E0) w - alpha*eta^2 p
     is ONE sketched_sum (it takes MPO terms): 1 apply + 1 fused sum in the
     place of 2 applies + 2 sums. Same algorithm, stop and exits.
 (ii) the direct two-site solve, public submode="CVM_explicit", what CVM
     could take where cvmexplicit.applies is True. A switch of route: equal
     where nothing is truncated, not the same number under truncation.
Exact reference: the Sz=0 block built here."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import io, contextlib, warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cvm, mps
from dmrgpy.mpsalgebra import push_sweep_params
from dmrgpy.pyitensor.mpsalgebra import sketched_sum
print("dmrgpy from", dmrgpy.__file__)


def poles(n, i, j):
    allst = np.arange(2**n)
    st = allst[((allst[:, None] >> np.arange(n)) & 1).sum(axis=1) == n//2]
    b = ((st[:, None] >> np.arange(n)) & 1)
    H = np.diag(((b[:, :-1]-0.5)*(b[:, 1:]-0.5)).sum(axis=1))
    for k in range(n-1):
        f = np.where(b[:, k] != b[:, k+1])[0]
        H[np.searchsorted(st, st[f] ^ (3 << k)), f] += 0.5
    e, v = np.linalg.eigh(H)
    return e-e[0], ((v.T @ ((b[:, i]-0.5)*v[:, 0]))
                    * (v.T @ ((b[:, j]-0.5)*v[:, 0])))


present = cvm.cvm_correction_vector


def fused(self, A, B, omega, eta, tol=1e-5, max_it=1000, b=None):
    """cvm_correction_vector with the applies and sums of a step fused; the
    stop, the functional phi and both early exits are copied from it"""
    wf0 = self.get_gs()
    with cvm._cvm_sweep_params(self):
        Hs = self.toMPO(self.hamiltonian-(self.e0+omega))
        if b is None: b = cvm._cvm_rhs(self, B, wf0, eta)
        bnorm = np.sqrt(abs(b.dot(b).real)); target = tol*bnorm
        ses = self._session
        xc, r, p, rs_old = None, b, b, bnorm**2
        best_xc, best_res, best_phi = None, bnorm, 0.
        patience, blowup = int(self.cvm_patience), float(self.cvm_blowup)
        since, niter = 0, 0
        for k in range(max_it):
            if best_res <= target: break
            w = Hs*p
            alpha = rs_old/(w.dot(w).real+eta*eta*p.dot(p).real)
            xc = alpha*p if xc is None else xc + alpha*p
            push_sweep_params(self)
            h = sketched_sum([(1.0, None, r.cpp_handle),
                              (-alpha, Hs.cpp_handle, w.cpp_handle),
                              (-alpha*eta*eta, None, p.cpp_handle)],
                             cutoff=ses.cutoff, maxdim=ses.maxm)
            r = mps.MPS(self, cpp_handle=h).copy()
            rs_new = r.dot(r).real; res = np.sqrt(abs(rs_new)); niter = k+1
            phi = -0.5*(xc.dot(b)+xc.dot(r)).real
            if res <= target:
                best_xc, best_res = xc, res
                break
            s = 1e-12*abs(best_phi)
            since = 0 if phi < best_phi-s else since+1
            if phi <= best_phi+s: best_xc, best_res, best_phi = xc, res, phi
            if since >= patience: break
            if phi > best_phi and res > blowup*best_res: break
            p = r + (rs_new/rs_old)*p
            rs_old = rs_new
        cvm._warn_if_unconverged(self, omega, best_res, tol, bnorm)
        if best_xc is None: return 0., 0.*b, niter, best_res
        return -wf0.dot(A*best_xc)/np.pi, best_xc, niter, best_res


def call(sc, submode, f, pair, es, delta):
    cvm.cvm_correction_vector = f
    cvm._UNCONVERGED_WARNED.clear()
    try:
        with warnings.catch_warnings(record=True) as wl, \
                contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("always")
            t0 = time.time()
            _, y, rep = sc.get_dynamical_correlator(submode=submode, name=pair,
                                            es=es, delta=delta, info=True)
            dt = time.time()-t0
    finally:
        cvm.cvm_correction_vector = present
    return np.asarray(y), dt, len(wl), rep.get("iterations", rep.get("sweeps"))


delta, es = 0.1, np.array([0.4, 1.2, 2.0])
routes = (("present CG", "CVM", present), ("fused CG", "CVM", fused),
          ("CVM_explicit", "CVM_explicit", present))
gain = {"fused CG": [], "CVM_explicit": []}
for n, maxm, (i, j) in ((10, 32, (0, 0)), (10, 32, (3, 5)), (12, 30, (6, 6))):
    sc = spinchain.Spin_Chain([2]*n); sc.setup_python()
    sc.set_hamiltonian(sum(sc.Sx[k]*sc.Sx[k+1]+sc.Sy[k]*sc.Sy[k+1]
                           + sc.Sz[k]*sc.Sz[k+1] for k in range(n-1)))
    sc.maxm = maxm
    t0 = time.time()
    with contextlib.redirect_stdout(io.StringIO()): sc.gs_energy()
    tgs = time.time()-t0
    pair = (sc.Sz[i], sc.Sz[j])
    D, W = poles(n, i, j)
    lor = lambda x: (W*delta/np.pi/((x[:, None]-D)**2+delta**2)).sum(axis=1)
    peak, ex = np.max(np.abs(lor(np.linspace(0., 4., 801)))), lor(es)
    # solves of seconds each: one timing per route after a warm-up of the
    # direct one, whose first call imports and compiles nothing else later
    call(sc, "CVM_explicit", present, pair, es[:1], delta)
    full = maxm >= 2**(n//2)
    print("n=%d maxm=%d (%s) pair (%d,%d), %d frequencies, ground state %.1f s"
          % (n, maxm, "full" if full else "truncated", i, j, len(es), tgs))
    ref = None
    for label, sub, f in routes:
        y, dt, nw, its = call(sc, sub, f, pair, es, delta)
        err = np.max(np.abs(y-ex))/peak
        if ref is None:
            ref = (y, dt, err)
            print("   %-13s %.2f s, share of ground state + call %.2f, "
                  "iterations %s, error/peak %.1e, warnings %d"
                  % (label, dt, dt/(dt+tgs), its, err, nw), flush=True)
            continue
        d = np.max(np.abs(y-ref[0]))/peak
        sound = err <= max(1e-3, 1.2*ref[2]) and (d < 1e-3 or not full)
        gain[label].append(bool(ref[1]/dt >= 1.3 and sound))
        print("   %-13s %.2f s, ratio %.2f, iterations or sweeps %s, "
              "error/peak %.1e, |difference|/peak %.1e, warnings %d"
              % (label, dt, ref[1]/dt, its, err, d, nw), flush=True)
print("rows where a proposal gains and is sound:", gain)
print("bound: in every row a ratio >= 1.3, an error from ED within 1.2 times "
      "the present one (or 1e-3 of the peak), and a difference < 1e-3 of the "
      "peak where nothing is truncated; BUG means one proposal holds")
print("VERDICT:", "BUG" if any(all(g) for g in gain.values()) else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
n=10 maxm=32 (full) pair (0,0), 3 frequencies, ground state 0.4 s
   present CG    7.21 s, share of ground state + call 0.95, iterations [56, 99, 125], error/peak 1.6e-09, warnings 0
   fused CG      5.77 s, ratio 1.25, iterations or sweeps [56, 98, 127], error/peak 3.4e-10, |difference|/peak 1.6e-09, warnings 0
   CVM_explicit  0.23 s, ratio 31.17, iterations or sweeps [2, 2, 2], error/peak 8.3e-11, |difference|/peak 1.6e-09, warnings 0
n=10 maxm=32 (full) pair (3,5), 3 frequencies, ground state 0.3 s
   present CG    7.73 s, share of ground state + call 0.96, iterations [62, 101, 130], error/peak 1.9e-08, warnings 0
   fused CG      6.02 s, ratio 1.28, iterations or sweeps [62, 101, 130], error/peak 1.9e-08, |difference|/peak 2.1e-10, warnings 0
   CVM_explicit  0.27 s, ratio 28.19, iterations or sweeps [2, 2, 2], error/peak 1.1e-10, |difference|/peak 1.9e-08, warnings 0
n=12 maxm=30 (truncated) pair (6,6), 3 frequencies, ground state 0.4 s
   present CG    13.96 s, share of ground state + call 0.97, iterations [93, 84, 144], error/peak 1.1e+00, warnings 1
   fused CG      41.54 s, ratio 0.34, iterations or sweeps [109, 156, 1000], error/peak 3.3e-01, |difference|/peak 1.1e+00, warnings 1
   CVM_explicit  2.11 s, ratio 6.60, iterations or sweeps [2, 2, 2], error/peak 9.4e-06, |difference|/peak 1.1e+00, warnings 0
rows where a proposal gains and is sound: {'fused CG': [False, False, False], 'CVM_explicit': [True, True, True]}
bound: in every row a ratio >= 1.3, an error from ED within 1.2 times the present one (or 1e-3 of the peak), and a difference < 1e-3 of the peak where nothing is truncated; BUG means one proposal holds
VERDICT: BUG
````
### 38. `submode="ROOTN"` runs its recursion twice per frequency where the second pass is the mirror image of the first: 1.9 times the time

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `cvm`

**Status**: FIXED in d010a38b. `rootndmrg._mirror_sign` and
`algebra.rootn.mirror_factor` test whether H is real and the two
starting vectors are related, and only then one pass is taken
(`tests/test_audit_2026_12_23_resolvent.py::test_rootn_one_pass_equals_two`,
`tests/test_audit_2026_12_23_resolvent.py::test_rootn_on_ed_one_pass_equals_two`).

**Where**: `src/dmrgpy/rootndmrg.py:85-165`

The two passes are at +i eta and at -i eta. For a real symmetric problem
the second is the complex conjugate of the first. The gain is 1.89 to
1.93, and the curves agree to 4.5e-10.

Repro, `cvm/c5.py`:

````python
"""c5 (optimization): submode="ROOTN" runs the whole root-N recursion twice
per frequency, at +i eta and -i eta. For a Hermitian H that is real in the
site basis, A and B each real or imaginary there and a real state (every
S^zz_ij or G_ij of a real model), G(z*) = s conj(G(z)), s=+-1, the rule
cvmexplicit.conjugation_symmetry already proves and CVM_explicit uses, so
the second pass is the conjugate of the first: half the work, the same
number. Shown by monkeypatching rootndmrg.rootn_correction_vector."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import io, contextlib, warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, rootndmrg, cppext
from dmrgpy.cvmexplicit import conjugation_symmetry
print("dmrgpy from", dmrgpy.__file__)
present, resolvent = rootndmrg.rootn_correction_vector, rootndmrg.rootn_resolvent
passes, inside = [0], [0.]


def counted(*a, **k):
    passes[0] += 1
    t0 = time.time()
    try: return resolvent(*a, **k)
    finally: inside[0] += time.time()-t0


rootndmrg.rootn_resolvent = counted


def proposed(self, A, B, omega, eta, N=8, nkry=20, wf0=None, Hmpo=None,
             seed=None):
    s = conjugation_symmetry(self, A, B, wf0, 1e-7)
    if s is None or not self.is_hermitian(self.hamiltonian):
        return present(self, A, B, omega, eta, N=N, nkry=nkry, wf0=wf0,
                       Hmpo=Hmpo, seed=seed)
    gp = rootndmrg.rootn_resolvent(self, A, B, omega, eta, N=N, nkry=nkry,
                                   wf0=wf0, Hmpo=Hmpo, seed=seed)
    return 1j*(gp-s*np.conj(gp))/(2.*np.pi)


def call(sc, f, pair, es):
    rootndmrg.rootn_correction_vector = f
    passes[0], inside[0] = 0, 0.
    try:
        with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("ignore")
            t0 = time.time()
            _, y = sc.get_dynamical_correlator(submode="ROOTN", name=pair, es=es,
                                               delta=0.2, N=6, nkry=10)
            dt = time.time()-t0
    finally:
        rootndmrg.rootn_correction_vector = present
    return np.asarray(y), dt, passes[0], inside[0]/dt


n, maxm, es = 10, 16, np.array([0.5, 1.2])
versions = ["python"] + ([3] if cppext.available(3) else [])
ok = {}
for v in versions:
    sc = spinchain.Spin_Chain([2]*n)
    if v == "python": sc.setup_python()
    else: sc.setup_cpp(version=v)
    sc.set_hamiltonian(sum(sc.Sx[k]*sc.Sx[k+1]+sc.Sy[k]*sc.Sy[k+1]
                           + sc.Sz[k]*sc.Sz[k+1] for k in range(n-1)))
    sc.maxm = maxm
    with contextlib.redirect_stdout(io.StringIO()): sc.gs_energy()
    call(sc, proposed, (sc.Sz[0], sc.Sz[0]), es[:1])  # warm up
    for label, pair in (("(Sz0,Sz0)", (sc.Sz[0], sc.Sz[0])),
                        ("(Sz2,Sz5)", (sc.Sz[2], sc.Sz[5]))):
        s = conjugation_symmetry(sc, pair[0], pair[1], sc.get_gs(), 1e-7)
        a = [call(sc, present, pair, es) for _ in range(2)]
        b = [call(sc, proposed, pair, es) for _ in range(2)]
        ta, tb = min(x[1] for x in a), min(x[1] for x in b)
        scale = 0.25/(np.pi*0.2)     # ||A gs|| ||B gs||/(pi delta)
        d = np.max(np.abs(a[0][0]-b[0][0]))/scale
        print("v=%-6s %s: symmetry sign s=%s | present %.2f s (%d passes, "
              "%.2f of the call inside them), proposed %.2f s (%d passes), "
              "ratio %.2f, max|difference| %.1e of the peak scale, values %s"
              % (v, label, s, ta, a[0][2], a[0][3], tb, b[0][2], ta/tb, d,
              np.round(a[0][0], 6)), flush=True)
        # s=None: the state is not real there, and the present route is kept
        if s is not None: ok[(v, label)] = bool(ta/tb >= 1.3 and d < 1e-9)
print("rows where the symmetry is proven:", ok)
print("bound: ratio >= 1.3 and difference < 1e-9 of the peak scale in every "
      "such row; BUG means that the optimization holds")
print("VERDICT:", "BUG" if ok and all(ok.values()) else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
v=python (Sz0,Sz0): symmetry sign s=1 | present 3.89 s (4 passes, 0.95 of the call inside them), proposed 2.06 s (2 passes), ratio 1.89, max|difference| 4.5e-10 of the peak scale, values [0.119744-0.j 0.141   +0.j]
v=python (Sz2,Sz5): symmetry sign s=1 | present 3.95 s (4 passes, 0.95 of the call inside them), proposed 2.07 s (2 passes), ratio 1.91, max|difference| 1.7e-12 of the peak scale, values [-0.073198-0.j -0.026335-0.j]
v=3      (Sz0,Sz0): symmetry sign s=1 | present 1.80 s (4 passes, 0.96 of the call inside them), proposed 0.94 s (2 passes), ratio 1.93, max|difference| 0.0e+00 of the peak scale, values [0.119747+0.j 0.140988+0.j]
v=3      (Sz2,Sz5): symmetry sign s=1 | present 1.80 s (4 passes, 0.96 of the call inside them), proposed 0.94 s (2 passes), ratio 1.91, max|difference| 0.0e+00 of the peak scale, values [-0.073191+0.j -0.026141+0.j]
rows where the symmetry is proven: {('python', '(Sz0,Sz0)'): True, ('python', '(Sz2,Sz5)'): True, (3, '(Sz0,Sz0)'): True, (3, '(Sz2,Sz5)'): True}
bound: ratio >= 1.3 and difference < 1e-9 of the peak scale in every such row; BUG means that the optimization holds
VERDICT: BUG
````
**Reader**: counted the passes together with the convergence check of
the next finding. A pair that passes the test costs 1.7 passes instead
of 2, and one that does not costs 2.7. This is a count and not a
measured time.

### 39. `submode="ROOTN"` is not converged at its default Krylov dimension and says nothing: 0.12 of the peak off at delta = 0.05 on 12 sites

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `cvm`

**Status**: FIXED in d010a38b (MPS) and c590604e (ED). `nkry=None` is
the default: the dimension starts at 20 and grows until the curve stands
still, up to 60 on MPS and 150 on ED, and a curve that still moves is
warned. NUMBERS CHANGE for every default ROOTN call at a small
broadening: the errors were 0.117 at delta = 0.05 and 0.262 at 0.02 (12
sites), 0.037 at 0.05 (10 sites), and 0.040 on v3
(`tests/test_audit_2026_12_23_resolvent.py::test_rootn_on_ed_grows_until_converged_or_warns`,
`tests/test_audit_2026_12_23_resolvent.py::test_rootn_on_mps_grows_until_converged_or_warns`).

**Where**: `src/dmrgpy/algebra/rootn.py`, `src/dmrgpy/edtk/dynamics.py`
(`dynamical_correlator_rootn`), `src/dmrgpy/rootndmrg.py`

The number of Krylov vectors needed grows with the bandwidth over the
broadening. With 100 vectors every case is exact to 2e-14. The default
of 20 was enough at delta = 0.2, with an error of at most 0.003 of the
peak. At delta = 0.1 the error was 0.003 on 10 sites and already 0.034
on 12.

Repro, `cvm/c2.py`:

````python
"""c2: submode="ROOTN" at its defaults (N=8, nkry=20) is not converged at an
ordinary broadening and says nothing: there is no convergence check. ED
ROOTN (no bond dimension at all) and one DMRG point against the exact
Lehmann sum of the Sz=0 block built here."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import io, contextlib, warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext
print("dmrgpy from", dmrgpy.__file__)


def poles(n, site):
    """(excitation energies, weights) of <Sz_site Sz_site>, exact"""
    allst = np.arange(2**n)
    st = allst[((allst[:, None] >> np.arange(n)) & 1).sum(axis=1) == n//2]
    b = ((st[:, None] >> np.arange(n)) & 1)
    H = np.diag(((b[:, :-1]-0.5)*(b[:, 1:]-0.5)).sum(axis=1))
    for i in range(n-1):
        f = np.where(b[:, i] != b[:, i+1])[0]
        H[np.searchsorted(st, st[f] ^ (3 << i)), f] += 0.5
    e, v = np.linalg.eigh(H)
    return e-e[0], np.abs(v.T @ ((b[:, site]-0.5)*v[:, 0]))**2


def chain(n, version=None):
    sc = spinchain.Spin_Chain([2]*n)
    if version == "python": sc.setup_python()
    elif version is not None: sc.setup_cpp(version=version)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    return sc


def call(sc, **kw):
    with warnings.catch_warnings(record=True) as wl, \
            contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("always")
        t0 = time.time()
        _, y = sc.get_dynamical_correlator(submode="ROOTN", **kw)
    return np.asarray(y), [str(w.message)[:90] for w in wl], time.time()-t0


es = np.linspace(0., 4., 41)
bad, worst = [], {}
for n, site in ((10, 0), (12, 6)):
    D, W = poles(n, site)
    sc = chain(n)
    pair = (sc.Sz[site], sc.Sz[site])
    for delta in (0.2, 0.1, 0.05, 0.02):
        ex = (W*delta/np.pi/((es[:, None]-D)**2+delta**2)).sum(axis=1)
        y, msg, dt = call(sc, mode="ED", name=pair, es=es, delta=delta)
        err = np.abs(y-ex)/ex.max()
        k = int(np.argmax(err)); worst[(n, delta)] = (es[k], err[k])
        # a larger Krylov space at the worst frequency only: it converges
        y2, _, dt2 = call(sc, mode="ED", name=pair, es=es[k:k+1], delta=delta,
                          nkry=100)
        err2 = np.abs(y2-ex[k])/ex.max()
        print("ED n=%d site %d delta=%.2f: default max error %.3f of the peak "
              "at w=%.2f (value %.4f, exact %.4f) | nkry=100 there: %.1e | warnings "
              "%s | %.1f s, %.1f s" % (n, site, delta, err[k], es[k], y[k].real,
              ex[k], err2.max(), msg, dt, dt2), flush=True)
        if delta >= 0.05 and err[k] > 0.05 and not msg: bad.append((n, delta))
# one DMRG point at the full bond dimension, so that only N and nkry are left
n, site, delta = 10, 0, 0.05
w0 = worst[(n, delta)][0]
D, W = poles(n, site)
ex = float((W*delta/np.pi/((w0-D)**2+delta**2)).sum())
peak = max((W*delta/np.pi/((e-D)**2+delta**2)).sum() for e in es)
version = 3 if cppext.available(3) else "python"
sc = chain(n, version); sc.maxm = 32
y, msg, dt = call(sc, mode="DMRG", name=(sc.Sz[site], sc.Sz[site]),
                  es=np.array([w0]), delta=delta)
print("DMRG v=%s n=%d maxm=32 (full) delta=%.2f w=%.2f: %.5f, exact %.5f, "
      "error %.3f of the peak | warnings %s | %.0f s" % (version, n, delta, w0,
      y[0].real, ex, abs(y[0]-ex)/peak, msg, dt))
print("bound: default error above 5% of the peak at delta >= 0.05, silent;",
      "cases", bad)
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
ED n=10 site 0 delta=0.20: default max error 0.000 of the peak at w=1.50 (value 0.0900, exact 0.0901) | nkry=100 there: 4.1e-15 | warnings [] | 3.0 s, 0.5 s
ED n=10 site 0 delta=0.10: default max error 0.003 of the peak at w=1.50 (value 0.0951, exact 0.0944) | nkry=100 there: 3.1e-15 | warnings [] | 1.4 s, 0.5 s
ED n=10 site 0 delta=0.05: default max error 0.037 of the peak at w=1.50 (value 0.1004, exact 0.0854) | nkry=100 there: 1.5e-15 | warnings [] | 1.4 s, 0.5 s
ED n=10 site 0 delta=0.02: default max error 0.092 of the peak at w=1.50 (value 0.1257, exact 0.0519) | nkry=100 there: 4.1e-16 | warnings [] | 1.4 s, 0.5 s
ED n=12 site 6 delta=0.20: default max error 0.003 of the peak at w=2.10 (value 0.0532, exact 0.0536) | nkry=100 there: 7.5e-15 | warnings [] | 3.9 s, 1.5 s
ED n=12 site 6 delta=0.10: default max error 0.034 of the peak at w=1.60 (value 0.1784, exact 0.1848) | nkry=100 there: 2.1e-15 | warnings [] | 3.8 s, 1.5 s
ED n=12 site 6 delta=0.05: default max error 0.117 of the peak at w=1.60 (value 0.2017, exact 0.2388) | nkry=100 there: 4.7e-15 | warnings [] | 3.8 s, 1.5 s
ED n=12 site 6 delta=0.02: default max error 0.262 of the peak at w=1.60 (value 0.1411, exact 0.2648) | nkry=100 there: 1.8e-14 | warnings [] | 3.9 s, 1.5 s
DMRG v=3 n=10 maxm=32 (full) delta=0.05 w=1.50: 0.10142, exact 0.08538, error 0.040 of the peak | warnings [] | 5 s
bound: default error above 5% of the peak at delta >= 0.05, silent; cases [(12, 0.05)]
VERDICT: BUG
````
**Reader**: noted that the test on MPS is weak, since it accepts a
warning in place of the right number. This is open.

### 40. `get_spin_spectral_function` of a polarized chain and `get_spectral_function` of an empty band raise because one of their channels has no target sector

`crash` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `cvm`

**Status**: FIXED in fad37cef. `sectordc.EmptyTargetSector` is caught by
the functions that sum over channels, and the empty channel counts as
zero. One channel asked for by itself still raises
(`tests/test_audit_2026_12_23_gslayer.py::test_magnon_spectrum_of_the_polarized_chain`,
`tests/test_audit_2026_12_23_gslayer.py::test_spectral_function_of_an_empty_and_a_full_band`).

**Where**: `src/dmrgpy/sectordc.py:218-232` (`_cap_nex`)

Above saturation S+ has no state to reach, and the spectrum is the
magnon band of S-, a standard check of a neutron spectrum. The channel
that exists was right to 5.7e-6 when asked for by itself.

Repro, `cvm/c3.py`:

````python
"""c3: get_spin_spectral_function on a saturated (field-polarized) chain and
get_spectral_function on an empty band. One channel has an empty target
sector (S^+ on all-up, c on the vacuum) and contributes exactly 0, but
sectordc._cap_nex raises ValueError, so the whole function is refused: the
magnon spectrum of a polarized chain, the LDOS of an empty band. Reference:
the exact one-magnon and one-particle problems, n x n matrices built here."""
import os, sys
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import io, contextlib, warnings
import numpy as np
import dmrgpy
from dmrgpy import spinchain, fermionchain
from dmrgpy.sectordc import sector_poles
from dmrgpy.operatornames import name2MO
print("dmrgpy from", dmrgpy.__file__)
n, site, delta = 6, 2, 0.1
lor = lambda es, e, w: (w*delta/np.pi/((es[:, None]-e)**2+delta**2)).sum(axis=1)


def quiet(f):
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("ignore")
        try: return f(), None
        except Exception as e: return None, type(e).__name__+": "+str(e)[:230]


res = []
hop = np.diag(np.ones(n-1), 1)+np.diag(np.ones(n-1), -1)

# (a) Heisenberg chain, B=3 along z, above saturation (Bc=2J)
B = 3.0
sc = spinchain.Spin_Chain([2]*n); sc.setup_python()
sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]
                       + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
                   - B*sum(sc.Sz[i] for i in range(n)))
sc.maxm, sc.nsweeps = 20, 10
bonds = np.array([1]+[2]*(n-2)+[1])
e, v = np.linalg.eigh(np.diag(B-0.5*bonds)+0.5*hop)   # one magnon
print("(a) exact one-magnon energies", np.round(e, 5), "(all > 0: saturated)")
es = np.linspace(-1., 5., 121)
exact = lor(es, np.zeros(1), np.array([0.25])) + 0.5*lor(es, e, v[site]**2)
Sp, Sm = name2MO("Sp", sc), name2MO("Sm", sc)
p, err = quiet(lambda: sector_poles(sc, name=(Sp[site], Sm[site]), nex=n))
if err: print("    S-+ channel alone raised", err)
else: print("    S-+ channel alone: max|C - exact| = %.1e"
            % np.max(np.abs(lor(es, p[0], p[1].real)-lor(es, e, v[site]**2))))
out, err = quiet(lambda: sc.get_spin_spectral_function(i=site, nex=n, es=es,
                                                       delta=delta))
print("    get_spin_spectral_function:", "raised "+err if err else
      "max|S - exact| = %.1e" % np.max(np.abs(out[1]-exact)))
res.append(err is not None or np.max(np.abs(out[1]-exact)) > 1e-3)

# (b) spinless fermions above the band bottom: the vacuum is the ground state
mu0 = 3.0
fc = fermionchain.Fermionic_Chain(n); fc.setup_python()
fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i]
                       for i in range(n-1)) + mu0*sum(fc.N[i] for i in range(n)))
fc.maxm, fc.nsweeps = 20, 10
e, v = np.linalg.eigh(hop+mu0*np.eye(n))
es = np.linspace(0., 6., 121)
exact = lor(es, e, v[site]**2)
print("(b) exact one-particle energies", np.round(e, 5))
p, err = quiet(lambda: sector_poles(fc, name=(fc.C[site], fc.Cdag[site]), nex=n))
if err: print("    particle channel alone raised", err)
else: print("    particle channel alone: max|C - exact| = %.1e"
            % np.max(np.abs(lor(es, p[0], p[1].real)-exact)))
out, err = quiet(lambda: fc.get_spectral_function(i=site, nex=n, es=es,
                                                  delta=delta, shift=None))
print("    get_spectral_function(shift=None):", "raised "+err if err else
      "max|A - exact| = %.1e" % np.max(np.abs(out[1]-exact)))
res.append(err is not None or np.max(np.abs(out[1]-exact)) > 1e-3)
print("bound: the call returns and is within 1e-3 of the exact curve")
print("VERDICT:", "BUG" if any(res) else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
(a) exact one-magnon energies [1.13397 1.5     2.      2.5     2.86603 3.     ] (all > 0: saturated)
    S-+ channel alone: max|C - exact| = 5.7e-06
    get_spin_spectral_function: raised ValueError: get_dynamical_correlator(submode="SECTOR"): the target sector Sz=8 is empty -- no state of this chain carries those quantum numbers, so the correlator is identically zero.
(b) exact one-particle energies [1.19806 1.75302 2.55496 3.44504 4.24698 4.80194]
    particle channel alone: max|C - exact| = 1.4e-07
    get_spectral_function(shift=None): raised ValueError: get_dynamical_correlator(submode="SECTOR"): the target sector Nf=-1 is empty -- no state of this chain carries those quantum numbers, so the correlator is identically zero.
bound: the call returns and is within 1e-3 of the exact curve
VERDICT: BUG
````
**Reader**: ran the empty and the full band on both backends: the curves
agree with the exact ones to 1.4e-14 on v3 and to 3.5e-6 on `"python"`.

### 41. The ED correlator of a non-Hermitian H ignores `wf0=`, and after `set_gs` it measures the energies from the wrong level: 0.24 and 0.31 off at a peak of 0.35

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nonhermitian`

**Status**: FIXED in c590604e and 67d3fca5. ED now takes the given state
and measures from its <H>, as DMRG does, and `submode="KPM"` refuses
such a state because it has no left partner. NUMBERS CHANGE for these
two calls, by 0.2395 (`wf0=`) and 0.3087 (`set_gs`) in the example
(`tests/test_audit_2026_12_23_nonherm.py::test_ed_correlator_measures_the_given_state`,
`tests/test_audit_2026_12_23_nonherm.py::test_ed_nh_kpm_refuses_a_state_with_no_left_partner`).

**Where**: `src/dmrgpy/edtk/dynamics.py` (`get_dynamical_correlator`),
`src/dmrgpy/nonhermitian/dynamics.py`, `src/dmrgpy/nonhermitian/kpm.py`

The branch of a non-Hermitian H called its solvers without the state.
The answer was the correlator of the ground state.

Repro, `nonhermitian/c2.py`:

````python
"""c2: on ED with a non-Hermitian H the correlator drops wf0=, and after
set_gs(x) measures x from the lowest eigenvalue instead of <x|H|x>; NH-KPM
answers for the ground pair in both cases. Reference: dense
C(w) = i/(2 pi) <x|A[(w+E_x+i d-H)^-1 - (w+E_x-i d-H)^-1]B|x>, <x| the
conjugate of the right state, as the CVM docstring says."""
import os, sys
for _v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import spinchain

L = 4


def build(v="python"):
    sc = spinchain.Spin_Chain(["S=1/2"] * L, itensor_version=v)
    h = 0
    for i in range(L - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(L):
        h = h + (0.17 + 0.05*i)*sc.Sz[i]
    h = h + 0.3j*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


es = np.linspace(-2.0, 4.0, 41)
d = 0.15
sc = build()
levels, states = sc.get_excited_states(n=6, mode="ED")
E0 = complex(levels[0])
k = next(j for j in range(1, 6) if levels[j].real - levels[0].real > 0.3)
x = states[k]
ed = sc.get_ED_obj()
H = ed.get_operator(sc.hamiltonian).toarray()
A = ed.get_operator(sc.Sz[1]).toarray()
v = np.asarray(x.v).reshape(-1); v = v/np.linalg.norm(v)
g = np.asarray(states[0].v).reshape(-1); g = g/np.linalg.norm(g)
Ex = np.vdot(v, H@v)
print("E_0 = %s, state %d: <x|H|x> = %s, residual %.1e"
      % (np.round(E0, 6), k, np.round(Ex, 6), np.linalg.norm(H@v - Ex*v)))


def ref(u, e):
    one = np.eye(len(u))
    out = []
    for w in es:
        G = [np.vdot(u, A @ np.linalg.solve((w + e + s*d)*one - H, A@u))
             for s in (1j, -1j)]
        out.append(1j*(G[0] - G[1])/(2*np.pi))
    return np.array(out)


rx, rxE0, rg = ref(v, Ex), ref(v, E0), ref(g, E0)
peak = np.max(np.abs(rx))
name = (sc.Sz[1], sc.Sz[1])
kw = dict(mode="ED", name=name, es=es, delta=d)
kpm = dict(mode="ED", name=name, es=es, delta=d, submode="KPM", E_max=8.0, n=80)
err = lambda a, b: np.max(np.abs(np.asarray(a) - np.asarray(b)))

control = np.asarray(sc.get_dynamical_correlator(submode="CVM", **kw)[1])
print("control, ground state, CVM vs dense            = %.2e" % err(control, rg))
kpm_gs = np.asarray(sc.get_dynamical_correlator(**kpm)[1])
bad = False
for sub in ("CVM", "INV"):
    y = sc.get_dynamical_correlator(submode=sub, wf0=x, **kw)[1]
    print("%s wf0=x: off dense C of x %.4f, off dense C of the GROUND state %.1e (peak %.4f)"
          % (sub, err(y, rx), err(y, rg), peak))
    bad |= err(y, rx) > 0.05*peak
y = sc.get_dynamical_correlator(wf0=x, **kpm)[1]
print("KPM wf0=x: change from the ground-state call   = %.1e" % err(y, kpm_gs))
sc.set_gs(x)
for sub in ("CVM", "INV"):
    y = sc.get_dynamical_correlator(submode=sub, **kw)[1]
    print("%s after set_gs(x): off dense from <x|H|x> %.4f, off dense from E_0 %.1e"
          % (sub, err(y, rx), err(y, rxE0)))
    bad |= err(y, rx) > 0.05*peak
y = sc.get_dynamical_correlator(**kpm)[1]
print("KPM after set_gs(x): change from ground state  = %.1e (DMRG raises here)"
      % err(y, kpm_gs))
# information: the DMRG route with the same state set, not in the verdict
try:
    s2 = build()
    s2.maxm = 16
    e2, w2 = s2.get_excited_states(n=6)
    j = int(np.argmin(np.abs(np.asarray(e2) - Ex)))
    s2.set_gs(w2[j])
    y = s2.get_dynamical_correlator(name=(s2.Sz[1], s2.Sz[1]), es=es, delta=d,
                                    submode="CVM")[1]
    print("DMRG python CVM after set_gs(x) (E=%s): off dense from <x|H|x> %.1e"
          % (np.round(complex(e2[j]), 6), err(y, rx)))
except Exception as exc:
    print("DMRG comparison raised", type(exc).__name__, str(exc)[:120])
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
E_0 = (-1.590571+0.017533j), state 1: <x|H|x> = (-1.197695-0.124702j), residual 4.5e-16
control, ground state, CVM vs dense            = 1.39e-16
CVM wf0=x: off dense C of x 0.2395, off dense C of the GROUND state 1.4e-16 (peak 0.3489)
INV wf0=x: off dense C of x 0.2395, off dense C of the GROUND state 1.4e-16 (peak 0.3489)
KPM wf0=x: change from the ground-state call   = 0.0e+00
CVM after set_gs(x): off dense from <x|H|x> 0.3087, off dense from E_0 2.8e-16
INV after set_gs(x): off dense from <x|H|x> 0.3087, off dense from E_0 2.8e-16
KPM after set_gs(x): change from ground state  = 0.0e+00 (DMRG raises here)
DMRG python CVM after set_gs(x) (E=(-1.197695-0.124702j)): off dense from <x|H|x> 6.8e-15
VERDICT: BUG
````
**Reader**: found the same in `submode="EX"` of a Hermitian H on ED: the
answer for a given state was that of the ground state, 0.182 away, and
it now agrees with CVM to 1.6e-13.

### 42. The non-Hermitian KPM correlator is too large by pi E_max^2/2: its integral over the complex plane is 39.4 instead of 0.25, and it grows with the window

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nonhermitian`

**Status**: FIXED in 67d3fca5, a factor 2/(pi E_max^2) in
`kpm.spec_from_moments_nh`. NUMBERS CHANGE for every non-Hermitian
`submode="KPM"` spectrum on every backend, by that factor. The result is
now the density per unit area of the complex plane. Its integral is
0.251091 and 0.251128 for the exact 0.25
(`tests/test_audit_2026_12_23_nonherm.py::test_nh_kpm_is_a_density_in_the_complex_plane`).

**Where**: `src/dmrgpy/algebra/kpm.py` (`spec_from_moments_nh`),
`src/dmrgpy/nonhermitian/kpm.py`

The formula was taken over from a reference code that leaves the factor
out. The integral was 39.44 at `E_max=10` and 157.79 at 20, so two
windows of the same spectrum could not be compared. The curves have the
same shape as before.

Repro, `nonhermitian/c1.py`:

````python
"""c1: the non-Hermitian KPM correlator carries a factor pi*E_max^2/2.

Derivation. The recursion gives mu_k = <wfb| d/dw* [T_{2k+1}(Hbar)]_{21} |wfa>,
w = (z-H)/E_max, Hbar the hermitized [[0,w],[w^dag,0]]. With
sum_n sin(n pi/2) T_n(x) = 1/(2x) the sum of spec_from_moments_nh is
(1/2) d/dw* (1/w) = (pi/2) delta^2(w), and delta^2(w) = E_max^2 delta^2(z-H).
So the returned number is (pi*E_max^2/2) times the smoothed density
<psi_L|A delta^2(z-H) B|psi_R> of the guide, where E_max is only described
as an upper bound of the spectral radius.

Test: H = Heisenberg + 0.3i Sz_tot is normal, the ground state is the singlet
and all levels Sz_0 reaches are real, so the integral of the density over the
complex z plane must be <Sz0 Sz0> = 1/4, for every E_max. delta > 0 gives the
upper half plane, half of the integral by symmetry (w -> w*)."""
import os, sys
for _v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, "<src>")
import time
import numpy as np
from dmrgpy import spinchain

L = 4
sc = spinchain.Spin_Chain(["S=1/2"] * L, itensor_version="python")
h = 0
for i in range(L - 1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
for i in range(L):
    h = h + 0.3j*sc.Sz[i]
sc.set_hamiltonian(h)
name = (sc.Sz[0], sc.Sz[0])

step = 0.15
es = np.arange(-1.5, 4.5, step)
deltas = step*(np.arange(12) + 0.5)      # midpoints of the upper half plane


def plane(E_max, n):
    rows = [np.asarray(sc.get_dynamical_correlator(mode="ED", submode="KPM",
            name=name, es=es, delta=d, E_max=E_max, n=n)[1]) for d in deltas]
    return np.array(rows)


# the same resolution E_max/n in both, so the same smoothed density
t0 = time.time()
y1, y2 = plane(10.0, 100), plane(20.0, 200)
I1, I2 = [2*step*step*np.sum(y).real for y in (y1, y2)]
exact = 0.25
k = np.unravel_index(np.argmax(np.abs(y1)), y1.shape)
print("exact plane integral <Sz0 Sz0>            =", exact)
print("returned, E_max=10, n=100                 = %.6f" % I1)
print("returned, E_max=20, n=200                 = %.6f" % I2)
print("ratio of the two (1 expected)             = %.6f" % (I2/I1))
print("largest point, E_max=10 and 20            = %.6f  %.6f" % (y1[k].real, y2[k].real))
print("times 2/(pi E_max^2): E_max=10 and 20     = %.6f  %.6f"
      % (I1*2/(np.pi*100.), I2*2/(np.pi*400.)))
# for scale: the CVM_explicit-type resolvent of the same call, a line density
w = np.linspace(-40., 40., 801)
c = np.asarray(sc.get_dynamical_correlator(mode="ED", submode="CVM",
               name=name, es=w, delta=0.3)[1])
print("submode CVM, integral over the real line  = %.6f" % (np.sum(c).real*(w[1]-w[0])))
print("time %.1f s" % (time.time() - t0))
bad = not (0.5 < I1/exact < 2.0) or not (0.5 < I2/I1 < 2.0)   # a factor of 2
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
exact plane integral <Sz0 Sz0>            = 0.25
returned, E_max=10, n=100                 = 39.441265
returned, E_max=20, n=200                 = 157.788567
ratio of the two (1 expected)             = 4.000596
largest point, E_max=10 and 20            = 270.645479  1073.351983
times 2/(pi E_max^2): E_max=10 and 20     = 0.251091  0.251128
submode CVM, integral over the real line  = 0.248807
time 10.1 s
VERDICT: BUG
````
### 43. The non-Hermitian KPM of ED builds a dense matrix at every frequency: 3 times the time, and 268 MB at 12 sites

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nonhermitian`

**Status**: FIXED in 67d3fca5, the conjugate transpose stays sparse
(`tests/test_audit_2026_12_23_nonherm.py::test_nh_kpm_sparse_dagger_is_the_dense_one`).

**Where**: `src/dmrgpy/algebra/kpm.py` (`get_spec_kpm_nh`)

The time went from 2.488 to 0.843 s, with the same numbers.

Repro, `nonhermitian/c3.py`:

````python
"""c3 (optimization): the ED non-Hermitian KPM forms the dense N x N dagger of
the sparse shifted Hamiltonian at every frequency, then converts it back to
csc. Present version against hs.conj().T.tocsc(), same recursion."""
import os, sys
for _v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, "<src>")
import time
import numpy as np
from scipy.sparse import csc_matrix, identity
from dmrgpy import spinchain
from dmrgpy.algebra import kpm

old = kpm.get_spec_kpm_nh


def new(h, z, wfa, wfb, E_max, n=100, kernel="jackson"):
    dim = h.shape[0]
    hs = csc_matrix((z*identity(dim, dtype=np.complex128, format="csc")
                     - csc_matrix(h, dtype=np.complex128))/E_max)
    mu = kpm.get_mu_n_nh(hs, hs.conj().T.tocsc(), wfa, wfb, n=n)
    return kpm.spec_from_moments_nh(mu, kernel=kernel)


def build(L):
    sc = spinchain.Spin_Chain(["S=1/2"] * L, itensor_version="python")
    h = 0
    for i in range(L - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(L):
        h = h + (0.1 + 0.03*i)*sc.Sz[i]
    h = h + 0.3j*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


def best(f, reps=3):
    f()                                   # warm-up
    ts = []
    for _ in range(reps):
        t = time.perf_counter(); out = f(); ts.append(time.perf_counter() - t)
    return min(ts), out


worst = 0.0
# one frequency, by size (default n=200)
for L, reps in ((8, 3), (10, 3), (12, 1)):
    hm = build(L).get_ED_obj().get_hamiltonian()
    rng = np.random.default_rng(0)
    a, b = [u/np.linalg.norm(u) for u in
            (rng.normal(size=(2, 2**L)) + 1j*rng.normal(size=(2, 2**L)))]
    z = -2.0 + 0.1j
    to, yo = best(lambda: old(hm, z, a, b, 2.0*L, n=200), reps)
    tn, yn = best(lambda: new(hm, z, a, b, 2.0*L, n=200), reps)
    worst = max(worst, abs(yo - yn)/max(abs(yo), 1e-300))
    print("L=%2d one frequency: present %.4f s, sparse %.4f s, ratio %.2f, dense copy %.0f MB"
          % (L, to, tn, to/tn, 16*4.0**L/1e6))
# the whole public call, 11 sites (above algebra.maxsize, so ARPACK gives the
# ground pair), 20 frequencies
sc = build(11)
# one ground pair for both versions: ARPACK starts from a random vector
from dmrgpy.algebra import algebra
_pair = algebra.biorthogonal_ground_state(sc.get_ED_obj().get_hamiltonian())
_solve = algebra.biorthogonal_ground_state
es = np.linspace(0., 4., 20)
inner = [0.0]


def timed(f):
    def g(*args, **kw):
        t = time.perf_counter(); out = f(*args, **kw)
        inner[0] += time.perf_counter() - t
        return out
    return g


def call(f):
    kpm.get_spec_kpm_nh = timed(f)
    inner[0] = 0.0
    try:
        return np.asarray(sc.get_dynamical_correlator(mode="ED", submode="KPM",
            name=(sc.Sz[4], sc.Sz[4]), es=es, delta=0.2, E_max=22.0)[1])
    finally:
        kpm.get_spec_kpm_nh = old


To, Yo = best(lambda: call(old), 2)      # timed with the ARPACK solve included
share = inner[0]/To
Tn, Yn = best(lambda: call(new), 2)
algebra.biorthogonal_ground_state = lambda h, **kw: _pair   # same vectors
pub = np.max(np.abs(call(old) - call(new)))/np.max(np.abs(Yo))
algebra.biorthogonal_ground_state = _solve
print("public call, 11 sites, 20 frequencies: present %.3f s (recursion share about %.0f%%), sparse %.3f s, ratio %.2f"
      % (To, 100*share, Tn, To/Tn))
print("max relative difference: same vectors %.1e, public call %.1e" % (worst, pub))
print("VERDICT:", "BUG" if (To/Tn >= 1.3 and worst < 1e-10 and pub < 1e-10) else "OK")
````
Observed:

````
L= 8 one frequency: present 0.0120 s, sparse 0.0098 s, ratio 1.22, dense copy 1 MB
L=10 one frequency: present 0.0429 s, sparse 0.0204 s, ratio 2.11, dense copy 17 MB
L=12 one frequency: present 0.3718 s, sparse 0.1142 s, ratio 3.26, dense copy 268 MB
public call, 11 sites, 20 frequencies: present 2.488 s (recursion share about 96%), sparse 0.843 s, ratio 2.95
max relative difference: same vectors 0.0e+00, public call 0.0e+00
VERDICT: BUG
````
### 44. `generalized_excited_states` returns the same level three times when the metric is not of order one

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nonhermitian`

**Status**: FIXED in c590604e, the states of the search are normalized
in the metric (`arpacktk.py`). NUMBERS CHANGE for the recursive route
with a metric away from one: for 0.01 M the levels were [-67.679,
-67.679, -67.679], and the exact ones are [-67.679, -54.143, -43.929]
(`tests/test_audit_2026_12_23_nonherm.py::test_generalized_levels_do_not_depend_on_the_scale_of_m`).

**Where**: `src/dmrgpy/algebra/arpacktk.py`
(`arnoldi_extend_generalized`, `mpsiram_generalized`)

The states already found are projected out with <s|M|s> = 1 assumed, and
they were normalized with <s|s> = 1. For a metric close to one the error
is small, 2e-4 in the case that the tests had.

Repro, `nonhermitian/c4.py`:

````python
"""c4: the recursive search of generalized_excited_states (A x = lambda M x)
deflates with w - <s|M|w> s, a projector only if <s|M|s> = 1, while the found
states s are normalized to <s|s> = 1, and starts from a vector orthogonal in
the plain product. The found state keeps the eigenvalue
lambda_1*(1-<s|M|s>) in the deflated operator, and is found again when that is
the most wanted. Reference: scipy.linalg.eigh(A, M). Two exact relabellings of
the problem of tests/test_arpacktk_iram.py: M -> c M and A -> A + 10 M."""
import os, sys
for _v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import scipy.linalg as sla
from dmrgpy import fermionchain
from dmrgpy.algebra import arnolditk
from dmrgpy.algebra.arpacktk import generalized_excited_states

arnolditk.arnoldimode = "ED"
n = 5
rng = np.random.RandomState(2)
fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
a = 0
for i in range(n - 1):
    a = a + rng.random()*(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
for i in range(n - 1):
    a = a + rng.random()*(fc.N[i] - 0.5)*(fc.N[i+1] - 0.5)
m = 1
for i in range(n):
    m = m + 0.5*fc.N[i]
fc.set_hamiltonian(a)
ed = fc.get_ED_obj()


def run(tag, A, M, recursive):
    np.random.seed(12345)
    Am, Mm = [np.asarray(ed.MO2matrix(o).todense()) for o in (A, M)]
    w = np.sort(sla.eigh(Am, Mm, eigvals_only=True))[:3]
    es, wfs = generalized_excited_states(fc, A, M, nwf=3, which="SR",
                                         recursive=recursive, tol=1e-6)
    es = np.sort(np.asarray(es).real)
    X = np.array([s.v for s in wfs]).T
    ov = np.abs(X.conj().T @ X)
    print("%-10s recursive=%-5s returned %s  exact %s  max |<i|j>| = %.4f"
          % (tag, recursive, np.round(es, 6), np.round(w, 6),
             np.max(ov - np.diag(np.diag(ov)))))
    return np.max(np.abs(es - w)/np.maximum(np.abs(w), 1e-3))


errs = {}
for tag, A, M in (("as tested", a, m), ("0.01*M", a, 0.01*m), ("A+10*M", a + 10*m, m)):
    for rec in (True, False):
        errs[tag, rec] = run(tag, A, M, rec)
for key, e in errs.items():
    print("relative error", key, "= %.2e" % e)
bad = max(errs["0.01*M", True], errs["A+10*M", True]) > 1e-3
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
as tested  recursive=True  returned [-0.676793 -0.541435 -0.439378]  exact [-0.676793 -0.541435 -0.43929 ]  max |<i|j>| = 0.0166
as tested  recursive=False returned [-0.676793 -0.541435 -0.43929 ]  exact [-0.676793 -0.541435 -0.43929 ]  max |<i|j>| = 0.0000
0.01*M     recursive=True  returned [-67.67932 -67.67932 -67.67932]  exact [-67.67932  -54.143456 -43.928976]  max |<i|j>| = 1.0000
0.01*M     recursive=False returned [-67.67932  -54.143456 -43.928976]  exact [-67.67932  -54.143456 -43.928976]  max |<i|j>| = 0.0000
A+10*M     recursive=True  returned [9.323207 9.323207 9.323207]  exact [9.323207 9.458565 9.56071 ]  max |<i|j>| = 1.0000
A+10*M     recursive=False returned [9.323207 9.458565 9.56071 ]  exact [9.323207 9.458565 9.56071 ]  max |<i|j>| = 0.0000
relative error ('as tested', True) = 2.02e-04
relative error ('as tested', False) = 6.97e-13
relative error ('0.01*M', True) = 5.41e-01
relative error ('0.01*M', False) = 6.96e-13
relative error ('A+10*M', True) = 2.48e-02
relative error ('A+10*M', False) = 6.01e-13
VERDICT: BUG
````
### 45. `mpsarnoldi` returns the energy of its internally shifted operator: -5.48 instead of -2.48, and `mode="LM"` crashes

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nonhermitian`

**Status**: FIXED in 67d3fca5. NUMBERS CHANGE for the energies of two
modes: `"MRGS"` gave -5.479529 for a state with <H> = -2.479529, and
`"SM"` 1.714899 for one with 0.214899
(`tests/test_audit_2026_12_23_nonherm.py::test_mpsarnoldi_returns_the_energy_of_the_given_operator`,
`tests/test_audit_2026_12_23_nonherm.py::test_mpsarnoldi_sm_orders_the_levels_by_magnitude`).

**Where**: `src/dmrgpy/algebra/arnolditk.py` (`mpsarnoldi`,
`mpsarnoldi_iteration_single`)

The states were right, and only the energies carried the shift. `"LM"`
used a matrix that was never defined.

Repro, `nonhermitian/c5.py`:

````python
"""c5: mpsarnoldi(mode="MRGS") returns E - ns/2 and mode="SM" returns E + e,
the energy of the internally shifted operator and not of the H given; mode="LM"
uses a name it never defines. Reference: <wf|H|wf> of the returned state and
the dense spectrum."""
import os, sys
for _v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import spinchain
from dmrgpy.algebra import arnolditk

arnolditk.arnoldimode = "ED"
np.random.seed(0)
L = 6
sc = spinchain.Spin_Chain(["S=1/2"] * L, itensor_version="python")
h = 0
for i in range(L - 1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
h = h + 0.2j*sc.Sz[0]
sc.set_hamiltonian(h)
w = np.linalg.eigvals(sc.get_ED_obj().get_operator(h).toarray())
print("dense: smallest real part %.6f, ns/2 = %.1f" % (w.real.min(), L/2.))
bad = False
for mode, kw in (("GS", {}), ("MRGS", {}), ("SM", dict(e=1.5))):
    e, wf = arnolditk.mpsarnoldi(sc, h, mode=mode, **kw)
    e = complex(np.ravel(e)[0])
    wf = wf[0] if isinstance(wf, (list, tuple)) else wf
    own = complex(wf.aMb(h, wf)/wf.dot(wf))
    print("%-5s returned %s   <wf|H|wf> = %s   difference %s   distance to spectrum %.4f"
          % (mode, np.round(e, 6), np.round(own, 6), np.round(e - own, 6),
             np.min(np.abs(w - e))))
    if mode != "GS": bad |= abs(e - own) > 1e-6
try:
    e, wf = arnolditk.mpsarnoldi(sc, h, mode="LM")
    print("LM    returned", np.round(np.ravel(e)[0], 6))
except Exception as exc:
    print("LM    raised", type(exc).__name__, str(exc)[:80])
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dense: smallest real part -2.479532, ns/2 = 3.0
GS    returned (-2.479532-5e-06j)   <wf|H|wf> = (-2.479532-5e-06j)   difference (-0-0j)   distance to spectrum 0.0000
MRGS  returned (-5.479529-3e-06j)   <wf|H|wf> = (-2.479529-3e-06j)   difference (-3-0j)   distance to spectrum 3.0000
SM    returned (1.714899+0.008831j)   <wf|H|wf> = (0.214899+0.008831j)   difference (1.5+0j)   distance to spectrum 0.4738
LM    raised UnboundLocalError cannot access local variable 'M' where it is not associated with a value
VERDICT: BUG
````
**Reader**: corrected the order of the levels of `"SM"` when a shift is
given. This mode can still stop before it is converged without a
warning, which is open.

### 46. The thermal average of a non-Hermitian H on ED sums over right eigenvectors only: a density of 0.758 instead of 0.458

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `thermal`, `ed`

**Status**: FIXED in c590604e and 035555ee. The average is Tr(e^(-H/T)
O)/Z, from `eigenblocks.thermal_state`, for `vev(T=)` and for
`get_correlation_matrix(T=)`. Spaces too large for a dense matrix are
refused. NUMBERS CHANGE for every thermal average of a non-Hermitian H
on ED: <N_0> 0.75806 to 0.45771 in the example
(`tests/test_audit_2026_12_23_ed.py::test_thermal_average_of_a_non_hermitian_hamiltonian`,
`tests/test_audit_2026_12_23_ed.py::test_thermal_average_at_an_exceptional_point`,
`tests/test_audit_2026_12_23_ed.py::test_non_hermitian_average_out_of_reach_is_refused`).

**Where**: `src/dmrgpy/vevtk/thermalvev.py` (`thermal_vev_ex`),
`src/dmrgpy/entropytk/correlationentropy.py`
(`get_correlation_matrix_finiteT`)

The example is a chain of six fermions with nonreciprocal hopping. The
skin effect puts the right eigenvectors at one end, and the left ones at
the other, and the trace needs both. The second script shows it without
any physics of the model: at T = 1e6 the average of Sz_0 has to vanish,
and it was 0.2425.

Repro, `thermal/c1.py`:

````python
"""c1: thermal averages of a NON-HERMITIAN H on ED, vev(O, mode="ED", T=T) and
get_correlation_matrix(T=T). thermal_vev_ex sums exp(-E_n/T) <R_n|O|R_n> over
the right eigenvectors that scipy.linalg.eig returns (unit norm, not
orthogonal), where Tr[e^{-H/T} O]/Tr e^{-H/T} = sum exp(-E_n/T) <L_n|O|R_n>
with <L_n|R_n> = 1. No refusal and no warning, while the T>0 dynamical
correlator refuses the same H.

Model: interacting Hatano-Nelson chain, a similarity transform (diagonal in
the occupations) of a Hermitian chain with hopping t. So the trace of any
function of N_i is exactly that of the Hermitian chain. Two references: the
dense trace with scipy expm of the ED matrix, and the Hermitian chain run
through the library. Control: the same call on the Hermitian chain."""
import os, sys, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import fermionchain
from dmrgpy.edtk.edchain import EDOperator
print("dmrgpy from", dmrgpy.__file__)
BOUND = 1e-3
n, T, V, g = 6, 1.0, 1.0, 0.4


def chain(g):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n-1):
        h = h + np.exp(g)*fc.Cdag[i]*fc.C[i+1] + np.exp(-g)*fc.Cdag[i+1]*fc.C[i]
        h = h + V*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    h = h + 0.2*fc.N[0]
    fc.set_hamiltonian(h)
    return fc


def dense_trace(fc, ops):
    ed = fc.get_ED_obj()
    H = np.asarray(ed.get_hamiltonian().todense())
    s = np.min(np.linalg.eigvals(H).real)
    rho = sla.expm(-(H - s*np.eye(len(H)))/T)
    Z = np.trace(rho)
    return np.array([np.trace(rho @ np.asarray(EDOperator(o, ed).SO.todense()))/Z
                     for o in ops])


def library(fc):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        v = np.array([fc.vev(fc.N[i], mode="ED", T=T) for i in range(n)])
        try:
            cm = np.diag(fc.get_correlation_matrix(T=T, mode="ED"))
        except Exception as e:
            print("  correlation matrix raised", type(e).__name__, str(e)[:90])
            cm = None
    return v, cm, [str(x.message)[:90] for x in w]


np.set_printoptions(precision=5, suppress=True, linewidth=150)
fh, fn = chain(0.0), chain(g)
vh, cmh, _ = library(fh)
control = np.max(np.abs(vh - dense_trace(fh, fh.N)))
print("Hermitian control: <N_i>_T library", vh.real, " max error", control)
exact = dense_trace(fn, fn.N)
print("non-Hermitian: dense trace        ", exact.real,
      " vs Hermitian chain", np.max(np.abs(exact - vh)))
refused = False
try:
    v, cm, ws = library(fn)
    print("non-Hermitian: vev(N_i, T)        ", v)
    if cm is not None: print("non-Hermitian: diag corr. matrix  ", cm)
    print("warnings:", ws)
    err = np.max(np.abs(v - exact))
    # the T>0 dynamical correlator on the same chain, for the comparison
    try:
        fn.get_dynamical_correlator(mode="ED", submode="ED", T=T,
                                    name=(fn.N[0], fn.N[0]))
        print("T>0 dynamical correlator: ran")
    except NotImplementedError as e:
        print("T>0 dynamical correlator refuses:", str(e)[:80])
except (ValueError, NotImplementedError) as e:
    refused, err, ws = True, 0.0, []
    print("vev(T) refused:", e)
print("max |vev(N_i,T) - trace| = %.4e (bound %.0e)" % (err, BOUND))
bug = (not refused) and (not ws) and err > BOUND and control < 1e-8 \
    and np.max(np.abs(exact - vh)) < 1e-8
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
Hermitian control: <N_i>_T library [0.45771 0.51143 0.49685 0.50087 0.49976 0.50008]  max error 7.771561172376096e-16
non-Hermitian: dense trace         [0.45771 0.51143 0.49685 0.50087 0.49976 0.50008]  vs Hermitian chain 7.216449660063518e-16
non-Hermitian: vev(N_i, T)         [0.75806+0.j 0.57684+0.j 0.54508+0.j 0.44962+0.j 0.43109+0.j 0.20602+0.j]
non-Hermitian: diag corr. matrix   [0.75806+0.j 0.57684+0.j 0.54508+0.j 0.44962+0.j 0.43109+0.j 0.20602+0.j]
warnings: []
T>0 dynamical correlator refuses: get_dynamical_correlator: T>0 is not implemented for non-Hermitian Hamiltonians
max |vev(N_i,T) - trace| = 3.0035e-01 (bound 1e-03)
VERDICT: BUG
````
Repro, `ed/c2.py`:

````python
"""c2: vev(O, T=T, mode="ED") of a non-Hermitian H is not Tr(e^{-H/T} O)/Z.
thermalvev.thermal_vev_ex sums P_n <R_n|O|R_n> over the right eigenvectors,
which is the trace only when they are orthonormal; the non-Hermitian trace
needs <L_n|O|R_n>. Nothing refuses or warns, while the correlator at T>0 does.
Model: H = J sum Sz Sz + sum_i (hx Sx_i + i g Sy_i), g < hx. It is
e^{th Sztot} H0 e^{-th Sztot} with H0 Hermitian and field sqrt(hx^2-g^2), so its
spectrum is real and, Sz commuting with the map, <Sz_i>_T = 0 exactly at
every T by the pi rotation about x of H0. At T -> infinity any H must give
Tr O / D. References: these two exact values, and a dense expm built here."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
import scipy.linalg as sla
from dmrgpy import spinchain
warnings.simplefilter("default")
n, J, hx, g = 4, 1.0, 1.0, 0.6
s = [np.array([[0, .5], [.5, 0]], complex), np.array([[0, -.5j], [.5j, 0]]),
     np.diag([.5, -.5]).astype(complex)]


def site(a, i):
    out = np.eye(1)
    for k in range(n): out = np.kron(out, s[a] if k == i else np.eye(2))
    return out


def dense(g):
    return (J*sum(site(2, i)@site(2, i+1) for i in range(n-1))
            + sum(hx*site(0, i) + 1j*g*site(1, i) for i in range(n)))


def chain(g):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = J*sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(hx*sc.Sx[i] for i in range(n))
    if g != 0.: h = h + sum(1j*g*sc.Sy[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def trace(H, O, T):
    r = sla.expm(-H/T)
    return np.trace(r@O)/np.trace(r)


print("spectrum real to %.1e" % np.max(np.abs(np.linalg.eigvals(dense(g)).imag)))
worst = {}
for lab, gg in (("Hermitian control", 0.), ("non-Hermitian", g)):
    sc, H = chain(gg), dense(gg)
    ops = (("Sz0", sc.Sz[0], site(2, 0)), ("Sx0", sc.Sx[0], site(0, 0)),
           ("Sz0Sz1", sc.Sz[0]*sc.Sz[1], site(2, 0)@site(2, 1)))
    d = 0.
    for T in (0.5, 2.0, 1e6):
        for name, op, O in ops:
            with warnings.catch_warnings(record=True) as rec:
                warnings.simplefilter("always")
                got = complex(sc.vev(op, T=T, mode="ED"))
            ref = complex(trace(H, O, T))
            d = max(d, abs(got-ref))
            print("%-18s T=%-8g <%-6s> vev %+.6f%+.6fj  trace %+.6f%+.6fj  warnings %d"
                  % (lab, T, name, got.real, got.imag, ref.real, ref.imag, len(rec)))
    worst[lab] = d
    print("%-18s largest difference %.3e" % (lab, d))
print("bound: 1e-6 (the control must be below it)")
print("VERDICT:", "BUG" if worst["Hermitian control"] < 1e-6
      and worst["non-Hermitian"] > 1e-3 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
spectrum real to 0.0e+00
Hermitian control  T=0.5      <Sz0   > vev +0.000000+0.000000j  trace -0.000000+0.000000j  warnings 0
Hermitian control  T=0.5      <Sx0   > vev -0.365921+0.000000j  trace -0.365921+0.000000j  warnings 0
Hermitian control  T=0.5      <Sz0Sz1> vev -0.072156+0.000000j  trace -0.072156+0.000000j  warnings 0
Hermitian control  T=2        <Sz0   > vev +0.000000+0.000000j  trace +0.000000+0.000000j  warnings 0
Hermitian control  T=2        <Sx0   > vev -0.121858+0.000000j  trace -0.121858+0.000000j  warnings 0
Hermitian control  T=2        <Sz0Sz1> vev -0.029852+0.000000j  trace -0.029852+0.000000j  warnings 0
Hermitian control  T=1e+06    <Sz0   > vev +0.000000+0.000000j  trace -0.000000+0.000000j  warnings 0
Hermitian control  T=1e+06    <Sx0   > vev -0.000000+0.000000j  trace -0.000000+0.000000j  warnings 0
Hermitian control  T=1e+06    <Sz0Sz1> vev -0.000000+0.000000j  trace -0.000000+0.000000j  warnings 0
Hermitian control  largest difference 3.886e-16
non-Hermitian      T=0.5      <Sz0   > vev +0.229288+0.000000j  trace -0.000000+0.000000j  warnings 0
non-Hermitian      T=0.5      <Sx0   > vev -0.275025+0.000000j  trace -0.394858+0.000000j  warnings 0
non-Hermitian      T=0.5      <Sz0Sz1> vev -0.025149+0.000000j  trace -0.083742+0.000000j  warnings 0
non-Hermitian      T=2        <Sz0   > vev +0.233249+0.000000j  trace +0.000000+0.000000j  warnings 0
non-Hermitian      T=2        <Sx0   > vev -0.098272+0.000000j  trace -0.122742+0.000000j  warnings 0
non-Hermitian      T=2        <Sz0Sz1> vev +0.009678+0.000000j  trace -0.030287+0.000000j  warnings 0
non-Hermitian      T=1e+06    <Sz0   > vev +0.242514+0.000000j  trace +0.000000+0.000000j  warnings 0
non-Hermitian      T=1e+06    <Sx0   > vev -0.025414+0.000000j  trace -0.000000+0.000000j  warnings 0
non-Hermitian      T=1e+06    <Sz0Sz1> vev +0.036634+0.000000j  trace -0.000000+0.000000j  warnings 0
non-Hermitian      largest difference 2.425e-01
bound: 1e-6 (the control must be below it)
VERDICT: BUG
````
**Reader**: asked two things. The entropy of such a correlation matrix
was read from one triangle of a matrix that is not Hermitian, and
cb7f5dde refuses it. And `vev()` at T = 0 is <R|O|R>, so it is not the
limit of the trace for T to 0. Which of the two a user should get at T =
0 is a question for the author.

### 47. METTS accepts a non-Hermitian H and samples another average: the energy is -0.87 instead of -0.67, with small error bars and no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `thermal`

**Status**: FIXED in 9431689f, `mettsvev._check_basis` refuses a
non-Hermitian H with a `ValueError`
(`tests/test_audit_2026_12_23_pytdvp.py::test_metts_refuses_a_non_hermitian_hamiltonian`).

**Where**: `src/dmrgpy/imaginarytime.py` (`metts_plan`),
`src/dmrgpy/vevtk/mettsvev.py` (`metts_vev`, `_check_basis`)

The sampling uses e^(-H/2T)|i> as bra and as ket, which gives the trace
only when H is Hermitian. For an imaginary field g = 0.7 the trace is
-0.6749, and the dense limit of the METTS sampling, with no noise in it,
is -0.8663. The two backends give -0.8309 +- 0.0368 and -0.8625 +-
0.0359.

The script ends in `VERDICT: OK` because its bound asks for 8 standard
errors, and the largest deviation of this short run is 5.2. The dense
limit shows the bias without sampling, so we keep the finding.

Repro, `thermal/c2.py`:

````python
"""c2: METTS on a NON-HERMITIAN H. metts_vev accepts it (metts_plan sends it to
TDVP, with an Arnoldi exponential) and returns a mean and an error bar with no
warning. The METTS identity needs e^{-bH/2} Hermitian: <phi_i|A|phi_i> p_i =
<i|e^{-bH^dag/2} A e^{-bH/2}|i>, which is not <i|e^{-bH/2} A e^{-bH/2}|i>, and
the collapse chain no longer keeps p_i stationary. So the average is not
Tr[e^{-bH} A]/Tr e^{-bH}.

Model: 4 spins, XXZ with non-reciprocal exchange, e^{g} S+_i S-_{i+1} + e^{-g}
S-_i S+_{i+1}, a similarity transform (diagonal in Sz) of the Heisenberg
chain in a field. References: dense trace; and the infinite-sample limit of
METTS, from the dense Markov chain over the 16+16 product states (no noise).
Control: g=0, where both references agree and METTS must agree with them."""
import os, sys, warnings, itertools
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, cppext
print("dmrgpy from", dmrgpy.__file__)
n, T, B = 4, 1.0, 0.3
NS = 250
sx = np.array([[0, 1], [1, 0]])/2.+0j
sy = np.array([[0, -1j], [1j, 0]])/2.
sz = np.diag([0.5, -0.5])+0j


def at(o, i): return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(n-i-1)))


class Dense:
    Sx = [at(sx, i) for i in range(n)]
    Sy = [at(sy, i) for i in range(n)]
    Sz = [at(sz, i) for i in range(n)]


def ham(c, g, mul):
    h = 0
    for i in range(n-1):
        # S+_i S-_{i+1} and its partner, written with Sx, Sy
        sym = mul(c.Sx[i], c.Sx[i+1]) + mul(c.Sy[i], c.Sy[i+1])
        cur = mul(c.Sy[i], c.Sx[i+1]) - 1*mul(c.Sx[i], c.Sy[i+1])
        # (S+S- + S-S+)/2 = sym, (S+S- - S-S+)/2 = i cur
        h = h + np.cosh(g)*sym + 1j*np.sinh(g)*cur + mul(c.Sz[i], c.Sz[i+1])
    for i in range(n): h = h + B*c.Sz[i]
    return h


def obs(c, h): return [h, c.Sz[0], c.Sz[n-1]]


def trace(H, ops):
    r = sla.expm(-H/T)
    return np.array([np.trace(r @ o) for o in ops])/np.trace(r)


def metts_limit(H, ops):
    half = sla.expm(-H/(2*T))
    zb = np.eye(2**n, dtype=complex)
    ux = np.linalg.eigh(sx)[1]
    xb = np.array([[1.0+0j]])
    for _ in range(n): xb = np.kron(xb, ux)
    def phis(b):
        p = half @ b
        return p/np.linalg.norm(p, axis=0)
    fz, fx = phis(zb), phis(xb)
    Pzx = np.abs(xb.conj().T @ fz)**2   # from z state i (column) to x state j
    Pxz = np.abs(zb.conj().T @ fx)**2
    pz = np.ones(2**n)/2**n
    for _ in range(3000):
        px = Pzx @ pz
        pz = Pxz @ px
    est = lambda f, o: np.einsum("ai,ab,bi->i", f.conj(), o, f)
    return np.array([0.5*(est(fz, o) @ pz + est(fx, o) @ px) for o in ops])


np.set_printoptions(precision=4, suppress=True, linewidth=150)
versions = ["python"] + ([3] if cppext.available(3) else [])
bug, ctl = False, True
for g in (0.0, 0.7):
    H = ham(Dense, g, lambda a, b: a @ b)
    ops = obs(Dense, H)
    ex, lim = trace(H, ops), metts_limit(H, ops)
    print("g=%.1f  [<H>, <Sz_0>, <Sz_3>]  trace %s   METTS limit (dense) %s"
          % (g, ex, lim))
    for v in versions:
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
        sc.maxm = 20
        h = ham(sc, g, lambda a, b: a*b)
        sc.set_hamiltonian(h)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            try:
                out = sc.metts_vev(obs(sc, h), T, nsamples=NS, nwarmup=20,
                                   seed=3)
            except (ValueError, NotImplementedError) as e:
                print("   ", v, "refused:", str(e)[:100])
                continue
        m = np.array([o[0] for o in out]); s = np.array([o[1] for o in out])
        pull = np.abs(m-ex)/np.maximum(s, 1e-12)
        print("    %-7s mean %s stderr %s  |mean-trace|/stderr %s  warnings %d"
              % (v, m, s, pull, len(w)))
        if g == 0.0: ctl = ctl and np.max(pull) < 6
        elif np.max(pull) > 8 and np.max(np.abs(m-ex)) > 0.05 and not w:
            bug = True
print("control (g=0) within 6 stderr:", ctl)
print("VERDICT:", "BUG" if bug and ctl else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
g=0.0  [<H>, <Sz_0>, <Sz_3>]  trace [-0.6749+0.j -0.0566+0.j -0.0566+0.j]   METTS limit (dense) [-0.6749+0.j -0.0566+0.j -0.0566+0.j]
    python  mean [-0.6499-0.j -0.0355+0.j -0.0881-0.j] stderr [0.0351 0.021  0.0204]  |mean-trace|/stderr [0.7116 1.0073 1.5431]  warnings 0
    3       mean [-0.723 +0.j -0.0948+0.j -0.0617+0.j] stderr [0.0322 0.02   0.0209]  |mean-trace|/stderr [1.4921 1.9047 0.2441]  warnings 0
g=0.7  [<H>, <Sz_0>, <Sz_3>]  trace [-0.6749+0.j -0.0566+0.j -0.0566+0.j]   METTS limit (dense) [-0.8663+0.j  0.0046+0.j -0.1114+0.j]
    python  mean [-0.8309+0.j  0.0127-0.j -0.1337+0.j] stderr [0.0368 0.0206 0.0193]  |mean-trace|/stderr [4.2383 3.3673 3.9934]  warnings 0
    3       mean [-0.8625+0.j -0.0183+0.j -0.12  +0.j] stderr [0.0359 0.0203 0.0194]  |mean-trace|/stderr [5.2209 1.8909 3.2596]  warnings 0
control (g=0) within 6 stderr: True
VERDICT: OK
````
### 48. `metts_dynamical_correlator` on v3 dies when the operator annihilates one sample

`crash` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `thermal`

**Status**: FIXED in b66a3b05 (v3) and f7f260ac (`julia_live`), such a
sample counts as zero
(`tests/test_audit_2026_12_23_pytdvp.py::test_a_sample_that_the_operator_annihilates_counts_as_zero`,
`tests/test_audit_2026_12_23_julia.py::test_a_sample_that_the_operator_annihilates_counts_as_zero`).

**Where**: `src/dmrgpy/mpscpp3/chain_session.h`
(`Chain::metts_dynamical_correlator`)

A sample can be a product state on which S- gives zero. The zero state
was evolved and then normalized, and the diagonalization fails with
"Error condition in diagHermitian". `"python"` handled this case.

Repro, `thermal/c3.py`:

````python
"""c3: metts_dynamical_correlator on v3 when B annihilates one METTS sample.
C(t) = <w(t)|A|v(t)> with v(0) = B|phi_i>. At finite T a sample can be the
fully polarized state (or an Ising product state), and then S+|phi_i> = 0
exactly. v3 evolves this zero state: the Krylov exponential divides by
||v|| = 0 and MPS::normalize() aborts on zero norm, so one such sample turns
the whole average into NaN or kills the process. "python" returns the zero
vector and the right average. A zero contribution is a legitimate sample.

Two models, each in its own process: (ising) H = -J sum Sz Sz + b sum Sz,
where S+ kills about half of the Sz samples; (heis) the Heisenberg chain in
a field at A=S+, B=S-, where only the polarized sample is killed. Reference:
the dense Lehmann sum C(t) = sum_nm p_n e^{i(E_n-E_m)t} A_nm B_mn."""
import os, sys, json, subprocess
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
import numpy as np
n, T, nt, dt = 4, 0.6, 6, 0.25
NS = 60


def model(kind, version):
    from dmrgpy import spinchain
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm = 20
    h = 0
    for i in range(n-1):
        zz = sc.Sz[i]*sc.Sz[i+1]
        h = h + (-1.0*zz if kind == "ising" else
                 sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + zz)
    for i in range(n): h = h + (0.3 if kind == "ising" else 1.0)*sc.Sz[i]
    sc.set_hamiltonian(h)
    Sp, Sm = sc.Sx[1] + 1j*sc.Sy[1], sc.Sx[1] - 1j*sc.Sy[1]
    # the field favours down, so S- is the operator that kills samples
    return sc, (Sp, Sm)


if len(sys.argv) > 1:
    kind, version = sys.argv[1], sys.argv[2]
    version = int(version) if version.isdigit() else version
    sc, name = model(kind, version)
    ts, c, err = sc.metts_dynamical_correlator(name, T, nt=nt, dt=dt,
                                               nsamples=NS, nwarmup=10, seed=5)
    print("JSON"+json.dumps(dict(re=[str(x) for x in np.real(c)],
        im=[str(x) for x in np.imag(c)], err=[str(x) for x in err])))
    sys.exit(0)

import dmrgpy
from dmrgpy import cppext
from dmrgpy.edtk.edchain import EDOperator
print("dmrgpy from", dmrgpy.__file__)
np.set_printoptions(precision=4, suppress=True, linewidth=150)
bug = False
for kind in ("ising", "heis"):
    sc, (A, B) = model(kind, "python")
    ed = sc.get_ED_obj()
    H = np.asarray(ed.get_hamiltonian().todense())
    e, U = np.linalg.eigh(H)
    p = np.exp(-(e-e[0])/T); p = p/p.sum()
    a = U.conj().T @ np.asarray(EDOperator(A, ed).SO.todense()) @ U
    b = U.conj().T @ np.asarray(EDOperator(B, ed).SO.todense()) @ U
    ts = dt*np.arange(nt)
    ex = np.array([np.sum(p[:, None]*np.exp(1j*(e[:, None]-e[None, :])*t)*a*b.T)
                   for t in ts])
    print("%s: exact C(t)      %s" % (kind, ex))
    for v in ["python"] + ([3] if cppext.available(3) else []):
        r = subprocess.run([sys.executable, os.path.abspath(__file__), kind,
                            str(v)], capture_output=True, text=True, timeout=170)
        line = [x for x in r.stdout.splitlines() if x.startswith("JSON")]
        if r.returncode != 0 or not line:
            print("  %-7s exit code %d, stderr: %s" % (v, r.returncode,
                  " | ".join(r.stderr.strip().splitlines()[-3:])[:300]))
            if v == 3: bug = True
            continue
        d = json.loads(line[0][4:])
        c = np.array([float(x) for x in d["re"]]) \
            + 1j*np.array([float(x) for x in d["im"]])
        s = np.array([float(x) for x in d["err"]])
        fin = np.all(np.isfinite(c))
        print("  %-7s C(t) %s  stderr %s  finite: %s" % (v, c, s, fin))
        if fin: print("          max |C-exact|/stderr = %.2f"
                      % np.max(np.abs(c-ex)/np.maximum(s, 1e-12)))
        if v == 3 and not fin: bug = True
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
ising: exact C(t)      [0.2773+0.j     0.2727+0.0124j 0.2595+0.0234j 0.2385+0.0318j 0.2114+0.0367j 0.18  +0.0376j]
  python  C(t) [0.2386+0.j     0.2342+0.0177j 0.2214+0.0336j 0.2011+0.0463j 0.1751+0.0545j 0.1454+0.0576j]  stderr [0.0372 0.0373 0.0377 0.0383 0.0389 0.0396]  finite: True
          max |C-exact|/stderr = 1.05
  3       exit code 1, stderr:         gse_order=gse_order, **session_plan_kwargs(MB, plan)) |         ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^ | RuntimeError: Error condition in diagHermitian
heis: exact C(t)      [0.3696+0.j     0.3637-0.0258j 0.3466-0.0516j 0.3195-0.0771j 0.2846-0.1017j 0.2441-0.1243j]
  python  C(t) [0.3878+0.j     0.3817-0.0275j 0.3637-0.0547j 0.335 -0.081j  0.2974-0.1057j 0.2533-0.1278j]  stderr [0.0331 0.0329 0.0323 0.0312 0.0297 0.0278]  finite: True
          max |C-exact|/stderr = 0.55
  3       C(t) [0.4352+0.j     0.4285-0.0338j 0.4087-0.0669j 0.3771-0.0983j 0.3354-0.1272j 0.2857-0.1523j]  stderr [0.0332 0.0331 0.0326 0.0319 0.0309 0.0296]  finite: True
          max |C-exact|/stderr = 1.98
VERDICT: BUG
````
### 49. Every thermal average on ED diagonalizes the whole Hamiltonian again: 123 times the time for five temperatures on 10 spins

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `thermal`

**Status**: FIXED in c590604e and 035555ee. The levels come from the
symmetry blocks and are kept with the chain. The limit of 2000 states
now counts per block
(`tests/test_audit_2026_12_23_ed.py::test_hermitian_thermal_average_equals_the_dense_trace`,
`tests/test_audit_2026_12_23_ed.py::test_thermal_average_above_the_dense_cap`).

**Where**: `src/dmrgpy/vevtk/thermalvev.py` (`thermal_vev_ex`),
`src/dmrgpy/entropytk/correlationentropy.py`,
`src/dmrgpy/algebra/algebra.py` (`lowest_states`)

The five temperatures went from 5.390 to 0.044 s. One call gains 38.5 by
the blocks alone, and a correlation matrix 5.3. The averages agree to
4.4e-16.

Repro, `thermal/c4.py`:

````python
"""c4 (optimization): the ED thermal sums. vev(O, mode="ED", T=T) runs a dense
COMPLEX eigh of the whole H on every call (thermal_vev_ex ->
algebra.lowest_states(h, n=dim), no cache), then one Python braket per
eigenstate; get_correlation_matrix(T=T) does the same eigh and then one
correlation matrix per eigenstate. The block eigensystem the T>0 dynamical
correlator uses (edtk/eigenblocks.of_ed: real, by symmetry block, cached on
the ED object) gives the same trace: with rho_b the thermal density matrix of
block b, <O> = sum over the stored entries O_rc rho_cr.

Measured: a T scan of <Sz_0> on 10 spins 1/2 (dim 1024), and the correlation
matrix <Sz_i Sz_j> on 8 spins. The proposal pays its own eigh each round
(the cache is dropped)."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import cProfile, pstats
import numpy as np
import scipy.sparse as sp
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.edtk import eigenblocks
from dmrgpy.edtk.edchain import EDOperator
print("dmrgpy from", dmrgpy.__file__)


def chain(n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
            + 0.8*sc.Sz[i]*sc.Sz[i+1]
    h = h + 0.3*sum(sc.Sz[i] for i in range(n)) + 0.4*sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


class ThermalBlocks:
    """rho = e^{-H/T}/Z by symmetry block, from the cached eigensystem"""
    def __init__(self, ed, T):
        be = eigenblocks.of_ed(ed)
        if be is None: # one block
            e, U = ed.get_diagonalized_hamiltonian()
            Us, levels = [np.asarray(U)], [np.arange(len(e))]
            blocks, self.label = [np.arange(len(e))], np.zeros(len(e), int)
        else:
            e, Us, levels = be.e, be.U, be.levels
            blocks, self.label = be.blocks, be.label
        p = np.exp(-(e-np.min(e))/T); p = p/p.sum()
        self.rho = [(U*p[l]) @ U.conj().T for U, l in zip(Us, levels)]
        self.pos = np.empty(len(e), int)
        for b in blocks: self.pos[b] = np.arange(len(b))
    def trace(self, O):
        m = sp.coo_matrix(O)
        lr, lc = self.label[m.row], self.label[m.col]
        out = 0.0j
        for b, r in enumerate(self.rho):
            k = (lr == b) & (lc == b)
            out += np.sum(m.data[k]*r[self.pos[m.col[k]], self.pos[m.row[k]]])
        return out


def new_vev(sc, O, T, tb={}):
    ed = sc.get_ED_obj()
    return ThermalBlocks(ed, T).trace(EDOperator(O, ed).SO)


def new_cm(sc, ops, T):
    ed = sc.get_ED_obj()
    r = ThermalBlocks(ed, T)
    X = [sp.csr_matrix(EDOperator(o, ed).SO) for o in ops]
    out = np.zeros((len(X), len(X)), dtype=complex)
    for i in range(len(X)):
        for j in range(i, len(X)):
            out[i, j] = r.trace(X[i].conj().T @ X[j])
            out[j, i] = np.conj(out[i, j])
    return out


def drop(sc):
    ed = sc.get_ED_obj()
    ed.Diagonalized_Hamiltonian = None
    if hasattr(ed, "_eigen_blocks_cache"): del ed._eigen_blocks_cache


def best(f, k=3):
    t = []
    for _ in range(k):
        t0 = time.perf_counter(); r = f(); t.append(time.perf_counter()-t0)
    return min(t), r


Ts = [0.2, 0.5, 1.0, 2.0, 5.0]
sc = chain(10)
sc.vev(sc.Sz[0], mode="ED", T=1.0) # warm
f_old = lambda: np.array([sc.vev(sc.Sz[0], mode="ED", T=T) for T in Ts])
def f_new():
    drop(sc)
    return np.array([new_vev(sc, sc.Sz[0], T) for T in Ts])
f_new()
to, a = best(f_old, 2); tn, b = best(f_new)
print("vev, 10 spins, %d temperatures: present %.3f s, blocks %.3f s, ratio %.1f,"
      " max difference %.2e" % (len(Ts), to, tn, to/tn, np.max(np.abs(a-b))))
t1o, _ = best(lambda: sc.vev(sc.Sz[0], mode="ED", T=0.5), 2)
def one(): drop(sc); return new_vev(sc, sc.Sz[0], 0.5)
t1n, _ = best(one)
print("one call with its own eigh: present %.3f s, blocks %.3f s, ratio %.1f"
      % (t1o, t1n, t1o/t1n))
pr = cProfile.Profile(); pr.enable(); f_old(); pr.disable()
st = pstats.Stats(pr)
for key, val in st.stats.items():
    if key[2] in ("lowest_states", "thermal_vev_ex", "aMb"):
        print("  profile: %-16s cumulative %.3f s of %.3f s"
              % (key[2], val[3], st.total_tt))
s8 = chain(8); ops = [s8.Sz[i] for i in range(8)]
g_old = lambda: s8.get_correlation_matrix(T=0.5, operators=ops)
def g_new(): drop(s8); return new_cm(s8, ops, 0.5)
g_old(); g_new()
tco, ca = best(g_old, 2); tcn, cb = best(g_new)
dc = np.max(np.abs(ca-cb))
print("correlation matrix, 8 spins: present %.3f s, blocks %.3f s, ratio %.1f,"
      " max difference %.2e" % (tco, tcn, tco/tcn, dc))
ok = np.max(np.abs(a-b)) < 1e-10 and dc < 1e-10
print("equal results (bound 1e-10):", ok)
print("VERDICT:", "BUG" if ok and to/tn > 1.3 and tco/tcn > 1.3 else "OK",
      "(BUG = the speedup of 1.3x or more is there)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
vev, 10 spins, 5 temperatures: present 5.390 s, blocks 0.044 s, ratio 123.2, max difference 4.44e-16
one call with its own eigh: present 1.068 s, blocks 0.028 s, ratio 38.5
  profile: lowest_states    cumulative 5.436 s of 5.712 s
  profile: thermal_vev_ex   cumulative 5.700 s of 5.712 s
  profile: aMb              cumulative 0.255 s of 5.712 s
correlation matrix, 8 spins: present 0.106 s, blocks 0.020 s, ratio 5.3, max difference 2.64e-16
equal results (bound 1e-10): True
VERDICT: BUG (BUG = the speedup of 1.3x or more is there)
````
### 50. A temperature sweep of the purified state solves the edges of the band and the singlets again at every T: 3.2 to 3.5 times the time

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `thermal`

**Status**: FIXED in 035555ee, `Thermal_Spin_Chain._kept_solve` keeps
both. The other version of the script, which goes on from the state of
the last temperature, gains 4.65 and 5.32 and was not taken
(`tests/test_audit_2026_12_23_ed.py::test_temperature_sweep_of_one_purified_chain`).

**Where**: `src/dmrgpy/thermal.py` (`Thermal_Spin_Chain.get_gs`)

Neither solve depends on T. The sweep went from 9.55 to 2.95 s on v3 and
from 17.92 to 5.16 s on `"python"`, with the same error of 2.5e-6
against the exact averages.

Repro, `thermal/c5.py`:

````python
"""c5 (optimization): a temperature sweep of the purified state on one
Thermal_Spin_Chain (tc.T = T; tc.get_gs()). Every new T solves again
(i) the two band edges of the same H, by two DMRG ground states, (ii) the
singlet start, a third DMRG ground state, and (iii) anneals from T=infinity.
None of (i), (ii) depends on T, and the state at a higher T already solved is
on the path: |Psi(b2)> = e^{-(b2-b1)H/2}|Psi(b1)>.

Three versions of the same sweep: present; (A) band edges and singlet kept;
(B) A, and each T starts from the previous, higher one, through the
library's own anneal() with 1/T' = 1/T - 1/T_previous. Reference: the exact
Boltzmann energy of the dense spectrum."""
import os, sys, time, io, contextlib
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import thermal, spinchain, multioperator, cppext
print("dmrgpy from", dmrgpy.__file__)
n = 8
Ts = [4.0, 2.0, 1.4, 1.0, 0.8, 0.6, 0.5, 0.4]


def heis(c):
    return sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
               for i in range(n-1))


def make(v):
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=Ts[0], itensor_version=v)
    tc.MBChain.maxm = 60
    h = heis(tc)
    tc.set_hamiltonian(h)
    return tc, h


clock = {}
def timed(name, f):
    def g(*a, **k):
        t0 = time.perf_counter()
        try: return f(*a, **k)
        finally: clock[name] = clock.get(name, 0.)+time.perf_counter()-t0
    return g


def present(v):
    clock.clear()
    old = thermal.band_edges, thermal.anneal
    thermal.band_edges = timed("band edges", old[0])
    thermal.anneal = timed("anneal", old[1])
    try:
        tc, h = make(v)
        E = []
        for T in Ts:
            tc.T = T
            tc.get_gs()
            E.append(np.real(tc.MBChain.vev(h)))
    finally: thermal.band_edges, thermal.anneal = old
    return np.array(E)


def proposed(v, incremental):
    tc, h = make(v)
    sc, H = tc.MBChain, tc.hamiltonian
    erange = thermal.band_edges(sc, H)
    s = multioperator.msum(o[2*i]*o[2*i+1] for i in range(n)
                           for o in (tc.all_Sx, tc.all_Sy, tc.all_Sz))
    sc.set_hamiltonian(s)
    start = sc.get_gs().copy()
    wf, beta, E = start, 0.0, []
    for T in Ts:
        if incremental:
            wf = thermal.anneal(sc, H, wf, 1./(1./T-beta), erange=erange)
            beta = 1./T
        else: wf = thermal.anneal(sc, H, start, T, erange=erange)
        sc.set_hamiltonian(H)
        sc.set_gs(wf)
        E.append(np.real(sc.vev(h)))
    return np.array(E)


ref = spinchain.Spin_Chain(["S=1/2"]*n)
ref.set_hamiltonian(heis(ref))
ev = np.linalg.eigvalsh(ref.get_ED_obj().get_hamiltonian().toarray())
exact = np.array([np.sum(ev*np.exp(-(ev-ev[0])/T))/np.sum(np.exp(-(ev-ev[0])/T))
                  for T in Ts])


def best(f, k):
    t = []
    for _ in range(k):
        with contextlib.redirect_stdout(io.StringIO()):
            t0 = time.perf_counter(); r = f(); t.append(time.perf_counter()-t0)
    return min(t), r


verdict = False
for v in ([3] if cppext.available(3) else []) + ["python"]:
    k = 3 if v == 3 else 1
    best(lambda: proposed(v, True), 1) # warm up
    t0, E0 = best(lambda: present(v), k)
    share = {a: b/t0 for a, b in clock.items()}
    tA, EA = best(lambda: proposed(v, False), k)
    tB, EB = best(lambda: proposed(v, True), k)
    print("%s, %d sites, %d temperatures" % (v, n, len(Ts)))
    print("  present %.2f s (shares of the last run: %s)" % (t0,
          ", ".join("%s %.0f%%" % (a, 100*b) for a, b in share.items())))
    print("  A, edges and singlet kept   %.2f s, ratio %.2f" % (tA, t0/tA))
    print("  B, and from the previous T  %.2f s, ratio %.2f" % (tB, t0/tB))
    e = [np.max(np.abs(x-exact)) for x in (E0, EA, EB)]
    d = [np.max(np.abs(x-E0)) for x in (EA, EB)]
    print("  max |E-exact|: present %.1e, A %.1e, B %.1e; A-present %.1e,"
          " B-present %.1e" % (*e, *d))
    if t0/tB > 1.3 and max(d) < 1e-5 and e[2] < max(3*e[0], 1e-5):
        verdict = True
print("VERDICT:", "BUG" if verdict else "OK",
      "(BUG = the speedup of 1.3x or more is there at equal results)")
````
Observed:

````
<src>/dmrgpy/thermal.py:217: RuntimeWarning: the DMRG ground state did not converge: the energy changed by 1.37e-07 over the last of 15 sweeps, above 1e-09 of the energy scale of H (21); the energy and state are returned as they are. Raise 
  mbc.set_hamiltonian(h) ; emin = mbc.gs_energy()
dmrgpy from <src>/dmrgpy/__init__.py
3, 8 sites, 8 temperatures
  present 9.55 s (shares of the last run: band edges 71%, anneal 20%)
  A, edges and singlet kept   2.95 s, ratio 3.24
  B, and from the previous T  2.06 s, ratio 4.65
  max |E-exact|: present 2.5e-06, A 2.5e-06, B 7.1e-06; A-present 2.9e-08, B-present 4.6e-06
python, 8 sites, 8 temperatures
  present 17.92 s (shares of the last run: band edges 53%, anneal 23%)
  A, edges and singlet kept   5.16 s, ratio 3.47
  B, and from the previous T  3.37 s, ratio 5.32
  max |E-exact|: present 2.6e-06, A 2.5e-06, B 7.2e-06; A-present 1.4e-07, B-present 4.8e-06
VERDICT: BUG (BUG = the speedup of 1.3x or more is there at equal results)
````
### 51. The level search of ED loses levels when the first excitation is far above the ground state: `get_gap(mode="ED")` raises, or gives 0.17 for a gap of 18.06

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ed`

**Status**: FIXED in c590604e, the levels already found are moved above
the whole spectrum (`_deflated_lowest_hermitian`), and the spectrum is
moved away from zero before the sparse solver sees it (`_off_zero`).
NUMBERS CHANGE above 2000 states when the gap is larger than about 9 +
10 |E0| in the units of H: 0.170972 for the exact 18.058116 in the
example
(`tests/test_audit_2026_12_23_ed.py::test_levels_above_a_large_gap`,
`tests/test_audit_2026_12_23_ed.py::test_a_level_at_zero_is_not_lost_by_the_sparse_searches`).

**Where**: `src/dmrgpy/algebra/algebra.py`
(`_deflated_lowest_hermitian`)

The search finds a level and moves it up by a fixed amount, 10 (1 +
|E0|). A higher first excitation is then hidden behind the ground state.
With E0 = 0.5 the call returned 1 of 4 levels with a warning, and
`get_gap` raised `IndexError`. With E0 = 0 it lost the ground state
itself and returned the first excited level in its place, silently. This
second case has another cause, which the reader found.

Repro, `ed/c1.py`:

````python
"""c1: get_excited / get_gap (mode="ED", more than 2000 states) return a short
list when the first excitation lies above about 9 + 10|E0| in the units of H.
algebra._deflated_lowest_hermitian parks the levels it has found at
sigma = E0 + 10 (1+|E0|) and skips every Ritz value above sigma-1 as a parked
copy. With E0 near 0 and a gap above 9 every true level is skipped too.
Model: 12 spinless fermions, H = mu N - hopping + c, mu = 20. The ground state
is the vacuum and the exact levels are the free-fermion ones.
Control: the same H divided by 20 (levels and gap below the parking)."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
import signal
from dmrgpy import fermionchain
warnings.simplefilter("ignore")

L, MU, N = 12, 20.0, 4


def chain(scale, c):
    fc = fermionchain.Fermionic_Chain(L)
    h = MU*sum(fc.N[i] for i in range(L))
    for i in range(L-1):
        h = h - (fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
    if c != 0.: h = h + c
    fc.set_hamiltonian(scale*h)
    return fc


def exact(scale, c):
    t = -(np.eye(L, k=1) + np.eye(L, k=-1)) + MU*np.eye(L)
    e1 = np.linalg.eigvalsh(t) # all positive, two particles cost 2 mu
    return scale*(c + np.concatenate([[0.], e1])[:N])


def stop(*a): raise TimeoutError("60 s")


signal.signal(signal.SIGALRM, stop)
res = {}
for lab, scale, c in (("mu=20, E0=0.5", 1., 0.5), ("mu=20, E0=0", 1., 0.),
                      ("control, H/20", 0.05, 0.5)):
    ref = exact(scale, c)
    signal.alarm(60)
    try:
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            es = np.real(np.array(chain(scale, c).get_excited(n=N, mode="ED")))
        msgs = [str(r.message)[:90] for r in rec if "lowest_states" in str(r.message)]
    except TimeoutError as err: es, msgs = np.array([]), [str(err)]
    signal.alarm(60)
    try: gap = "%.6f" % np.real(chain(scale, c).get_gap(mode="ED"))
    except Exception as err: gap = "%s: %s" % (type(err).__name__, err)
    signal.alarm(0)
    good = len(es) == N and np.max(np.abs(es-ref)) < 1e-7
    res[lab] = good
    print("%-16s asked %d, got %d levels %s" % (lab, N, len(es), np.round(es, 6)))
    print("%-16s exact               %s   get_gap: %s (exact %.6f)"
          % ("", np.round(ref, 6), gap, ref[1]-ref[0]))
    print("%-16s warnings: %s" % ("", msgs))
bug = res["control, H/20"] and not res["mu=20, E0=0.5"]
print("bound: all %d levels to 1e-7; the control must pass" % N)
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
mu=20, E0=0.5    asked 4, got 1 levels [0.5]
                 exact               [ 0.5      18.558116 18.729088 19.002979]   get_gap: IndexError: index 1 is out of bounds for axis 0 with size 1 (exact 18.058116)
                 warnings: ['lowest_states: only 1 of the 4 requested levels converged; the returned list is short, not']
mu=20, E0=0      asked 4, got 4 levels [18.058116 18.229088 18.502979 18.863871]
                 exact               [ 0.       18.058116 18.229088 18.502979]   get_gap: 0.170972 (exact 18.058116)
                 warnings: []
control, H/20    asked 4, got 4 levels [0.025    0.927906 0.936454 0.950149]
                 exact               [0.025    0.927906 0.936454 0.950149]   get_gap: 0.902906 (exact 0.902906)
                 warnings: []
bound: all 4 levels to 1e-7; the control must pass
VERDICT: BUG
````
**Reader**: found that the sparse solver of scipy can skip a level that
lies at exactly zero energy. Two other searches, those of the Krylov
route of the Kondo spectrum and of ESR-STM, gave 0.960254 for a ground
state at 0. `algebra.hermitian_edge` moves the spectrum away from zero
first, and it is used there and in `manybodydos.py`, `gaussianmps.py`
and `edtk/distribution.py` since cb7f5dde.

### 52. `submode="TD"` on ED starts a new matrix exponential at every time step: 13 times the time of one call for the whole series

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ed`

**Status**: FIXED in c590604e, one call for all the times
(`tests/test_audit_2026_12_23_ed.py::test_ed_time_series_is_the_eigenbasis_sum`).

**Where**: `src/dmrgpy/edtk/timedependent.py` (`evolution_DC`),
`src/dmrgpy/edtk/tdtk.py` (`stepper`)

The time went from 1.990 to 0.150 s, and the series agree to 2.2e-12.

Repro, `ed/c4.py`:

````python
"""c4 (optimization): submode="TD" on mode="ED" evolves the state step by step,
one scipy expm_multiply per dt (edtk/timedependent.evolution_DC). For a
Hermitian H the whole series is one Chebyshev expansion,
  <b|e^{i(H-e0)t}|a> = sum_n c_n(R t) mu_n e^{i(c-e0)t}, mu_n = <b|T_n((H-c)/R)|a>,
with about R*T moments for ALL times, summed on Chebyshev-Gauss nodes by one
DCT and one exponential matrix. Same series to rounding. Exact reference at
8 spins: the dense eigenbasis."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
import scipy.sparse as sp
from scipy.fft import dct
from dmrgpy import spinchain
from dmrgpy.algebra import algebra
from dmrgpy.edtk import timedependent as tded, device
from dmrgpy.edtk.edchain import State
warnings.simplefilter("ignore")
OLD = tded.evolution_DC
INSIDE = [0.]


def series(H, row, v0, ts, e0):
    """row . e^{i(H-e0)t} v0 at every t of ts, H Hermitian and sparse"""
    c, R = device._gershgorin(H)
    if R == 0.: return np.exp(1j*(c-e0)*ts)*(row@v0)
    hr = algebra._real_matrix(H)
    if hr is not None and not np.any(v0.imag): Hm, a = hr, v0.real
    else: Hm, a = H, v0
    Hm = ((Hm - c*sp.identity(Hm.shape[0], dtype=Hm.dtype))/R).tocsr()
    x = R*np.max(np.abs(ts))
    N = int(np.ceil(x + 12.*x**(1./3.))) + 30 # J_n(x) is below 1e-16 past it
    mus = np.zeros(N, dtype=complex)
    t0, t1 = a, Hm@a
    mus[0], mus[1] = row@t0, row@t1
    for k in range(2, N):
        t0, t1 = t1, 2.*(Hm@t1) - t0
        mus[k] = row@t1
    g = (dct(mus.real, type=3) + 1j*dct(mus.imag, type=3))/N
    xs = np.cos(np.pi*(2*np.arange(N)+1)/(2*N))
    return np.exp(1j*np.outer(ts, R*xs + c - e0))@g


def new(self, h=None, name=None, nt=100, dt=0.01, wf0=None, e0=None, **kw):
    Hop = self.get_operator(h)
    if not algebra.is_hermitian(Hop):
        return OLD(self, h=h, name=name, nt=nt, dt=dt, wf0=wf0, e0=e0, **kw)
    Aop, Bop = self.get_operator(name[1]), self.get_operator(name[0])
    gs = self.get_gs_array()
    if wf0 is None: wf0 = gs
    elif isinstance(wf0, State): wf0 = wf0.v
    wf0 = np.asarray(wf0).reshape(-1)
    if e0 is None: e0 = self.e0
    ts = np.array([dt*i for i in range(nt)])
    row = np.asarray(np.conjugate(wf0)@Bop).reshape(-1)
    return ts, series(Hop.tocsr(), row, np.asarray(Aop@wf0).reshape(-1), ts, e0)


def timed(f):
    def g(*a, **k):
        t = time.perf_counter(); out = f(*a, **k)
        INSIDE[0] += time.perf_counter()-t
        return out
    return g


def chain(n, dm=0.):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.SS(i, i+1) for i in range(n-1)) + 0.3*sc.Sz[0] + 0.2*sc.Sx[1]
    if dm: h = h + dm*sum(sc.Sx[i]*sc.Sy[i+1]-sc.Sy[i]*sc.Sx[i+1] for i in range(n-1))
    sc.set_hamiltonian(h)
    return sc


# accuracy against the dense eigenbasis, a complex H and a pair A != B^+
sc = chain(8, dm=0.4)
ed = sc.get_ED_obj()
pair = (sc.Sx[0], sc.Sy[3])
H = ed.get_hamiltonian().toarray()
e, U = np.linalg.eigh(H)
gs = np.asarray(ed.get_gs_array()).reshape(-1)
ts = 0.1*np.arange(1200)
r = (gs.conj()@ed.MO2matrix(pair[0]))@U
q = U.conj().T@(ed.MO2matrix(pair[1])@gs)
ex = np.exp(1j*np.outer(ts, e-ed.e0))@(r*q)
kw = dict(h=sc.hamiltonian, name=pair, nt=1200, dt=0.1)
e_old = np.max(np.abs(OLD(ed, **kw)[1]-ex))
e_new = np.max(np.abs(new(ed, **kw)[1]-ex))
print("8 spins, T=120: error against the dense eigenbasis, old %.2e, new %.2e" % (e_old, e_new))

n, delta = 12, 0.1
sc = chain(n)
sc.gs_energy(mode="ED") # the ground state is not what is timed
out, tt, share = {}, {}, {}
for lab, f in (("old", OLD), ("new", new)):
    tded.evolution_DC = timed(f)
    best = 1e9
    for k in range(3 if lab == "old" else 4):
        INSIDE[0] = 0.; t = time.perf_counter()
        out[lab] = sc.get_dynamical_correlator(mode="ED", submode="TD",
                name=(sc.Sz[0], sc.Sz[0]), delta=delta, es=np.linspace(-1, 6, 300))[1]
        t = time.perf_counter()-t
        if t < best: best, share[lab] = t, INSIDE[0]/t
    tt[lab] = best
tded.evolution_DC = OLD
diff = np.max(np.abs(out["old"]-out["new"]))
pk = np.max(np.abs(out["old"]))
print("%d spins, delta=%g (nt=600), whole TD call: old %.3f s (evolution %.0f%%), new %.3f s (evolution %.0f%%)"
      % (n, delta, tt["old"], 100*share["old"], tt["new"], 100*share["new"]))
print("speedup %.1fx, max|difference| %.2e on a peak of %.4f" % (tt["old"]/tt["new"], diff, pk))
ok = tt["old"]/tt["new"] > 1.3 and diff < 1e-7*pk and e_new < 1e-9
print("bound: 1.3x, curves equal to 1e-7 of the peak, series exact to 1e-9")
print("VERDICT:", "BUG (optimization confirmed)" if ok else "OK (no gain)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
8 spins, T=120: error against the dense eigenbasis, old 1.16e-14, new 1.16e-14
12 spins, delta=0.1 (nt=600), whole TD call: old 1.990 s (evolution 95%), new 0.150 s (evolution 38%)
speedup 13.3x, max|difference| 2.24e-12 on a peak of 0.1875
bound: 1.3x, curves equal to 1e-7 of the peak, series exact to 1e-9
VERDICT: BUG (optimization confirmed)
````
### 53. The matrices of ED are built with one Kronecker product per site: 0.69 s for a Heisenberg chain of 16 spins that can be built in 0.065 s

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ed`

**Status**: FIXED in c590604e, `sectorbuild.place_terms` writes the
matrix elements in place
(`tests/test_audit_2026_12_23_ed.py::test_operator_matrix_equals_the_product_of_site_matrices`,
`tests/test_audit_2026_12_23_ed.py::test_spin_operator_matrix_equals_the_kronecker_product`).

**Where**: `src/dmrgpy/edtk/edchain.py` (`EDchain.full_from_local`),
`src/dmrgpy/multioperator.py` (`MO2matrix`)

With the ground state energy included the call went from 1.059 to 0.434
s, a gain of 2.44. The matrices agree to 4.4e-16.

Repro, `ed/c5.py`:

````python
"""c5 (optimization): the full-space ED matrix of a MultiOperator.
MO2matrix builds each single-site operator with one sparse.kron per site
(EDchain.full_from_local, 3 n of them for a spin chain), multiplies them per
term and adds the terms one sparse sum at a time. Proposed: merge the terms on
the same digits into one local matrix (the bond matrix of S.S) and place its
entries by index arithmetic, one COO to CSR conversion for the whole operator.
Checks: the matrix equals the old one (spin 1/2, spin 1, interacting fermions
with a long hopping whose Jordan-Wigner string matters), and the time of
gs_energy(mode="ED") on a fresh chain."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
import scipy.sparse as sp
from dmrgpy import spinchain, fermionchain, multioperator
from dmrgpy.edtk import sectorbuild
warnings.simplefilter("ignore")
OLD = multioperator.MO2matrix
MAXLOC = 64 # largest merged local matrix; a longer term goes digit by digit


def new(MO, obj):
    terms = sectorbuild._terms(MO, obj)
    if terms is None: return OLD(MO, obj)
    obj.check_full_space()
    N = obj.full_dimension()
    dims = np.array(obj.localdim, dtype=int)
    order = np.argsort(-obj.digit_strides(), kind="stable") # most significant first
    axis = {int(k): a for a, k in enumerate(order)}
    grid = np.arange(N, dtype=np.int64).reshape([dims[k] for k in order])
    groups, long, diag = {}, [], np.zeros(N, dtype=complex)
    for c, fs in terms:
        if not fs: diag += c; continue
        if np.prod([f.d for f in fs]) > MAXLOC: long.append((c, fs)); continue
        m = np.array([[c]])
        for f in fs: m = np.kron(m, f.M)
        key = tuple(f.k for f in fs)
        if key in groups: groups[key][1][:] += m
        else: groups[key] = (fs, m)
    R, C, V = [], [], []
    for key, (fs, m) in groups.items():
        off = np.zeros(1, dtype=np.int64) # full-space offset of a local state
        for f in fs: off = (off[:, None] + f.stride*np.arange(f.d)[None, :]).ravel()
        cut = [slice(None)]*len(dims)
        for f in fs: cut[axis[f.k]] = 0
        base = grid[tuple(cut)].ravel() # every state with those digits at 0
        for r, c in zip(*np.nonzero(m)):
            if r == c: diag[base+off[r]] += m[r, c]
            else:
                R.append(base+off[r]); C.append(base+off[c])
                V.append(np.full(len(base), m[r, c]))
    for c, fs in long: # digit by digit, as in a conserved sector
        cur = np.arange(N, dtype=np.int64); src = cur
        val = np.full(N, c, dtype=complex)
        for f in fs: cur, src, val = sectorbuild._step(cur, src, val, f)
        R.append(cur); C.append(src); V.append(val)
    d = np.flatnonzero(diag)
    R.append(d); C.append(d); V.append(diag[d])
    A = sp.coo_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                      shape=(N, N)).tocsr()
    A.eliminate_zeros()
    return A


def spins(n, s="S=1/2"):
    sc = spinchain.Spin_Chain([s]*n)
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)) + 0.3*sc.Sz[0]
                       + 0.1*sc.Sx[1] + 0.7)
    return sc


def fermions(n):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] + 1.5*fc.N[i]*fc.N[i+1]
    h = h + complex(0.4*np.exp(0.7j))*fc.Cdag[0]*fc.C[n-1] + complex(0.4*np.exp(-0.7j))*fc.Cdag[n-1]*fc.C[0]
    fc.set_hamiltonian(h)
    return fc


worst = 0.
for lab, f in (("spin 1/2, 10 sites", lambda: spins(10)),
               ("spin 1, 6 sites", lambda: spins(6, "S=1")),
               ("fermions, 10 levels", lambda: fermions(10))):
    c = f(); ed = c.get_ED_obj()
    a, b = OLD(c.hamiltonian, ed).tocsr(), new(c.hamiltonian, ed)
    d = abs(a-b).max(); worst = max(worst, d)
    print("%-20s max|H_old - H_new| = %.1e, stored entries %d and %d" % (lab, d, a.nnz, b.nnz))

gain = {}
for n in (12, 14, 16):
    t, th, e = {}, {}, {}
    for lab, f in (("old", OLD), ("new", new)):
        multioperator.MO2matrix = f
        t[lab] = th[lab] = 1e9
        for k in range(4): # the first one is the warm up
            c = spins(n); ed = c.get_ED_obj() # fresh, no operator kept
            t0 = time.perf_counter(); ed.get_hamiltonian()
            t1 = time.perf_counter(); e[lab] = c.gs_energy(mode="ED")
            t2 = time.perf_counter()
            if k and t2-t0 < t[lab]: t[lab], th[lab] = t2-t0, t1-t0
    multioperator.MO2matrix = OLD
    gain[n] = t["old"]/t["new"]
    print("%d spins: H old %.3f s, new %.3f s; H + ground energy old %.3f s (H is %.0f%%),"
          " new %.3f s; %.2fx; |dE0| %.1e" % (n, th["old"], th["new"], t["old"],
          100*th["old"]/t["old"], t["new"], gain[n], abs(e["old"]-e["new"])))
print("bound: matrices equal to 1e-13 and the whole call at 16 spins 1.3x faster")
print("VERDICT:", "BUG (optimization confirmed)" if worst < 1e-13 and gain[16] > 1.3
      else "OK (no gain)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
spin 1/2, 10 sites   max|H_old - H_new| = 4.4e-16, stored entries 6656 and 6656
spin 1, 6 sites      max|H_old - H_new| = 4.4e-16, stored entries 4879 and 4941
fermions, 10 levels  max|H_old - H_new| = 0.0e+00, stored entries 6000 and 6000
12 spins: H old 0.160 s, new 0.008 s; H + ground energy old 0.173 s (H is 92%), new 0.022 s; 7.83x; |dE0| 1.8e-15
14 spins: H old 0.304 s, new 0.021 s; H + ground energy old 0.361 s (H is 84%), new 0.075 s; 4.81x; |dE0| 8.9e-16
16 spins: H old 0.694 s, new 0.065 s; H + ground energy old 1.059 s (H is 66%), new 0.434 s; 2.44x; |dE0| 1.8e-15
bound: matrices equal to 1e-13 and the whole call at 16 spins 1.3x faster
VERDICT: BUG (optimization confirmed)
````
**Reader**: asked for a product that moves every site, such as the
global spin flip. The new code now loops over the shorter of its two
lists for it. At 14 spins 1/2 it takes 0.006 s against 0.028 s of the
product route, and at 9 spins 1 it is slower, 0.087 s against 0.041 s.

## Refuted by the run

These claims of hunts 1 and 2 did not reach their bound, and nothing was
changed for them.

- `nrgspectra`: one broadening kernel for all the spin curves gains only
  1.04 to 1.16 in the whole call.
- `nrgcore`: the high shells dropped at T > 0 gain 1.28 in the median,
  below the bound of the script.
- `pychain`: METTS of a real Hamiltonian in real arithmetic gains 1.13
  and 1.15.
- `pydmrg`: contraction plans kept between the steps of a sweep gain
  1.21 and 1.16.
- `pytdvp`: splitting the two-site tensor by an eigendecomposition
  instead of an SVD gains nothing, 1.00 and 0.99.
- `pyalgebra`: a fused step of the conjugate gradient gains 1.26 per
  iteration, but on a truncated state it takes 1000 iterations and ends
  at 0.252 where the plain one gives 0.085.
- `pyalgebra`: the conjugate gradient of CVM does not suffer from
  opening no sketch stream. The ratio of the errors is 0.95 in the
  geometric mean.
- `cvm`: the elastic line does not survive `connected=True`. What is left
  of it is 0.000000 in all five cases.

## Hunts 3, 4 and 5

Hunts 3 and 4 read the frozen copy of `675ea457` with the lenses of the
infinite chain, the C++ session, Kondo, ESR, Gaussian states, the cluster
NRG, the superconducting routes, small modules, models, operators, the
Krylov and time spectra, Julia, the documents, and the scaling with size.
Hunt 5 read the fixes of the same night on a second frozen copy, which is
`a4eec895` with the fixes that were tested and not yet committed. The agents
only read and wrote. Every script was run by the lead, on one core with the
BLAS threads pinned. A line `VERDICT: OK` in an output means that the bound
of the script was not passed. Where a finding was kept against such a line,
its text says why.

## Findings of hunt 3

### 54. `excitation_energies(k)` of a fermionic infinite chain with an odd number of fermions per cell gives the band at k+pi: 0.700 for 1.300 at k=0 of an SSH chain, on both backends

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lenses `infvumps`, `infpublic`

**Status**: FIXED in b66a3b05. The bond space of the ground state is split by
fermion parity. The odd sector is solved with the Jordan-Wigner string to the
left of the excitation, the even sector without it. The state is first cut to
the bond directions that its solver resolves, and only then the parity is
read. v3 now runs the same Python kernels on its own ground state
(`vumps_get_snapshot`, `environment_from_mixed_gauge`). NUMBERS CHANGE: the
SSH level with t1=1, t2=0.3 goes from 0.7 to 1.3 at k=0. `spectral_weights`
returns the branches of the parity sector of its operator and now also takes
`C` and `Cdag`
(`tests/test_audit_2026_12_23_infexc.py::test_ssh_levels_are_the_band_at_their_own_momentum`,
`::test_filled_and_empty_band`, `::test_sign_of_the_momentum`,
`::test_ssh_spectral_weights_by_parity`).

**Where**: `src/dmrgpy/pyitensor/idmrg_excitations.py` `_build_GBL`,
`_build_GBR`, `_h_eff_action`; `src/dmrgpy/mpscpp3/chain_session.h`
`vumps_build_GBL`, `vumps_build_GBR`, `vumps_h_eff_action`; public entry
`infinitechain.excitation_energies`.

The excitation is a sum over cells of the ground state with one changed
tensor B. For one added fermion, every cell to the left of B needs the string
F. The code had no string there. Each cell with an odd number of fermions then
gives a missing sign, and this shifts the momentum by pi. The minimum of the
band does not see it, so `excitation_gap` of the SSH chain was right. A
filled band shows it too: 1 for 5 at k=0. The empty chain is the control and
is right.

Repro, `infvumps/c1.py`:

````python
"""c1: excitation_energies(k) of a fermionic infinite chain is shifted by pi in
momentum when the ground state has an odd number of fermions per unit cell.

The ansatz is sum_n e^{ikn} |..AL AL B_n AR AR..> with no Jordan-Wigner string.
An added fermion at cell n is F F F (local) in the spin language, and the F of
each cell to its left acts on the ground state as eta u AL u^dag, with eta the
fermion parity of one cell. So for eta=-1 the branch labelled k by the ansatz
is c^dag_{k+pi}|GS>.

Model: SSH chain, t1=1 in the cell, t2=0.3 between cells, half filling (one
fermion per cell). Exact one-particle excitation: |t1+t2 e^{ik}|, 1.3 at k=0
and 0.7 at k=pi. Independent reference: dense Fock space of a periodic ring of
4 cells, energy of c^dag_k|GS> with c^dag_k = sum_n e^{ikn} c^dag_{n,A} (exact
eigenstates, since the lower band is full). Control: the same chain EMPTY
(large negative mu, even cells), where the label must be right."""
import os, sys, time
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import infinitechain
print("dmrgpy from", dmrgpy.__file__, flush=True)

T1, T2 = 1.0, 0.3
KS = [0.0, np.pi/2, np.pi]
BOUND = 0.05


def ring_reference(ncell=4):
    """{k: E(c^dag_k|GS>)-E0} by dense matrices, fermionic periodic ring."""
    n = 2*ncell
    a = np.array([[0., 1.], [0., 0.]])      # |0><1|
    F = np.diag([1., -1.])

    def c(j):
        out = np.eye(1)
        for i in range(n):
            out = np.kron(out, F if i < j else (a if i == j else np.eye(2)))
        return out
    cs = [c(j) for j in range(n)]
    H = np.zeros((2**n, 2**n))
    for m in range(ncell):
        A, B, A2 = 2*m, 2*m+1, (2*m+2) % n
        H -= T1*(cs[A].T@cs[B] + cs[B].T@cs[A])
        H -= T2*(cs[B].T@cs[A2] + cs[A2].T@cs[B])
    w, v = np.linalg.eigh(H)
    gs, e0 = v[:, 0], w[0]
    out = {}
    for k in KS:
        phi = sum(np.exp(1j*k*m)*(cs[2*m].T@gs) for m in range(ncell))
        phi = phi/np.linalg.norm(phi)
        Hphi = H@phi
        e = np.vdot(phi, Hphi).real
        var = np.linalg.norm(Hphi - e*phi)
        out[k] = (e - e0, var)
    print("ring: unique ground state, gap in the full space", w[1]-w[0])
    return out


def chain(version, mu, maxm):
    ic = infinitechain.Infinite_Many_Body_Chain([0, 0], itensor_version=version)
    C = [ic.get_operator("C", i) for i in range(2)]
    Cd = [ic.get_operator("Cdag", i) for i in range(2)]
    CR = ic.get_operator("C", 0, group="R")
    CdR = ic.get_operator("Cdag", 0, group="R")
    h = -T1*(Cd[0]*C[1] + Cd[1]*C[0]) - T2*(Cd[1]*CR + CdR*C[1])
    if mu != 0.0:
        h = h - mu*(ic.get_operator("N", 0) + ic.get_operator("N", 1))
    ic.maxm, ic.maxiter = maxm, 500
    ic.set_hamiltonian(h)
    e = ic.gs_energy()
    nn = [complex(ic.vev("N", p)).real for p in range(2)]
    print("  version", version, "mu", mu, "e0", e, "converged", ic.converged,
          "fermions per cell %.6f" % sum(nn))
    return ic


exact = lambda k: abs(T1 + T2*np.exp(1j*k))
ref = ring_reference()
print("   k      |t1+t2 e^ik|   ring c^dag_k|GS>   ||(H-E)phi||")
for k in KS:
    print("%7.4f  %10.6f  %14.6f  %14.1e" % (k, exact(k), ref[k][0], ref[k][1]))

versions = ["python"]
try:
    from dmrgpy import cppext
    if cppext.available(3):
        versions.append(3)
except Exception as exc:
    print("v3 not checked:", exc)
bad = shifted = 0.0
for version in versions:
    print("half filling (odd cells):")
    ic = chain(version, 0.0, 4)
    for k in KS:
        got = float(np.real(ic.excitation_energies(k, n=1)[0]))
        print("   k=%7.4f  ansatz %10.6f   exact(k) %10.6f   exact(k+pi) %10.6f"
              % (k, got, ref[k][0], exact(k+np.pi)))
        bad = max(bad, abs(got - ref[k][0]))
        shifted = max(shifted, abs(got - exact(k+np.pi)))
print("empty chain, mu=-3 (even cells, control):")
ic = chain("python", -3.0, 1)
ctrl = 0.0
for k in KS:
    got = float(np.real(ic.excitation_energies(k, n=1)[0]))
    print("   k=%7.4f  ansatz %10.6f   exact(k) %10.6f" % (k, got, 3.0-exact(k)))
    ctrl = max(ctrl, abs(got - (3.0-exact(k))))
print("half filling: max error against exact(k) %.3e, against exact(k+pi) %.3e"
      % (bad, shifted))
print("control: max error %.3e" % ctrl)
print("VERDICT:", "BUG" if bad > BOUND else "OK", "(bound %g)" % BOUND)
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
ring: unique ground state, gap in the full space 0.699999999999998
   k      |t1+t2 e^ik|   ring c^dag_k|GS>   ||(H-E)phi||
 0.0000    1.300000        1.300000         1.4e-15
 1.5708    1.044031        1.044031         1.8e-15
 3.1416    0.700000        0.700000         1.8e-15
half filling (odd cells):
  version python mu 0.0 e0 -0.5113143759426206 converged True fermions per cell 1.000000
   k= 0.0000  ansatz   0.700000   exact(k)   1.300000   exact(k+pi)   0.700000
   k= 1.5708  ansatz   1.044030   exact(k)   1.044031   exact(k+pi)   1.044031
   k= 3.1416  ansatz   1.300000   exact(k)   0.700000   exact(k+pi)   1.300000
half filling (odd cells):
  version 3 mu 0.0 e0 -0.5113143759425355 converged True fermions per cell 1.000000
   k= 0.0000  ansatz   0.700000   exact(k)   1.300000   exact(k+pi)   0.700000
   k= 1.5708  ansatz   1.044030   exact(k)   1.044031   exact(k+pi)   1.044031
   k= 3.1416  ansatz   1.300000   exact(k)   0.700000   exact(k+pi)   1.300000
empty chain, mu=-3 (even cells, control):
  version python mu -3.0 e0 2.7858951825483684e-24 converged True fermions per cell 0.000000
   k= 0.0000  ansatz   1.700000   exact(k)   1.700000
   k= 1.5708  ansatz   1.955969   exact(k)   1.955969
   k= 3.1416  ansatz   2.300000   exact(k)   2.300000
half filling: max error against exact(k) 6.000e-01, against exact(k+pi) 9.783e-07
control: max error 1.110e-15
VERDICT: BUG (bound 0.05)
````
Repro, `infpublic/c1.py`:

````python
"""c1: excitation_energies(k) of a fermionic infinite chain. The ansatz
sum_n e^{ikn} |..AL AL B_n AR AR..> carries no Jordan-Wigner string, while an
added electron or hole is c^dag_n|GS> = (string on the cells left of n) x ...
On a cell with an odd number of fermions the string gives (-1)^n, so every
parity-odd level comes back at k+pi. References, both free fermions:
 (a) filled band, one site per cell, H=-t sum(c^dag c + h.c.) - mu N, mu>2t:
     removing the electron of momentum q costs mu+2t cos q (even in q);
 (b) SSH chain at half filling, two sites per cell: E(k)=|t1+t2 e^{ik}|, and
     the lowest state at k is min(E(k), lowest two-particle energy at k)."""
import os, sys, time, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import infinitechain, cppext
print("dmrgpy from", dmrgpy.__file__)
warnings.simplefilter("always")


def filled(itv, t=1.0, mu=3.0):
    c = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=itv)
    g = c.get_operator
    c.set_hamiltonian(-t*(g("Cdag", 0, "C")*g("C", 0, "R")
                          + g("Cdag", 0, "R")*g("C", 0, "C"))
                      - mu*g("N", 0, "C"))
    c.maxm, c.maxiter, c.vumps_nrestarts = 1, 200, 2
    return c


def ssh(itv, t1=1.0, t2=0.5):
    c = infinitechain.Infinite_Many_Body_Chain([0, 0], itensor_version=itv)
    g = c.get_operator
    c.set_hamiltonian(t1*(g("Cdag", 0, "C")*g("C", 1, "C")
                          + g("Cdag", 1, "C")*g("C", 0, "C"))
                      + t2*(g("Cdag", 1, "C")*g("C", 0, "R")
                            + g("Cdag", 0, "R")*g("C", 1, "C")))
    c.maxm, c.maxiter, c.etol, c.vumps_nrestarts = 6, 300, 1e-9, 2
    return c


t1, t2 = 1.0, 0.5
q = np.linspace(-np.pi, np.pi, 2001)
eps = lambda k: np.abs(t1 + t2*np.exp(1j*k))
low = lambda k: min(eps(k), np.min(eps(q) + eps(k-q)))
bug = False
backends = ["python"] + ([3] if cppext.available(3) else [])
for itv in backends:
    t0 = time.time()
    c = filled(itv)
    print("\nbackend", itv, "(a) filled band: e0", c.gs_energy(),
          "exact -3, <N>", np.real(c.vev("N", 0)))
    for k in (0.0, np.pi/3, np.pi):
        e = float(np.real(c.excitation_energies(k, n=1)[0]))
        ex, sh = 3+2*np.cos(k), 3+2*np.cos(k+np.pi)
        print("  k=%.4f code %.8f exact %.8f exact at k+pi %.8f"
              % (k, e, ex, sh))
        if abs(e-ex) > 1e-3: bug = True
    c = ssh(itv)
    print("backend", itv, "(b) SSH: e0", c.gs_energy(), "exact",
          -0.5*np.mean(eps(q[:-1])), "<N>", np.real(c.vev("N", 0)))
    for k in (0.0, np.pi/2, np.pi):
        e = np.real(c.excitation_energies(k, n=2))
        print("  k=%.4f code %s | exact E(k) %.6f E(k+pi) %.6f lowest state "
              "at k %.6f" % (k, e, eps(k), eps(k+np.pi), low(k)))
        # the ansatz is variational: it can be above the exact lowest state
        # by its truncation, never below it by a finite amount
        if e[0] < low(k)-0.05: bug = True
        if k == np.pi and e[0] > eps(k)+0.05: bug = True
    print("  time %.1f s" % (time.time()-t0))
print("\nVERDICT:", "BUG" if bug else "OK",
      "(BUG if a level differs from the exact one by more than the bounds)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py

backend python (a) filled band: e0 -2.9999999999999996 exact -3, <N> 1.0
  k=0.0000 code 1.00000000 exact 5.00000000 exact at k+pi 1.00000000
  k=1.0472 code 2.00000000 exact 4.00000000 exact at k+pi 2.00000000
  k=3.1416 code 5.00000000 exact 1.00000000 exact at k+pi 5.00000000
backend python (b) SSH: e0 -0.5317714875496998 exact -0.5317722049866824 <N> 0.49999999999999983
  k=0.0000 code [0.49999604 0.49999604] | exact E(k) 1.500000 E(k+pi) 0.500000 lowest state at k 1.000000
  k=1.5708 code [1.11803152 1.11803152] | exact E(k) 1.118034 E(k+pi) 1.118034 lowest state at k 1.118034
  k=3.1416 code [1.49999889 1.49999889] | exact E(k) 0.500000 E(k+pi) 1.500000 lowest state at k 0.500000
  time 1.8 s

backend 3 (a) filled band: e0 -3.0000000000000004 exact -3, <N> 1.0
  k=0.0000 code 1.00000000 exact 5.00000000 exact at k+pi 1.00000000
  k=1.0472 code 2.00000000 exact 4.00000000 exact at k+pi 2.00000000
  k=3.1416 code 5.00000000 exact 1.00000000 exact at k+pi 5.00000000
backend 3 (b) SSH: e0 -0.5317714875497002 exact -0.5317722049866824 <N> 0.49999999999999956
  k=0.0000 code [0.49999604 0.49999604] | exact E(k) 1.500000 E(k+pi) 0.500000 lowest state at k 1.000000
  k=1.5708 code [1.11803152 1.11803152] | exact E(k) 1.118034 E(k+pi) 1.118034 lowest state at k 1.118034
  k=3.1416 code [1.49999889 1.49999889] | exact E(k) 0.500000 E(k+pi) 1.500000 lowest state at k 0.500000
  time 0.3 s

VERDICT: BUG (BUG if a level differs from the exact one by more than the bounds)
````
**Reader**: the first version of the fix raised on valid states whose bond has
directions of zero weight, which is why the cut comes first. During the fix,
v3 at `maxm=3` gave a spurious level 2.0003 at k=0 of a full band, where the
answer is 5. With the cut it is exact in all draws. The tolerance on the
parity was tightened to 1e-3, and the stored resolvents of a momentum scan
are bounded at 256 MB. All first test bands were even in k, so tests with a
complex hopping were added.

### 55. `excitation_gap` of the topological Kitaev chain is 4.0 for an exact 2.0 at mu=0, and 3.112 for 1.5 at mu=0.5

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `infvumps`

**Status**: FIXED in b66a3b05, together with 54. The space with the string is
kept next to the plain one, so the single quasiparticle is in the ansatz.
NUMBERS CHANGE: 4 to 2 at mu=0, on "python" and v3
(`::test_kitaev_product_state_has_the_wall_and_the_pair`,
`::test_kitaev_topological_band_is_the_quasiparticle`).

**Where**: `pyitensor/idmrg_excitations.py` `build_excitation_environment`,
and the same construction in v3; public entry `infinitechain.excitation_gap`.

In the spin language the topological phase is the ordered state, and one
quasiparticle is a domain wall. The ansatz used the same ground state on both
sides, so it only had pairs of walls. The gap it gave is the lowest pair. An
8-site ring shows both numbers: 2.0 between the parity sectors and 4.0 inside
one. The trivial phase at mu=3 is the control and is right to 1e-10.

Repro, `infvumps/c2.py`:

````python
"""c2: excitation_gap() of the infinite Kitaev chain in its topological phase is
twice the true gap.

In the spin language of the MPS the topological phase is the ordered Ising chain:
VUMPS returns one of the two ordered states |+>, |-> = F|+>, and one Bogoliubov
quasiparticle is a DOMAIN WALL between them (the Jordan-Wigner string of an added
fermion flips everything to its left). The ansatz ..AL AL B AR AR.. has the same
state on both sides, so it holds only pairs of quasiparticles. In the trivial
phase the same call returns the one-quasiparticle gap.

H = sum_i [-t(c^+_i c_{i+1}+h.c.) + D(c_i c_{i+1}+h.c.) - mu n_i], t=D=1, exact
gap min_k sqrt((2t cos k+mu)^2 + 4 D^2 sin^2 k) = |2-|mu||. The reference is the
numerical BdG spectrum of a ring of 200 sites built here, and the many-body gap
of an odd against even parity ring of 8 sites by dense ED."""
import os, sys, time
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import infinitechain
print("dmrgpy from", dmrgpy.__file__, flush=True)

BOUND = 0.05


def bdg_gap(mu, n=200):
    h = np.zeros((n, n)); d = np.zeros((n, n))
    for i in range(n):
        j = (i+1) % n
        h[i, j] -= 1.0; h[j, i] -= 1.0
        h[i, i] -= mu
        # D(c_i c_j + c^+_j c^+_i) = 1/2 sum c^+ d c^+ + h.c., d_ji=1, d_ij=-1
        d[j, i] += 1.0; d[i, j] -= 1.0
    M = np.block([[h, d], [-d.conj(), -h.T]])
    w = np.linalg.eigvalsh(M)
    return float(np.min(np.abs(w)))


def ring_gap(mu, n=8):
    """lowest energy of odd parity minus ground energy, antiperiodic ring
    (whose ground state is even in both phases), dense ED"""
    a = np.array([[0., 1.], [0., 0.]]); F = np.diag([1., -1.])

    def op(j, m, string):
        out = np.eye(1)
        for i in range(n):
            out = np.kron(out, F if (i < j and string) else
                          (m if i == j else np.eye(2)))
        return out
    cs = [op(j, a, True) for j in range(n)]
    H = np.zeros((2**n, 2**n))
    for i in range(n):
        s = -1.0 if i == n-1 else 1.0
        ci, cj = cs[i], s*cs[(i+1) % n]
        hop = -ci.T@cj + ci@cj
        H += hop + hop.T - mu*ci.T@ci
    P = np.ones(1)
    for i in range(n):
        P = np.kron(P, np.array([1., -1.]))
    ev, od = np.where(P > 0)[0], np.where(P < 0)[0]
    e_ev = np.linalg.eigvalsh(H[np.ix_(ev, ev)])
    e_od = np.linalg.eigvalsh(H[np.ix_(od, od)])
    return e_od[0]-e_ev[0], e_ev[1]-e_ev[0]


def chain(version, mu, maxm):
    ic = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=version)
    c0, d0 = ic.get_operator("C", 0), ic.get_operator("Cdag", 0)
    c1, d1 = (ic.get_operator("C", 0, group="R"),
              ic.get_operator("Cdag", 0, group="R"))
    h = -1.0*(d0*c1 + d1*c0) + 1.0*(c0*c1 + d1*d0)
    if mu != 0.0:
        h = h - mu*ic.get_operator("N", 0)
    ic.maxm, ic.maxiter = maxm, 500
    ic.set_hamiltonian(h)
    e = ic.gs_energy()
    return ic, e


def e0_exact(mu):
    k = 2*np.pi*(np.arange(4000)+0.5)/4000
    xi = -2*np.cos(k)-mu
    return float(np.mean(0.5*(xi-np.sqrt(xi**2+4*np.sin(k)**2))))


versions = ["python"]
try:
    from dmrgpy import cppext
    if cppext.available(3):
        versions.append(3)
except Exception as exc:
    print("v3 not checked:", exc)
bad, ratio, ctrl = 0.0, [], 0.0
for version in versions:
    for mu, maxm, phase in [(0.0, 1, "topological"), (0.5, 4, "topological"),
                            (3.0, 4, "trivial (control)")]:
        ic, e = chain(version, mu, maxm)
        gap = float(np.real(ic.excitation_gap()))
        ref = bdg_gap(mu)
        o, ee = ring_gap(mu)
        print("version", version, "mu %.1f" % mu, phase)
        print("   e0 %.10f  exact %.10f  converged %s" % (e, e0_exact(mu), ic.converged))
        print("   excitation_gap %.6f | BdG gap %.6f | |2-|mu|| %.6f |"
              " 8-site ring: odd-even %.6f, even-even %.6f"
              % (gap, ref, abs(2-abs(mu)), o, ee), flush=True)
        if phase == "topological":
            bad = max(bad, abs(gap-ref)); ratio.append(gap/ref)
        else:
            ctrl = max(ctrl, abs(gap-ref))
print("topological: max |gap-exact| %.3e, ratios" % bad, np.round(ratio, 5))
print("control (trivial phase): max |gap-exact| %.3e" % ctrl)
print("VERDICT:", "BUG" if bad > BOUND else "OK", "(bound %g)" % BOUND)
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
version python mu 0.0 topological
   e0 -1.0000000000  exact -1.0000000000  converged True
   excitation_gap 4.000000 | BdG gap 2.000000 | |2-|mu|| 2.000000 | 8-site ring: odd-even 2.000000, even-even 4.000000
version python mu 0.5 topological
   e0 -1.2656870129  exact -1.2656870129  converged True
   excitation_gap 3.111987 | BdG gap 1.500000 | |2-|mu|| 1.500000 | 8-site ring: odd-even 1.549916, even-even 3.099833
version python mu 3.0 trivial (control)
   e0 -3.1719259669  exact -3.1719262215  converged True
   excitation_gap 1.000000 | BdG gap 1.000000 | |2-|mu|| 1.000000 | 8-site ring: odd-even 1.383274, even-even 2.766547
version 3 mu 0.0 topological
   e0 -1.0000000000  exact -1.0000000000  converged True
   excitation_gap 4.000000 | BdG gap 2.000000 | |2-|mu|| 2.000000 | 8-site ring: odd-even 2.000000, even-even 4.000000
version 3 mu 0.5 topological
   e0 -1.2656870129  exact -1.2656870129  converged True
   excitation_gap 3.111987 | BdG gap 1.500000 | |2-|mu|| 1.500000 | 8-site ring: odd-even 1.549916, even-even 3.099833
version 3 mu 3.0 trivial (control)
   e0 -3.1719259669  exact -3.1719262215  converged True
   excitation_gap 1.000000 | BdG gap 1.000000 | |2-|mu|| 1.000000 | 8-site ring: odd-even 1.383274, even-even 2.766547
topological: max |gap-exact| 2.000e+00, ratios [2.      2.07466 2.      2.07466]
control (trivial phase): max |gap-exact| 1.236e-10
VERDICT: BUG (bound 0.05)
````
### 56. Every fermionic `td_dynamical_correlator` of an infinite chain is off linearly in time, 3.4e-2 at t=0.4, and a larger window does not help

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `infidmrg`

**Status**: FIXED in b66a3b05 on "python" and v3. The perturbed state evolves
with a left environment whose parity-odd channels change sign
(`idmrg_window._parity_conjugated_left_env`, v3 `idmrg_window_parity_env`).
NUMBERS CHANGE: the error goes from 3.4e-2 to 3e-8 on both backends (`maxm=20`,
window of 6)
(`tests/test_audit_2026_12_23_window.py::test_kitaev_chain_window_matches_bogoliubov_de_gennes`,
`::test_v3_kitaev_chain_window_matches_bogoliubov_de_gennes`; the bounds of
these tests are of 9ce2c028).

**Where**: `src/dmrgpy/pyitensor/idmrg_window.py` `apply_local_operator` and
`snapshot_correlator`; v3 `idmrg_window_apply_local_op` and
`td_dynamical_correlator_window`.

The string of the fermion operator was cut at the first site of the window.
The infinite part to the left then has the wrong parity sign, and the hopping
across the left edge acts with the opposite sign. The state evolves under
another Hamiltonian near this edge. The error is 3.502e-2, 3.456e-2 and
3.434e-2 at `n_window` of 4, 8 and 12, so a convergence check in the window
does not find it.

Repro, `infidmrg/c1.py`:

````python
"""Fermionic td_dynamical_correlator of an infinite chain: the parity of the
left block is left out, so the window evolves with P_L H P_L, and the error of
S(x,t) does not fall with n_window.  Reference: exact free fermions."""
import os, sys, time
os.environ["MKL_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from scipy.linalg import expm
from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg, idmrg_window as iw
from dmrgpy.pyitensor.tensor import ITensor
from dmrgpy.pyitensor.sites.base import is_fermionic
from dmrgpy.timedependent import sxt_to_skomega

T1, T2, T3 = 1.0, 0.4, 0.1
DT, NT, XS = 0.1, 5, [-1, 0, 1, 2]
WINDOWS = [4, 8, 12]
t0 = time.time()

ic = infinitechain.Infinite_Many_Body_Chain([0] * 2, itensor_version="python")
ic.gs_method = "idmrg"; ic.maxm = 14; ic.maxiter = 40
C = [ic.get_operator("C", i, "C") for i in range(2)]
Cd = [ic.get_operator("Cdag", i, "C") for i in range(2)]
CR = [ic.get_operator("C", i, "R") for i in range(2)]
CdR = [ic.get_operator("Cdag", i, "R") for i in range(2)]
ic.set_hamiltonian(T1 * (Cd[0] * C[1] + Cd[1] * C[0])
                   + T2 * (Cd[1] * CR[0] + CdR[0] * C[1])
                   + T3 * (Cd[0] * CR[0] + CdR[0] * C[0]))
print("e0 per site", ic.gs_energy())
res = ic._result

# ---- exact free fermions, open segment of 120 cells, site i0 deep inside
L = 120; N = 2 * L; i0 = 2 * (L // 2)
h = np.zeros((N, N))
for n in range(L):
    a = 2 * n
    h[a, a + 1] = h[a + 1, a] = T1
    if a + 2 < N:
        h[a + 1, a + 2] = h[a + 2, a + 1] = T2
        h[a, a + 2] = h[a + 2, a] = T3
w, v = np.linalg.eigh(h)
Phi = v[:, w < 0]; E0 = w[w < 0].sum()

def S_free(hp):
    """<psi|c^+_x e^{-i(H'-E0)t} c_0|psi>, psi the ground state of h, H' = hp"""
    out = np.zeros((NT, len(XS)), dtype=complex)
    for it in range(NT):
        t = it * DT
        U = expm(-1j * hp * t)
        UPhi = U @ Phi
        M = Phi.T @ UPhi
        rho = UPhi @ np.linalg.solve(M, Phi.T)      # rho[l,x]=<c^+_x c_l>
        amp = np.exp(1j * E0 * t) * np.linalg.det(M)
        out[it] = [amp * (U.conj().T[i0] @ rho[:, i0 + x]) for x in XS]
    return out

S_ex = S_free(h)
P = Phi @ Phi.T
chk = np.array([[expm(1j * h * it * DT)[i0 + x] @ P[:, i0] for x in XS]
                for it in range(NT)])
print("check of the reference (two formulas)  %.1e" % abs(S_ex - chk).max())

def S_defect(n_window):
    c = iw._default_center(n_window, 2, 0)
    edge = i0 - (c - 1)              # absolute position of window site 1
    hp = h.copy()
    hp[:edge, edge:] *= -1; hp[edge:, :edge] *= -1
    return S_free(hp)

def run(n_window):
    _, _, S = iw.dynamical_correlator_td(res, n_window, "Cdag", "C", dt=DT,
        nt=NT, cutoff=1e-10, maxdim=32, x_values=XS, connected=False)
    return S

# ---- prototype fix: the parity of the left block on the left leg
arrs = [idmrg._to_array_lpr(T) for T in res.cell_raw]
F = [res.sites_uc.site_type((k % 2) + 1).matrix("F") for k in range(len(arrs))]
chi = arrs[0].shape[0]
def cell_map(x):
    X = x.reshape(chi, chi)
    for A, f in zip(arrs, F):
        X = idmrg._apply_site_transfer_from_left(A, f, X)
    return X.reshape(-1)
TM = np.column_stack([cell_map(e) for e in np.eye(chi * chi, dtype=complex)])
ev, vecs = np.linalg.eig(TM)
k = int(np.argmax(abs(ev)))
u, s, vh = np.linalg.svd(vecs[:, k].reshape(chi, chi))
G = u @ vh                            # G[ket,bra] = <bra|P_left|ket>, a phase free
print("chi", chi, " parity transfer eigenvalue", ev[k],
      " singular values of G, min/max %.6f" % (s.min() / s.max()))

def left_parity(arr):
    return np.einsum("ab,apr->bpr", G, arr)

orig = (iw.apply_local_operator, iw.snapshot_correlator, iw._close_array_chain)
flag = [False]
def apply_fixed(window, result, site, opname):
    orig[0](window, result, site, opname)
    if is_fermionic(opname):
        T = window.mps.A(1)
        window.mps.set_A(1, ITensor(T.inds, left_parity(T.array)))
def snapshot_fixed(window_B, result, opname_A, x_values, center):
    flag[0] = is_fermionic(opname_A)
    if flag[0]:
        assert min(x_values) + center >= 1
    try:
        return orig[1](window_B, result, opname_A, x_values, center)
    finally:
        flag[0] = False
def close_fixed(bra, ket, result, p_right, p_left=0):
    if flag[0]:
        bra = [left_parity(bra[0])] + list(bra[1:])
    return orig[2](bra, ket, result, p_right, p_left)

err, errfix, errpred = {}, {}, {}
print("t of the last time", DT * (NT - 1), " x", XS)
for n in WINDOWS:
    S = run(n)
    iw.apply_local_operator, iw.snapshot_correlator, iw._close_array_chain = \
        apply_fixed, snapshot_fixed, close_fixed
    try:
        Sf = run(n)
    finally:
        iw.apply_local_operator, iw.snapshot_correlator, \
            iw._close_array_chain = orig
    err[n] = abs(S - S_ex).max(); errfix[n] = abs(Sf - S_ex).max()
    errpred[n] = abs(S - S_defect(n)).max()
    print("n_window %2d  error present %.3e  fixed %.3e | present against the "
          "formula with the flipped edge bonds %.3e | %.0f s"
          % (n, err[n], errfix[n], errpred[n], time.time() - t0))
    if n == WINDOWS[-1]:
        print("  error of x=0 at each time, present",
              np.round(abs(S - S_ex)[:, 1], 5), " fixed",
              np.round(abs(Sf - S_ex)[:, 1], 6))
# the public entry, at the largest window
es = np.linspace(-1, 4, 60); ks = np.array([0.0, np.pi / 2, np.pi])
_, _, Skw = ic.td_dynamical_correlator("Cdag", 0, "C", WINDOWS[-1], dt=DT,
    nt=NT, x_values=XS, maxdim=32, connected=False, ks=ks, es=es, delta=4.0)
_, _, Sref = sxt_to_skomega(DT * np.arange(NT), XS, S_ex, DT, ks=ks, es=es,
                            delta=4.0)
print("public td_dynamical_correlator, max error / max of S(k,w): %.3e"
      % (abs(Skw - Sref).max() / abs(Sref).max()))
nl = WINDOWS[-1]
print("bound: at n_window=%d the present error is above 5e-3, above 10 times "
      "the fixed one, and above 0.5 times that of n_window=%d" % (nl, WINDOWS[1]))
bug = (err[nl] > 5e-3 and err[nl] > 10 * errfix[nl]
       and err[nl] > 0.5 * err[WINDOWS[1]])
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
e0 per site -0.5215894634758617
check of the reference (two formulas)  8.0e-15
chi 14  parity transfer eigenvalue (-1.0000000000254659+2.985490316747078e-21j)  singular values of G, min/max 0.972191
t of the last time 0.4  x [-1, 0, 1, 2]
n_window  4  error present 3.502e-02  fixed 3.606e-03 | present against the formula with the flipped edge bonds 3.533e-03 | 2 s
n_window  8  error present 3.456e-02  fixed 8.190e-05 | present against the formula with the flipped edge bonds 5.805e-04 | 4 s
n_window 12  error present 3.434e-02  fixed 6.560e-05 | present against the formula with the flipped edge bonds 1.435e-03 | 7 s
  error of x=0 at each time, present [0.      0.00882 0.0176  0.02615 0.03434]  fixed [0.e+00 2.e-06 3.e-06 4.e-06 5.e-06]
public td_dynamical_correlator, max error / max of S(k,w): 2.546e-02
bound: at n_window=12 the present error is above 5e-3, above 10 times the fixed one, and above 0.5 times that of n_window=8
VERDICT: BUG
````
**Reader**: the test in the topological phase is always skipped, because the
window refuses a degenerate transfer matrix. A direct test of the sign was
added (`::test_the_sign_of_the_channels_is_the_parity_of_the_block`). On v3
the sign is tested only through the spectrum.

### 57. The infinite window of "python" is evolved in a gauge that is not orthogonal: with a window of 4 the error grows to 3.3e-3 at t=1.5, and with `maxdim=12` it is 2.0e-3 where 1e-8 is possible

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `infidmrg`

**Status**: FIXED in b66a3b05 on both backends. The last tensor of the window
carries the square root of the right fixed point, and the window is
orthogonalized before the evolution. NUMBERS CHANGE: the XX chain with a
window of 4 is now 3.8e-8 off at t=1.5
(`::test_small_window_stays_exact_at_long_times`,
`::test_truncation_below_the_bond_dimension_cuts_schmidt_values`,
`::test_v3_small_window_stays_exact_at_long_times`).

**Where**: `src/dmrgpy/pyitensor/idmrg_window.py` `build_window` and
`_half_sweep_lr_window`; the right edge also in v3.

The first claim was a silent loss of directions of weight one. The run does
not show this size, so the bound 1e-2 of the script is not passed and it
prints OK. The defect is there all the same. The truncation of a tensor that
is not in the orthogonal gauge does not cut Schmidt values, and the matrix of
the right edge was never put back. In the output, the row "fixed" is a
prototype inside the script.

Repro, `infidmrg/c2.py`:

````python
"""The "python" window is evolved without being orthogonalized first and
without the Schmidt matrix of its right bond, so a maxdim at or below the bond
dimension of the state cuts directions of weight one.
Reference: exact free fermions (dimerized XX chain, connected Sz Sz)."""
import os, sys, time
os.environ["MKL_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg_window as iw
from dmrgpy.pyitensor.svd import qr_split
from dmrgpy.pyitensor.tensor import ITensor
from dmrgpy.timedependent import sxt_to_skomega

J1, J2 = 1.0, 0.5
MAXM, SMALL, LARGE = 24, 12, 60
XS = [-2, -1, 0, 1, 2]
t0 = time.time()
ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"], itensor_version="python")
ic.gs_method = "idmrg"; ic.maxm = MAXM; ic.maxiter = 80
ic.set_hamiltonian(J1 * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1])
                   + J2 * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0]))
print("e0 per site", ic.gs_energy())
res = ic._result
print("bond dimensions of the cell", [T.array.shape for T in res.cell_raw])

N = 400; i0 = N // 2
h = np.zeros((N, N))
for i in range(N - 1):
    h[i, i + 1] = h[i + 1, i] = (J1 if i % 2 == 0 else J2) / 2
w, v = np.linalg.eigh(h); occ = w < 0
def exact(ts):
    out = np.zeros((len(ts), len(XS)), dtype=complex)
    for it, t in enumerate(ts):
        for ix, x in enumerate(XS):
            f = v[i0 + x] * v[i0]
            out[it, ix] = ((f[occ] * np.exp(1j * w[occ] * t)).sum()
                           * (f[~occ] * np.exp(-1j * w[~occ] * t)).sum())
    return out

env = iw._window_env(res)
rho = env.rho_after[env.n_cell - 1]
rho = (rho + rho.conj().T) / 2; rho = rho / np.trace(rho)
lam2, q = np.linalg.eigh(rho)
lam2 = np.clip(lam2.real, 0, None); keep = lam2 > 1e-14 * lam2.max()
Y = q @ np.diag(np.sqrt(lam2)) @ q.conj().T
Yinv = q @ np.diag(np.where(keep, 1 / np.sqrt(np.where(keep, lam2, 1)), 0)) @ q.conj().T
print("Schmidt weight of the state beyond %d values: %.1e"
      % (SMALL, np.sort(lam2)[::-1][SMALL:].sum()))

step0 = iw.window_tdvp_step
def right_mul(window, M):
    n = window.mps.length(); T = window.mps.A(n)
    window.mps.set_A(n, ITensor(T.inds, np.einsum("lsr,rq->lsq", T.array, M)))
def step_fixed(window, dt, cutoff, maxdim, niter=50, eshift=0.0):
    """the Schmidt matrix on the right bond, one QR sweep to site 1, the step,
    and the matrix taken off again for the present closure"""
    right_mul(window, Y)
    if not getattr(window, "_orthogonal", False):
        ket = window.mps
        for i in range(ket.length(), 1, -1):
            T = ket.A(i)
            R, Q, _ = qr_split(T, [T.inds[0]], orthonormal="right")
            ket.set_A(i, Q); ket.set_A(i - 1, ket.A(i - 1) * R)
        ket.center = 1
        window._orthogonal = True
    step0(window, dt, cutoff, maxdim, niter=niter, eshift=eshift)
    right_mul(window, Yinv)
    return window

def run(fixed, n_window, maxdim, dt, nt):
    iw.window_tdvp_step = step_fixed if fixed else step0
    try:
        ts, _, S = iw.dynamical_correlator_td(res, n_window, "Sz", "Sz", dt=dt,
            nt=nt, cutoff=1e-10, maxdim=maxdim, x_values=XS, connected=True)
    finally:
        iw.window_tdvp_step = step0
    return abs(S - exact(ts)).max(axis=1)

print("max |S_exact| at t=0: %.3f" % abs(exact([0.0])).max())
print("short times, dt=0.05, nt=4, n_window=8; largest error over x and t")
E = {}
for md in (SMALL, MAXM, LARGE):
    for fixed in (False, True):
        E[md, fixed] = run(fixed, 8, md, 0.05, 4).max()
    print("  maxdim %2d  present %.3e   fixed %.3e   (%.0f s)"
          % (md, E[md, False], E[md, True], time.time() - t0))
print("longer times, small window n_window=4, maxdim=40, dt=0.1; error at t=0,0.5,1,1.5")
for fixed in (False, True):
    e = run(fixed, 4, 40, 0.1, 16)
    print("  %s" % ("fixed  " if fixed else "present"), e[::5])
es = np.linspace(-1, 4, 50); ks = np.array([0.0, np.pi / 2, np.pi])
_, _, Skw = ic.td_dynamical_correlator("Sz", 0, "Sz", 8, dt=0.05, nt=4,
                                       x_values=XS, maxdim=SMALL, ks=ks, es=es, delta=10.0)
ts = 0.05 * np.arange(4)
_, _, Sr = sxt_to_skomega(ts, XS, exact(ts), 0.05, ks=ks, es=es, delta=10.0)
print("public td_dynamical_correlator at maxdim=%d, max error / max of S(k,w): %.3e"
      % (SMALL, abs(Skw - Sr).max() / abs(Sr).max()))
print("bound: at maxdim=%d the present error is above 1e-2 and above 10 times the fixed one" % SMALL)
bug = E[SMALL, False] > 1e-2 and E[SMALL, False] > 10 * E[SMALL, True]
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
e0 per site -0.26588610248962496
bond dimensions of the cell [(22, 2, 24), (24, 2, 22)]
Schmidt weight of the state beyond 12 values: 3.7e-09
max |S_exact| at t=0: 0.250
short times, dt=0.05, nt=4, n_window=8; largest error over x and t
  maxdim 12  present 1.954e-03   fixed 1.006e-08   (1 s)
  maxdim 24  present 9.644e-04   fixed 1.385e-08   (2 s)
  maxdim 60  present 1.949e-05   fixed 1.385e-08   (4 s)
longer times, small window n_window=4, maxdim=40, dt=0.1; error at t=0,0.5,1,1.5
  present [4.79811060e-09 3.48743125e-04 1.38748124e-03 3.28185908e-03]
  fixed   [4.79811060e-09 1.41399255e-08 2.10347021e-08 3.83939144e-08]
public td_dynamical_correlator at maxdim=12, max error / max of S(k,w): 3.434e-03
bound: at maxdim=12 the present error is above 1e-2 and above 10 times the fixed one
VERDICT: OK
````
### 58. `local_excitation_gap(window=1)` returns minus the energy of the block when this energy is positive: -15.1 for a gap of 2.07

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `infidmrg`

**Status**: FIXED in b66a3b05 (`idmrg._lowest_two_eigenvalues`, with a shift).
NUMBERS CHANGE for a block of positive energy
(`tests/test_audit_2026_12_23_window.py::test_local_gap_of_a_wider_block_does_not_move_with_a_constant`).

**Where**: `src/dmrgpy/pyitensor/idmrg.py` `local_excitation_gap_windowed`.

The second level was found by removing the ground state from the operator,
which puts this state at energy zero. If the block energy is positive, zero is
below it, and the difference is minus the block energy. A constant of 4 per
site gives -15.112, and a constant of 20 gives -143.112, where the gap is
2.073 at every constant.

Repro, `infidmrg/c3.py`:

````python
"""Infinite chain local_excitation_gap(window>0): P H P deflation puts the
ground vector at eigenvalue 0, so where the block energy is positive the
"gap" is minus the block energy.  Reference: dense diagonalization of the
very same block operator, and a constant per site must not move a gap."""
import os, sys
os.environ["MKL_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg

grab = {}
make0 = idmrg.kernels.make_matvec
def make(pieces, order_in, shape, order_out, *a, **k):
    f = make0(pieces, order_in, shape, order_out, *a, **k)
    grab["f"], grab["dim"] = f, int(np.prod(shape))
    return f

worst = 0.0
for c in (0.0, 4.0, 20.0):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
    ic.gs_method = "idmrg"; ic.maxm = 8; ic.maxiter = 60
    h = -4.0 * ic.SxC[0] * ic.SxR[0] - 4.0 * ic.SzC[0]
    if c:
        h = h + 4.0 * c * ic.SzC[0] * ic.SzC[0]      # c times the identity
    ic.set_hamiltonian(h)
    e0 = ic.gs_energy()
    idmrg.kernels.make_matvec = make
    try:
        gaps = [ic.local_excitation_gap(window=1) for _ in range(4)]
    finally:
        idmrg.kernels.make_matvec = make0
    f, dim = grab["f"], grab["dim"]
    H = np.column_stack([np.asarray(f(e)) for e in np.eye(dim, dtype=complex)])
    ev = np.linalg.eigvalsh((H + H.conj().T) / 2)
    rng = np.random.default_rng(1)
    v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
    a, b = idmrg._lowest_two_eigenvalues(f, v0, dim, 200)
    g2 = ic.local_excitation_gap(window=2)
    exact = ev[1] - ev[0]
    worst = max(worst, max(abs(g - exact) for g in gaps))
    print("constant %5.1f  e0 per site %.6f  block dim %d, dense ground energy %.6f"
          % (c, e0, dim, ev[0]))
    print("    dense gap %.8f   window=1, four calls %s" % (exact, np.round(gaps, 8)))
    print("    with _lowest_two_eigenvalues %.8f   window=2 present %.8f   window=0 %.8f"
          % (b - a, g2, ic.local_excitation_gap(window=0)))
print("bound: a public window=1 gap off the dense gap by more than 1e-5; worst %.3e" % worst)
print("VERDICT: BUG" if worst > 1e-5 else "VERDICT: OK")
````
Observed:

````
constant   0.0  e0 per site -2.127089  block dim 576, dense ground energy -16.887565
    dense gap 2.07283230   window=1, four calls [2.0728323 2.0728323 2.0728323 2.0728323]
    with _lowest_two_eigenvalues 2.07283230   window=2 present 2.05785103   window=0 2.09458000
constant   4.0  e0 per site 1.872911  block dim 576, dense ground energy 15.112435
    dense gap 2.07283230   window=1, four calls [-15.11243538 -15.11243538 -15.11243538 -15.11243538]
    with _lowest_two_eigenvalues 2.07283230   window=2 present -18.85825774   window=0 2.09458000
constant  20.0  e0 per site 17.872911  block dim 576, dense ground energy 143.112435
    dense gap 2.07305647   window=1, four calls [-143.11243538 -143.11243538 -143.11243538 -143.11243538]
    with _lowest_two_eigenvalues 2.07305647   window=2 present -178.85825774   window=0 2.09491038
bound: a public window=1 gap off the dense gap by more than 1e-5; worst 1.452e+02
VERDICT: BUG
````
### 59. `gs_energy()` of an infinite chain with `gs_method="idmrg"` returns None on "python" at `maxiter=2` and 3

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `infidmrg`

**Status**: FIXED in b66a3b05 (`report_density`)
(`::test_a_short_growth_reports_its_energy`).

**Where**: `src/dmrgpy/pyitensor/idmrg.py` `idmrg_ground_state`.

The guard says that `maxiter=2` is enough. The growth drops its first energy
density when it sets the energy baseline, so a short run ends with none. v3
returns -2.126847 there, for an exact -2.127089.

Repro, `infidmrg/c5.py`:

````python
"""Infinite chain gs_energy() with gs_method="idmrg" on "python" returns None
for maxiter = 2 and 3, where the guard says that 2 is enough; the energy
density of iteration 2 was computed and thrown away by the baseline latch."""
import os, sys, warnings
os.environ["MKL_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import infinitechain, cppext
warnings.simplefilter("ignore")
# transverse-field Ising, H = -sum sx sx - g sum sz (Pauli), exact energy
g = 2.0
k = (np.arange(4000) + 0.5) * np.pi / 4000
exact = -np.mean(np.sqrt(1 + g * g - 2 * g * np.cos(k)))
print("exact energy per site %.8f" % exact)
bug = False
for version in ("python", 3):
    if version == 3 and not cppext.available(3):
        continue
    for m in (2, 3, 4, 6):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
        ic.gs_method = "idmrg"; ic.maxm = 8; ic.maxiter = m
        ic.set_hamiltonian(-4.0 * ic.SxC[0] * ic.SxR[0] - 2 * g * ic.SzC[0])
        try:
            e = ic.gs_energy()
        except Exception as err:
            e = "%s: %s" % (type(err).__name__, str(err)[:80])
        print("backend", version, " maxiter", m, " gs_energy() ->", e)
        if version == "python" and m in (2, 3) and not isinstance(e, float):
            bug = True
print("bound: gs_energy() is not a float at maxiter=2 or 3 on python")
print("VERDICT: BUG" if bug else "VERDICT: OK")
````
Observed:

````
exact energy per site -2.12708882
backend python  maxiter 2  gs_energy() -> None
backend python  maxiter 3  gs_energy() -> None
backend python  maxiter 4  gs_energy() -> -2.1270886083575107
backend python  maxiter 6  gs_energy() -> -2.127088819549506
backend 3  maxiter 2  gs_energy() -> -2.126846505616356
backend 3  maxiter 3  gs_energy() -> -2.1268465056163457
backend 3  maxiter 4  gs_energy() -> -2.127088608357544
backend 3  maxiter 6  gs_energy() -> -2.127088819549684
bound: gs_energy() is not a float at maxiter=2 or 3 on python
VERDICT: BUG
````
### 60. `kpm_finite` of a v3 infinite chain with a window of fewer than 3 sites raises an AttributeError about ED

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `infpublic`

**Status**: FIXED in b66a3b05. It raises a ValueError that names `n_window`
(`tests/test_audit_2026_12_23_infexc.py::test_kpm_finite_refuses_a_window_that_dmrg_cannot_solve`).

**Where**: `src/dmrgpy/infinitechain.py` `kpm_finite`.

v3 does not solve a chain of 2 sites, so the dispatch goes to ED, and the
window chain has no ED object. The claim was an abort of the process. The
script tests for this abort, so it prints OK. What happens is a Python
exception with a misleading text.

Repro, `infpublic/c3.py`:

````python
"""c3: kpm_finite on itensor_version=3 with a window of fewer than 3 sites.
n_window>=1 is accepted, and the method calls kpmdmrg directly, so the
ns<3 -> ED fallback of mode.get_mode is taken by get_gs() only; the session
then has no state and runs ITensor's two-site dmrg() on 2 sites, which aborts
the process. Each call runs in its own child process; the return code is read.
Reference: the Lehmann sum of the 2-site window (dense, 4x4)."""
import os, subprocess, sys
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
import numpy as np
CHILD = """
import sys; sys.path.insert(0, %r)
import numpy as np
from dmrgpy import infinitechain
itv = 3 if sys.argv[1] == "3" else "python"
c = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=itv)
c.set_hamiltonian(c.SxC[0]*c.SxR[0]+c.SyC[0]*c.SyR[0]+c.SzC[0]*c.SzR[0]
                  + 0.1*c.SzC[0])
es = np.linspace(-1., 4., 1001)
x, y = c.kpm_finite("Sz", 0, "Sz", 0, n_window=int(sys.argv[2]), es=es,
                    delta=0.1)
y = np.real(y)
print("RESULT peak %%.4f weight %%.4f" %% (x[np.argmax(y)], np.trapezoid(y, x)))
""" % SRC
from dmrgpy import cppext
if not cppext.available(3):
    print("v3 extension not available here"); print("VERDICT: OK"); sys.exit()
print("exact 2-site window: singlet to triplet, peak 1.0000 weight 0.2500")
rc = {}
for itv, nw in (("python", 2), ("3", 3), ("3", 2)):
    try: p = subprocess.run([sys.executable, "-c", CHILD, itv, str(nw)],
                       capture_output=True, text=True, timeout=50)
    except subprocess.TimeoutExpired:
        rc[itv, nw] = None; print("backend", itv, nw, "timeout"); continue
    rc[itv, nw] = p.returncode
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT")]
    print("backend", itv, "n_window", nw, "return code", p.returncode, lines)
    if p.returncode:
        print("   stdout tail:", p.stdout.strip().splitlines()[-3:])
        print("   stderr tail:", p.stderr.strip().splitlines()[-4:])
print("VERDICT:", "BUG" if (rc["3", 2] or 0) < 0 and rc["3", 3] == 0 else "OK",
      "(BUG if the 2-site v3 child died from a signal and the 3-site one ran)")
````
Observed:

````
exact 2-site window: singlet to triplet, peak 1.0000 weight 0.2500
backend python n_window 2 return code 0 ['RESULT peak 1.0050 weight 0.2500']
backend 3 n_window 3 return code 0 ['RESULT peak 1.5050 weight 0.2500']
backend 3 n_window 2 return code 1 []
   stdout tail: ["ITensor v3's two-site DMRG can't handle a chain this short (n=2 < 3 sites), using default ED routines"]
   stderr tail: ['  File "<src>/dmrgpy/groundstate.py", line 603, in ed_ground_state', '    ed = self.get_ED_obj()', '         ^^^^^^^^^^^^^^^', "AttributeError: 'Many_Body_Chain' object has no attribute 'get_ED_obj'. Did you mean: 'has_ED_
VERDICT: OK (BUG if the 2-site v3 child died from a signal and the 3-site one ran)
````
### 61. The excitation Hamiltonian of an infinite chain builds a rank-4 tensor for every operator at every application: 11.4 times slower than needed at `maxm=30`

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lenses `infvumps`, `infpublic`, `cppdynamics`

**Status**: FIXED in b66a3b05 on "python". v3 uses the same kernels through
54, so it gains the same. The C++ routines `vumps_excitation_*` are off the
public route and unchanged
(`::test_fast_action_is_the_reference_action`,
`::test_resolvent_filled_directly_solves_its_map`).

**Where**: `src/dmrgpy/pyitensor/idmrg_excitations.py` `_build_GBL`,
`_build_GBR`, `_channel_resolvent`.

The transfer matrix of an operator was formed as a matrix of size D^2 by D^2
and then multiplied by one vector. The same product done leg by leg costs
D^3. Three lenses found it separately. The gains are 6.4 at D=8 and 16.9 at
D=16, 11.4 at `maxm=30` (14.54 s to 1.27 s), and 2.98 at D=12.

Repro, `infvumps/c3.py`:

````python
"""c3: optimization of excitation_energies on "python".

One application of H_eff(k) now builds about 8P+6 dense (D,D,D,D) transfer tensors
(P bond channels), O(D^4 d) each, and does four resolvent solves. Two of these
solves are not needed: with V_L^dag AL = 0 the channel S of GBL is zero, and the
channel S of GBR only enters as AL.G_S, which the final V_L^dag projection
removes. The rest can be done in O(D^3 d) site contractions. Moreover the
resolvent matrix is I - e^{ik} E reshaped, and the code builds it by D^2 Python
calls of the action, O(D^6).

The proposed versions replace _h_eff_action and _channel_resolvent, on the same
converged state, and the results are compared."""
import os, sys, time
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import infinitechain
print("dmrgpy from", dmrgpy.__file__, flush=True)

import cProfile, pstats, warnings
from scipy.linalg import lu_factor, lu_solve
from dmrgpy.pyitensor import idmrg_excitations as ie, idmrg
warnings.simplefilter("ignore", RuntimeWarning)

old_h, old_r = ie._h_eff_action, ie._channel_resolvent


def fast_resolvent(phase_factor, E, r, l, apply_fn, D):
    n = D*D
    if n > ie._RESOLVENT_DENSE_MAX:
        return old_r(phase_factor, E, r, l, apply_fn, D)
    M = E.reshape(n, n)
    if apply_fn is idmrg._apply_transfer_from_left:
        M = M.T
    M = -phase_factor*M
    M[np.arange(n), np.arange(n)] += 1.0
    if abs(phase_factor-1.0) < 1e-10:
        M = M + np.outer(l.reshape(-1), r.conj().T.reshape(-1))
    lu = lu_factor(M)
    return lambda s: lu_solve(lu, s.reshape(-1)).reshape(D, D)


def pieces(env):
    p = getattr(env, "_fast_pieces", None)
    if p is None:
        op, capl = ie._apply_op_ket, ie._cap_left
        AL, AR, GL = env.AL, env.AR, env.GL_full[ie._F_IDX]
        Lp = [env.GL_full[i+2] for i in range(len(env.pending))]
        Rp = [env.GR_full[i+2] for i in range(len(env.pending))]
        WL = op(env.h1, AL) + capl(GL, AL)
        for (a, b), L in zip(env.pending, Lp):
            WL = WL + capl(L, op(b, AL))
        p = env._fast_pieces = dict(
            WL=WL, Lp=Lp, Rp=Rp, GL=GL, GR=env.GR_full[ie._S_IDX],
            aAL=[op(a, AL) for a, b in env.pending],
            bAL=[op(b, AL) for a, b in env.pending],
            bAR=[op(b, AR) for a, b in env.pending],
            cAL=AL.conj().reshape(-1, env.D),
            cART=AR.conj().reshape(env.D, -1).T)
    return p


def fast_h(k, X, env):
    p = pieces(env)
    D, d = env.D, env.d_g
    op, capl, capr = ie._apply_op_ket, ie._cap_left, ie._cap_right
    rL, rR = ie._resolvents_for(env, k)
    ph = np.exp(1j*k)
    B = (env.V_L @ X).reshape(D, d, D)
    closeL = lambda T: T.reshape(-1, D).T @ p["cAL"]        # close with <AL|
    closeR = lambda T: T.reshape(D, -1) @ p["cART"]         # close with <AR|
    aB = [op(a, B) for a, b in env.pending]
    bB = [op(b, B) for a, b in env.pending]
    # everything finished at or left of the excitation (right channel F)
    Z = op(env.h1, B) + capl(p["GL"], B)
    for L, T in zip(p["Lp"], bB):
        Z = Z + capl(L, T)
    Y = Z + capr(B, p["GR"])
    for T, R in zip(aB, p["Rp"]):
        Y = Y + capr(T, R)
    # excitation to the left, G_S = 0 by the gauge
    T = Z
    for Ta, bAR in zip(aB, p["bAR"]):
        q = capl(closeL(Ta)/ph, bAR)
        Y = Y + q
        T = T + q
    Y = Y + capl(rL(closeL(T)/ph), env.AR)
    # excitation to the right, G_S not needed
    GF = rR(closeR(B)*ph)
    Y = Y + capr(p["WL"], GF)
    for aAL, bAL, Tb in zip(p["aAL"], p["bAL"], bB):
        Y = Y + capr(aAL, closeR(capr(bAL, GF) + Tb)*ph)
    return env.V_L.conj().T @ Y.reshape(D*d, D)


def dimerized(maxm):
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
    h = 0
    for a, b, J in [(ic.SxC, ic.SxR, 1.), (ic.SyC, ic.SyR, 1.), (ic.SzC, ic.SzR, 1.)]:
        h = h + J*a[0]*a[1] + 0.6*a[1]*b[0]
    ic.maxm, ic.etol, ic.vumps_nrestarts, ic.maxiter = maxm, 1e-9, 1, 400
    ic.set_hamiltonian(h)
    t = time.time(); e = ic.gs_energy()
    print("maxm", maxm, "e0", e, "converged", ic.converged,
          "ground state %.1f s" % (time.time()-t), flush=True)
    return ic


def scan(ic, ks, n):
    env = ic._get_excitation_environment()
    env.resolvent_cache.clear()
    t = time.perf_counter()
    e = np.array([ic.excitation_energies(k, n=n) for k in ks])
    return time.perf_counter()-t, e


def use(fast):
    ie._h_eff_action, ie._channel_resolvent = ((fast_h, fast_resolvent) if fast
                                               else (old_h, old_r))


worst, gains = 0.0, []
for maxm, ks, reps in [(8, [0.0, 0.9, np.pi], 3), (16, [0.0, 0.9], 1)]:
    ic = dimerized(maxm)
    env = ic._get_excitation_environment()
    rng = np.random.default_rng(1)
    X = rng.normal(size=(env.D*(env.d_g-1), env.D)) + 0j
    dact = 0.0
    for k in (0.0, 0.7, 2.1):
        env.resolvent_cache.clear(); use(False); y0 = ie._h_eff_action(k, X, env)
        env.resolvent_cache.clear(); use(True); y1 = ie._h_eff_action(k, X, env)
        dact = max(dact, np.abs(y0-y1).max()/np.abs(y0).max())
    use(False); told = min(scan(ic, ks, 1)[0] for _ in range(reps)); eold = scan(ic, ks, 1)[1] if reps > 1 else None
    if eold is None:
        env.resolvent_cache.clear()
        pr = cProfile.Profile(); pr.enable()
        eold = np.array([ic.excitation_energies(k, n=1) for k in ks]); pr.disable()
        st = pstats.Stats(pr); tot = st.total_tt
        print("  profile of the present call, total %.2f s" % tot)
        for (f, l, name), v in st.stats.items():
            if name in ("_op_transfer_matrix", "_dense_linear_map", "lu_solve",
                        "lu_factor", "_h_eff_action"):
                print("    %-22s cum %.2f s, %4.0f%%, calls %d"
                      % (name, v[3], 100*v[3]/tot, v[0]))
    use(True); tn = [scan(ic, ks, 1) for _ in range(3)]
    tnew, enew = min(t for t, _ in tn), tn[-1][1]
    use(False)
    diff = np.abs(eold-enew).max()
    worst = max(worst, dact, diff); gains.append(told/tnew)
    print("  D %d d_g %d dim %d: present %.3f s, proposed %.3f s, %.1fx, |dE| %.1e,"
          " one action rel diff %.1e" % (env.D, env.d_g, env.D**2*(env.d_g-1), told,
                                        tnew, told/tnew, diff, dact), flush=True)
print("speedups", np.round(gains, 1), "worst difference %.1e" % worst)
ok = worst < 1e-7 and max(gains) > 1.3
print("VERDICT:", "BUG" if ok else "OK",
      "(BUG here means: same numbers below 1e-7 and more than 1.3x faster)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
maxm 8 e0 -0.39504837484690347 converged True ground state 0.2 s
  D 8 d_g 4 dim 192: present 1.068 s, proposed 0.166 s, 6.4x, |dE| 8.9e-16, one action rel diff 4.9e-16
maxm 16 e0 -0.3950484225690087 converged True ground state 0.3 s
  profile of the present call, total 1.38 s
    lu_factor              cum 0.01 s,    1%, calls 4
    _h_eff_action          cum 1.37 s,   99%, calls 94
    lu_solve               cum 0.06 s,    4%, calls 376
    _op_transfer_matrix    cum 0.94 s,   68%, calls 3008
    _dense_linear_map      cum 0.06 s,    5%, calls 4
  D 16 d_g 4 dim 768: present 1.394 s, proposed 0.083 s, 16.9x, |dE| 7.8e-16, one action rel diff 5.8e-16
speedups [ 6.4 16.9] worst difference 8.9e-16
VERDICT: BUG (BUG here means: same numbers below 1e-7 and more than 1.3x faster)
````
Repro, `infpublic/c2.py`:

````python
"""c2 (optimization): excitation_energies(k) on itensor_version="python" at
the default maxm=30. Two exact re-associations, applied by monkeypatch:
 (i) _channel_resolvent fills I - phase*T by D^2 applications of T, though T
     is only a reshape of the stored transfer tensor (O(D^6) -> O(D^4));
 (ii) _build_GBL/_build_GBR form rank-4 transfer tensors in every application
     of H_eff (O(D^4 d)), where idmrg._apply_site_transfer(_from_left) give
     the same (D,D) matrices in O(D^3 d).
Same ground state, same k, same solver; prints times and differences."""
import os, sys, time, warnings, cProfile, pstats
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
from scipy.linalg import lu_factor, lu_solve
import dmrgpy
from dmrgpy import infinitechain
from dmrgpy.pyitensor import idmrg, idmrg_excitations as ie
print("dmrgpy from", dmrgpy.__file__)
warnings.simplefilter("always")
D = int(sys.argv[1]) if len(sys.argv) > 1 else 30
S, F = ie._S_IDX, ie._F_IDX
old = (ie._channel_resolvent, ie._build_GBL, ie._build_GBR)
left, right = idmrg._apply_site_transfer_from_left, idmrg._apply_site_transfer


def channel_resolvent(ph, E, r, l, apply_fn, D):
    n = D*D
    if n > ie._RESOLVENT_DENSE_MAX:
        return old[0](ph, E, r, l, apply_fn, D)
    T = E.reshape(n, n)
    if apply_fn is idmrg._apply_transfer_from_left: T = T.T
    M = -ph*T
    M[np.arange(n), np.arange(n)] += 1.0
    if abs(ph-1.0) < 1e-10:   # l * trace(conj(r) @ X)
        M += np.outer(l.reshape(-1), r.conj().T.reshape(-1))
    lu = lu_factor(M)
    return lambda s: lu_solve(lu, s.reshape(-1)).reshape(D, D)


def build_GBL(env, B, k):
    AL, AR, h1, G0, ph = env.AL, env.AR, env.h1, env.GL_full, np.exp(1j*k)
    solve = ie._resolvents_for(env, k)[0]
    bg = lambda M, X: left(AR, M, X, bra=AL)
    src = lambda M, X: left(B, M, X, bra=AL)
    GS = solve(src(None, G0[S])/ph)
    out = {S: GS}
    rhs = bg(h1, GS) + src(h1, G0[S]) + src(None, G0[F])
    for i, (a, b) in enumerate(env.pending):
        out[i+2] = (bg(a, GS) + src(a, G0[S]))/ph
        rhs = rhs + bg(b, out[i+2]) + src(b, G0[i+2])
    out[F] = solve(rhs/ph)
    return out


def build_GBR(env, B, k):
    AL, AR, h1, G0, ph = env.AL, env.AR, env.h1, env.GR_full, np.exp(1j*k)
    solve = ie._resolvents_for(env, k)[1]
    bg = lambda M, X: right(AL, M, X, bra=AR)
    src = lambda M, X: right(B, M, X, bra=AR)
    GF = solve(src(None, G0[F])*ph)
    out = {F: GF}
    rhs = bg(h1, GF) + src(h1, G0[F]) + src(None, G0[S])
    for i, (a, b) in enumerate(env.pending):
        out[i+2] = (bg(b, GF) + src(b, G0[F]))*ph
        rhs = rhs + bg(a, out[i+2]) + src(a, G0[i+2])
    out[S] = solve(rhs*ph)
    return out


new = (channel_resolvent, build_GBL, build_GBR)


def use(f): ie._channel_resolvent, ie._build_GBL, ie._build_GBR = f


# transverse-field Ising in Pauli units, gapped: E(k)=2 sqrt(1+g^2-2g cos k)
g, k = 2.0, 0.7
c = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
c.set_hamiltonian(-4.0*c.SxC[0]*c.SxR[0] - 2.0*g*c.SzC[0])
c.maxm, c.vumps_nrestarts, c.etol = D, 1, 1e-8
t0 = time.time(); e0 = c.gs_energy()
print("maxm", D, "e0", e0, "ground state %.1f s" % (time.time()-t0))
env = c._get_excitation_environment()
print("env.D", env.D, "dim", env.D**2*(env.d_g-1), flush=True)
rng = np.random.default_rng(0)
X = rng.standard_normal((env.D*(env.d_g-1), env.D))+0j


def best(f, n):
    out = []
    for _ in range(n):
        t = time.time(); f(); out.append(time.time()-t)
    return min(out)


# the two pieces, each route: the resolvents of one momentum, and one
# application of H_eff (the resolvents cached)
piece, Y = {}, {}
for lab, f in (("present", old), ("proposed", new)):
    use(f)
    for kk in (0.0, k):
        env.resolvent_cache.clear(); Y[lab, kk] = ie._h_eff_action(kk, X, env)

    def build():
        env.resolvent_cache.clear(); ie._h_eff_action(k, X, env)

    def apply10():
        for _ in range(10): ie._h_eff_action(k, X, env)
    ta = best(apply10, 3)/10
    piece[lab] = (best(build, 2)-ta, ta)
    print("%-9s resolvents %.3f s, one H_eff application %.2f ms"
          % (lab, piece[lab][0], 1e3*ta), flush=True)
dvec = max(np.max(np.abs(Y["present", kk]-Y["proposed", kk]))
           / np.max(np.abs(Y["present", kk])) for kk in (0.0, k))
print("max relative difference of H_eff[X], k=0 and 0.7:", dvec, flush=True)


def full():
    env.resolvent_cache.clear()
    t = time.time(); e = c.excitation_energies(k)
    return time.time()-t, float(np.real(e[0]))


use(new); full()
rn = [full() for _ in range(3)]
print("proposed full call %.3f s" % min(x[0] for x in rn), flush=True)
use(old)
pr = cProfile.Profile(); pr.enable(); ro = full(); pr.disable()
st = pstats.Stats(pr)
for (fn, ln, name), v in st.stats.items():
    if name in ("_dense_linear_map", "_op_transfer_matrix", "_h_eff_action",
                "lu_factor", "_lowest_dense"):
        print("  share of the present call, %-20s %.2f (%d calls)"
              % (name, v[3]/st.total_tt, v[0]))
tn = min(x[0] for x in rn)
de = abs(ro[1]-rn[0][1])
print("full call at k=0.7: present %.2f s (one run, profiled), proposed %.2f s,"
      " ratio %.1f" % (ro[0], tn, ro[0]/tn))
print("E present %.10f proposed %.10f exact %.10f" % (ro[1], rn[0][1],
      2*np.sqrt(1+g*g-2*g*np.cos(k))))
ok = ro[0]/tn >= 1.3 and de < 1e-8 and dvec < 1e-9
print("VERDICT:", "BUG" if ok else "OK",
      "(BUG = equal results and the whole call at least 1.3x faster)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
maxm 30 e0 -2.127088819946392 ground state 2.6 s
env.D 30 dim 900
present   resolvents 2.162 s, one H_eff application 113.73 ms
proposed  resolvents 0.168 s, one H_eff application 9.35 ms
max relative difference of H_eff[X], k=0 and 0.7: 2.135253434954729e-13
proposed full call 1.274 s
  share of the present call, lu_factor            0.01 (2 calls)
  share of the present call, _h_eff_action        1.00 (112 calls)
  share of the present call, _dense_linear_map    0.15 (2 calls)
  share of the present call, _op_transfer_matrix  0.62 (1792 calls)
full call at k=0.7: present 14.54 s (one run, profiled), proposed 1.27 s, ratio 11.4
E present 2.7861308303 proposed 2.7861308303 exact 2.7861308303
VERDICT: BUG (BUG = equal results and the whole call at least 1.3x faster)
````
Repro, `cppdynamics/c2.py`:

````python
"""c2: one application of the tangent-space H_eff(k) of an infinite chain
(excitation_energies, excitation_gap, VUMPS cells of 1 and 2 sites) builds a
rank-4 transfer tensor (D,D,D,D) for every operator of the automaton, 3+4p on
each side for p pending channels, and applies each one once to a (D,D)
matrix: O(D^4 d) work and 16 D^4 bytes each. Contracting ket, then bra, on the
matrix is O(D^3 d) and gives the same matrix. v3 (Chain::vumps_build_GBL and
vumps_build_GBR) and "python" (_build_GBL, _build_GBR) share the shape. Here
the "python" one is patched with a lazy transfer object; v3 is timed at three
bond dimensions, for its scaling. Model: dimerized Heisenberg chain (gapped)."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
warnings.simplefilter("ignore")
import numpy as np
import dmrgpy
from dmrgpy import infinitechain, cppext
from dmrgpy.pyitensor import idmrg, idmrg_excitations as exc
print("dmrgpy from", dmrgpy.__file__)
D = int(os.environ.get("BOND", "12"))
K = 0.7


def chain(version, maxm):
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"],
                                           itensor_version=version)
    dot = lambda a, b: a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
    c = lambda i: (ic.SxC[i], ic.SyC[i], ic.SzC[i])
    r = lambda i: (ic.SxR[i], ic.SyR[i], ic.SzR[i])
    ic.set_hamiltonian(dot(c(0), c(1)) + 0.5*dot(c(1), r(0)))
    ic.gs_method, ic.maxm, ic.vumps_nrestarts = "vumps", maxm, 2
    ic.maxiter, ic.etol = 200, 1e-8
    return ic


class Lazy:
    """the transfer of (ket with M applied, bra), never formed"""
    def __init__(self, ket, bra, M=None):
        self.ket = exc._apply_op_ket(M, ket)
        self.bra = np.conj(bra)
    def right(self, rho): # sum_rR E[l,L,r,R] rho[r,R]
        l, p, r = self.ket.shape
        T = (self.ket.reshape(l*p, r) @ rho).reshape(l, -1)
        return T @ self.bra.reshape(self.bra.shape[0], -1).T
    def left(self, rho): # sum_lL rho[l,L] E[l,L,r,R]
        l, p, r = self.ket.shape
        T = (rho.T @ self.ket.reshape(l, p*r)).reshape(-1, r)
        return T.T @ self.bra.reshape(-1, self.bra.shape[2])


old = (exc._op_transfer_matrix, idmrg._apply_transfer,
       idmrg._apply_transfer_from_left)
def patch(on):
    if on:
        exc._op_transfer_matrix = lambda ket, bra, M=None: Lazy(ket, bra, M)
        idmrg._apply_transfer = lambda E, x: (
            E.right(x) if isinstance(E, Lazy) else old[1](E, x))
        idmrg._apply_transfer_from_left = lambda E, x: (
            E.left(x) if isinstance(E, Lazy) else old[2](E, x))
    else:
        (exc._op_transfer_matrix, idmrg._apply_transfer,
         idmrg._apply_transfer_from_left) = old


def best(f, m):
    ts = []
    for _ in range(m):
        t0 = time.perf_counter(); out = f(); ts.append(time.perf_counter()-t0)
    return min(ts), out


ic = chain("python", D)
t0 = time.perf_counter(); ic.gs_energy(); tgs = time.perf_counter()-t0
env = ic._get_excitation_environment()
print("python: D =", env.D, " d_g =", env.d_g, " pending channels =",
      len(env.pending), " e0 = %.10f" % ic.e0, " ground state %.1f s" % tgs)
rng = np.random.default_rng(0)
shape = (env.D*(env.d_g-1), env.D)
X = rng.normal(size=shape) + 1j*rng.normal(size=shape)
out = {}
for on in (False, True):
    patch(on)
    E_old = (env.E_RL, env.E_LR)
    if on: # the two background transfers of the resolvents, too
        env.E_RL = Lazy(env.AR, env.AL); env.E_LR = Lazy(env.AL, env.AR)
    exc._h_eff_action(K, X, env) # warm up, fills the resolvents
    ta, Y = best(lambda: exc._h_eff_action(K, X, env), 5)
    def whole():
        env.resolvent_cache.clear()
        return exc.excitation_energies(env, K, n=1)
    tw, w = best(whole, 2)
    napp = [0]
    f = exc._h_eff_action
    def counted(*a):
        napp[0] += 1; return f(*a)
    exc._h_eff_action = counted
    exc.excitation_energies(env, K, n=1)
    exc._h_eff_action = f
    out[on] = (ta, tw, Y, w)
    env.E_RL, env.E_LR = E_old
    env.resolvent_cache.clear()
    patch(False)
    print("python %-8s: one H_eff %.2f ms, %d applications = %.0f%% of "
          "excitation_energies(k), %.3f s, energy %.10f"
          % ("proposed" if on else "present", 1e3*ta, napp[0],
             100*ta*napp[0]/tw, tw, w[0]))
dY = np.max(np.abs(out[0][2]-out[1][2]))/np.max(np.abs(out[0][2]))
dw = np.max(np.abs(out[0][3]-out[1][3]))
ra, rw = out[0][0]/out[1][0], out[0][1]/out[1][1]
print("relative difference of H_eff X %.1e, of the energy %.1e" % (dY, dw))
print("speedup of one application %.2f, of the whole call %.2f" % (ra, rw))
if cppext.available(3): # timing only, not part of the verdict
    try:
        ts = []
        for m in (D//2, 3*D//4, D):
            iv = chain(3, m)
            t0 = time.perf_counter(); iv.gs_energy(); tgs = time.perf_counter()-t0
            iv.excitation_energies(0.3, n=1) # builds the environment
            t0 = time.perf_counter(); e = iv.excitation_energies(K, n=1)
            ts.append(time.perf_counter()-t0)
            print("v3: D = %2d  ground state %.2f s, excitation_energies(k) %.3f s,"
                  " energy %.8f" % (m, tgs, ts[-1], e[0]))
        print("v3 exponent between the last two D: %.1f; v3 / proposed python at "
              "D=%d: %.1f" % (np.log(ts[-1]/ts[-2])/np.log(D/(3*D//4)), D,
                              ts[-1]/out[True][1]))
    except Exception as e:
        print('v3 part failed:', type(e).__name__, str(e)[:200])
ok = dY < 1e-10 and dw < 1e-8 and rw > 1.3
print("bounds: equal within 1e-10 (H_eff X) and 1e-8 (energy), whole call "
      "at least 1.3 times faster")
print("VERDICT:", "BUG" if ok else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
python: D = 12  d_g = 4  pending channels = 3  e0 = -0.3884656126  ground state 2.6 s
python present : one H_eff 4.46 ms, 82 applications = 95% of excitation_energies(k), 0.387 s, energy 0.7550813924
python proposed: one H_eff 1.41 ms, 82 applications = 89% of excitation_energies(k), 0.130 s, energy 0.7550813924
relative difference of H_eff X 2.0e-16, of the energy 3.3e-16
speedup of one application 3.17, of the whole call 2.98
v3: D =  6  ground state 0.76 s, excitation_energies(k) 0.029 s, energy 0.75508944
v3: D =  9  ground state 3.22 s, excitation_energies(k) 0.267 s, energy 0.75508237
v3: D = 12  ground state 11.00 s, excitation_energies(k) 0.867 s, energy 0.75508133
v3 exponent between the last two D: 4.1; v3 / proposed python at D=12: 6.7
bounds: equal within 1e-10 (H_eff X) and 1e-8 (energy), whole call at least 1.3 times faster
VERDICT: BUG
````
### 62. The grouped "python" VUMPS solver forms the same rank-4 tensors in its environments: 6.96 s for 1.27 s at `maxm=30`

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `infvumps`

**Status**: FIXED in b66a3b05
(`tests/test_audit_2026_12_23_infperf.py::test_python_environments_match_the_dense_transfer_matrix`).

**Where**: `src/dmrgpy/pyitensor/vumps.py`
`_energy_density_and_source_from_left`, `_solve_left_environment` and their
mirrors.

One call of the environments is 18 times faster leg by leg, and the whole
solve 5.5 times. The numbers differ by 4.5e-15.

Repro, `infvumps/c4.py`:

````python
"""c4: optimization of the VUMPS ground state on "python" (the default solver of an
infinite chain, maxm=30 by default).

Every iteration calls _environments, which builds a dense (D,D,D,D) transfer
tensor per operator, 2(2P+1) for the energy sources plus 2 for the environment
solves, O(D^4 d) each, only to close them against a (D,D) matrix. The same
numbers come from two tensordots per operator, O(D^3 d), as
_precompute_bond_environments and vumps_ms._push_left already do. The GMRES
matvec is also O(D^4) against O(D^3 d).

Test: the same fixed number of iterations from the same seeds with the present
and the proposed functions, and one _environments call on the same tensors."""
import os, sys, time
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import infinitechain
print("dmrgpy from", dmrgpy.__file__, flush=True)

import cProfile, pstats, itertools, warnings
from dmrgpy.pyitensor import vumps, idmrg, idmrg_excitations as ie
warnings.simplefilter("ignore", RuntimeWarning)
NAMES = ["_energy_density_and_source_from_left", "_energy_density_and_source_from_right",
         "_solve_left_environment", "_solve_right_environment"]
OLD = {n: getattr(vumps, n) for n in NAMES}


def src_left(AL, W, r):
    c = AL.conj()
    s = np.tensordot(ie._apply_op_ket(ie._onsite_matrix(W), AL), c, axes=([0, 1], [0, 1]))
    for a, b in ie._pending_channels(W):
        L = np.tensordot(ie._apply_op_ket(a, AL), c, axes=([0, 1], [0, 1]))
        s = s + idmrg._apply_site_transfer_from_left(AL, b, L)
    return float(np.trace(r.conj() @ s).real), s


def src_right(AR, W, l):
    c = AR.conj()
    s = np.tensordot(ie._apply_op_ket(ie._onsite_matrix(W), AR), c, axes=([1, 2], [1, 2]))
    for a, b in ie._pending_channels(W):
        R = np.tensordot(ie._apply_op_ket(b, AR), c, axes=([1, 2], [1, 2]))
        s = s + idmrg._apply_site_transfer(AR, a, R)
    return float(np.trace(l.conj() @ s).real), s


def solve_left(AL, W, r, s, e):
    D = AL.shape[0]; I = np.eye(D, dtype=complex); rc = r.conj()
    return ie._solve_linear_map(D, lambda X: X
        - idmrg._apply_site_transfer_from_left(AL, None, X) + I*np.trace(rc @ X), s - e*I)


def solve_right(AR, W, l, s, e):
    D = AR.shape[0]; I = np.eye(D, dtype=complex); lc = l.conj()
    return ie._solve_linear_map(D, lambda X: X
        - idmrg._apply_site_transfer(AR, None, X) + I*np.trace(lc @ X), s - e*I)


NEW = dict(zip(NAMES, [src_left, src_right, solve_left, solve_right]))


def use(d):
    for n, f in d.items():
        setattr(vumps, n, f)


RNG = np.random.default_rng


def run(maxm, niter, prof=False):
    """gs_energy with all unseeded generators seeded in order"""
    cnt = itertools.count(100)
    np.random.default_rng = lambda *a, **k: RNG(*a, **k) if (a or k) else RNG(next(cnt))
    try:
        ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
        h = 0
        for A, B in [(ic.SxC, ic.SxR), (ic.SyC, ic.SyR), (ic.SzC, ic.SzR)]:
            h = h + A[0]*A[1] + 0.8*A[1]*B[0]
        ic.maxm, ic.maxiter, ic.vumps_nrestarts = maxm, niter, 1
        ic.set_hamiltonian(h)
        pr = cProfile.Profile() if prof else None
        t = time.perf_counter()
        if prof: pr.enable()
        e = ic.gs_energy()
        if prof: pr.disable()
        return time.perf_counter()-t, e, ic, pr
    finally:
        np.random.default_rng = RNG


gains, dmax, demax = [], 0.0, 0.0
for maxm, niter in [(12, 40), (30, 25)]:
    use(OLD); told, eold, ic, _ = run(maxm, niter)
    res = ic._vumps_result
    pend = ie._pending_channels(res.W)
    use(OLD); t = time.perf_counter()
    o = vumps._environments(res.AL, res.AR, res.W, pend, C=res.C); teo = time.perf_counter()-t
    use(NEW); vumps._environments(res.AL, res.AR, res.W, pend, C=res.C)
    t = time.perf_counter()
    w = vumps._environments(res.AL, res.AR, res.W, pend, C=res.C); ten = time.perf_counter()-t
    d = max(np.abs(o[0]-w[0]).max(), np.abs(o[1]-w[1]).max(), abs(o[2]-w[2]))
    use(NEW); tnew, enew, _, _ = run(maxm, niter)
    use(OLD)
    print("maxm %d, at most %d iterations per ramp step: gs_energy present %.2f s,"
          " proposed %.2f s, %.1fx; e0 %.10f / %.10f (converged %s)"
          % (maxm, niter, told, tnew, told/tnew, eold, enew, ic.converged))
    print("   one _environments call: present %.4f s, proposed %.4f s, %.1fx,"
          " max |difference| of GL, GR, e %.1e" % (teo, ten, teo/ten, d), flush=True)
    gains.append(told/tnew); dmax = max(dmax, d); demax = max(demax, abs(eold-enew))
use(OLD)
_, _, _, pr = run(24, 15, prof=True)
st = pstats.Stats(pr); tot = st.total_tt
print("profile at maxm 24, present code, total %.2f s:" % tot)
for (f, l, name), v in st.stats.items():
    if name in ("_op_transfer_matrix", "_environments", "_solve_linear_map",
                "_lanczos_ground_state", "_apply_transfer", "_apply_transfer_from_left"):
        print("   %-26s cum %.2f s, %4.0f%%, calls %d" % (name, v[3], 100*v[3]/tot, v[0]))
print("speedups", np.round(gains, 2), "| max |d e0| after the runs %.1e" % demax)
ok = dmax < 1e-8 and gains[-1] > 1.3
print("VERDICT:", "BUG" if ok else "OK",
      "(BUG here means: same environments below 1e-8 and more than 1.3x faster at maxm 30)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
maxm 12, at most 40 iterations per ramp step: gs_energy present 0.92 s, proposed 0.84 s, 1.1x; e0 -0.4135642564 / -0.4135642564 (converged False)
   one _environments call: present 0.0057 s, proposed 0.0052 s, 1.1x, max |difference| of GL, GR, e 1.1e-15
maxm 30, at most 25 iterations per ramp step: gs_energy present 6.96 s, proposed 1.27 s, 5.5x; e0 -0.4135645854 / -0.4135645854 (converged False)
   one _environments call: present 0.2301 s, proposed 0.0128 s, 18.0x, max |difference| of GL, GR, e 4.5e-15
profile at maxm 24, present code, total 1.84 s:
   _lanczos_ground_state      cum 0.43 s,   24%, calls 166
   _apply_transfer            cum 0.16 s,    9%, calls 2148
   _solve_linear_map          cum 0.47 s,   26%, calls 178
   _environments              cum 1.27 s,   69%, calls 89
   _op_transfer_matrix        cum 0.55 s,   30%, calls 1424
   _apply_transfer_from_left  cum 0.17 s,    9%, calls 2148
speedups [1.09 5.5 ] | max |d e0| after the runs 1.7e-11
VERDICT: BUG (BUG here means: same environments below 1e-8 and more than 1.3x faster at maxm 30)
````
### 63. The v3 closure of S(x,t) on an infinite chain scales as chi^6: 0.334 s per position at chi=16, 96 percent of the call

`optimization` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `cppinfinite`

**Status**: FIXED in b66a3b05. The left cap is pushed site by site through the
window
(`tests/test_audit_2026_12_23_infperf.py::test_v3_window_closure_matches_free_fermions`).

**Where**: `src/dmrgpy/mpscpp3/chain_session.h` `idmrg_close_array_chain`.

The routine multiplied transfer matrices of the double bond with each other.
The measured exponent is 6.18. The same closure pushed as a vector takes
2.0e-4 s in NumPy. For the whole call the script projects a gain of 23.7.

Repro, `cppinfinite/c1.py`:

````python
"""cppinfinite c1 (optimization): the v3 window correlator closes every S(x,t)
with idmrg_close_array_chain, which COMPOSES rank-4 transfer tensors,
O(n chi^6) per x and per time step, and then contracts both ends. Pushing the
(chi,chi) left cap through the chain is O(n chi^3 d) and the same number
("python" has done so since the 2026-09 audit, finding 8).
nt=1 runs no TDVP, so t(nt=1, nx) is linear in nx with the closure as slope."""
import os
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import sys, time
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy.infinitechain import Infinite_Spin_Chain

NW, XS = 8, [-2, -1, 0, 1, 2]

def best(f, n=3):
    ts = []
    for _ in range(n):
        t0 = time.perf_counter(); out = f(); ts.append(time.perf_counter() - t0)
    return min(ts), out

def build(maxm):
    c = Infinite_Spin_Chain(["1/2"], itensor_version=3)
    c.gs_method = "idmrg"
    c.maxm, c.cutoff, c.maxiter, c.etol = maxm, 1e-14, 40, 1e-7
    c.set_hamiltonian(c.SxC[0]*c.SxR[0] + c.SyC[0]*c.SyR[0] + c.SzC[0]*c.SzR[0])
    c.gs_energy()
    return c

def snap(c, xs, nt, maxdim):
    _, x, S = c._session3.td_dynamical_correlator_window(
        NW, "Sz", "Sz", 0.05, nt, list(xs), maxdim, 1e-10, 30, False, 0)
    return np.array(S).reshape(nt, len(xs))

# the two contraction orders on the same random arrays, n sites of (chi,d,chi)
def composed(K, B, l, r):
    E = None
    for k, b in zip(K, B):
        s = np.einsum("lsr,LsR->lLrR", k, b.conj(), optimize=True)
        E = s if E is None else np.einsum("lLrR,rRsS->lLsS", E, s, optimize=True)
    return np.einsum("lL,lLrR,rR->", l, E, r, optimize=True)

def pushed(K, B, l, r):
    X = l
    for k, b in zip(K, B):
        X = np.tensordot(np.tensordot(X, k, ([0], [0])), b.conj(), ([0, 1], [0, 1]))
    return np.sum(X*r)

rng = np.random.default_rng(1)
cr = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
chis, slope, push = [8, 12, 16, 20], [], []
dmax = 0.0
for chi in chis:
    c = build(chi)
    snap(c, [0], 1, chi)                        # warm: fixed points are cached
    nrep = 3 if chi < 20 else 1
    t1, _ = best(lambda: snap(c, [0], 1, chi), nrep)
    t5, S = best(lambda: snap(c, XS, 1, chi), nrep)
    ref = complex(c.correlator("Sz", 0, "Sz", 2))   # S(x=2,t=0) is static
    K = [cr(chi, 2, chi)/chi for _ in range(NW)]
    B = [cr(chi, 2, chi)/chi for _ in range(NW)]
    l, r = cr(chi, chi), cr(chi, chi)
    tp, a = best(lambda: pushed(K, B, l, r))
    if chi <= 16:
        b = composed(K, B, l, r); dmax = max(dmax, abs(a-b)/abs(b))
    slope.append((t5-t1)/4); push.append(tp)
    print("chi %2d  closure per x: present %.3e s, pushed (numpy) %.3e s, ratio %8.1f"
          "   |S(2,0)-static| %.1e" % (chi, slope[-1], tp, slope[-1]/tp, abs(S[0, -1]-ref)))
    if chi == 16:                               # a normal call: with TDVP steps
        nt = 3
        tt, _ = best(lambda: snap(c, XS, nt, chi), 1)
        share = nt*(len(XS)+1)*slope[-1]/tt
        new = tt - nt*(len(XS)+1)*(slope[-1]-tp)
        print("   nt=%d call at chi 16: %.3f s, closure share %.3f, projected %.3f s"
              " (%.1fx)" % (nt, tt, share, new, tt/new))
        gain = tt/new
p = np.polyfit(np.log(chis), np.log(np.maximum(slope, 1e-9)), 1)[0]
print("exponent of the present closure in chi: %.2f (6 = composed, 3 = pushed)" % p)
print("max relative difference composed vs pushed: %.1e" % dmax)
print("bound: BUG if the whole call gains >= 1.3x at chi 16 and the exponent is > 4.5")
print("VERDICT:", "BUG" if gain >= 1.3 and p > 4.5 and dmax < 1e-10 else "OK")
````
Observed:

````
<scratch>/hunt/cppinfinite/c1.py:28: RuntimeWarning: Infinite chain gs_energy: gs_method="idmrg" on n_uc=1 at maxm=8 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.7512 a
  c.gs_energy()
<scratch>/hunt/cppinfinite/c1.py:60: RuntimeWarning: Infinite chain correlator: gs_method="idmrg" on n_uc=1 at maxm=8 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.7512 
  ref = complex(c.correlator("Sz", 0, "Sz", 2))   # S(x=2,t=0) is static
<scratch>/hunt/cppinfinite/c1.py:28: RuntimeWarning: Infinite chain gs_energy: gs_method="idmrg" on n_uc=1 at maxm=12 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.8162 
  c.gs_energy()
<scratch>/hunt/cppinfinite/c1.py:60: RuntimeWarning: Infinite chain correlator: gs_method="idmrg" on n_uc=1 at maxm=12 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.8162
  ref = complex(c.correlator("Sz", 0, "Sz", 2))   # S(x=2,t=0) is static
<scratch>/hunt/cppinfinite/c1.py:28: RuntimeWarning: Infinite chain gs_energy: gs_method="idmrg" on n_uc=1 at maxm=16 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.8719 
  c.gs_energy()
<scratch>/hunt/cppinfinite/c1.py:60: RuntimeWarning: Infinite chain correlator: gs_method="idmrg" on n_uc=1 at maxm=16 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.8719
  ref = complex(c.correlator("Sz", 0, "Sz", 2))   # S(x=2,t=0) is static
<scratch>/hunt/cppinfinite/c1.py:28: RuntimeWarning: Infinite chain gs_energy: gs_method="idmrg" on n_uc=1 at maxm=20 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.9077 
  c.gs_energy()
<scratch>/hunt/cppinfinite/c1.py:60: RuntimeWarning: Infinite chain correlator: gs_method="idmrg" on n_uc=1 at maxm=20 ended on a state that is not translation invariant: the two bonds of its two-site cell have entanglement entropies 0.9077
  ref = complex(c.correlator("Sz", 0, "Sz", 2))   # S(x=2,t=0) is static
chi  8  closure per x: present 5.129e-03 s, pushed (numpy) 1.468e-04 s, ratio     34.9   |S(2,0)-static| 1.5e-16
chi 12  closure per x: present 5.229e-02 s, pushed (numpy) 1.678e-04 s, ratio    311.6   |S(2,0)-static| 2.8e-17
chi 16  closure per x: present 3.341e-01 s, pushed (numpy) 2.009e-04 s, ratio   1662.8   |S(2,0)-static| 2.6e-16
   nt=3 call at chi 16: 6.274 s, closure share 0.958, projected 0.264 s (23.7x)
chi 20  closure per x: present 1.490e+00 s, pushed (numpy) 2.430e-04 s, ratio   6131.7   |S(2,0)-static| 4.1e-17
exponent of the present closure in chi: 6.18 (6 = composed, 3 = pushed)
max relative difference composed vs pushed: 1.5e-15
bound: BUG if the whole call gains >= 1.3x at chi 16 and the exponent is > 4.5
VERDICT: BUG
````
**Reader**: the new test has one time step only. Bonds of different size are
covered by `tests/test_idmrg_window_v3.py`.

### 64. The grouped v3 VUMPS solver scales with an exponent of 6.4 in the bond dimension: 96.3 s at D=32

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `cppinfinite`

**Status**: FIXED in b66a3b05. Above D=16 no tensor of rank 4 is formed,
except when the iterative solve does not converge
(`tests/test_audit_2026_12_23_infperf.py::test_vumps_above_the_dense_size_matches_the_exact_ising_chain`).

**Where**: `src/dmrgpy/mpscpp3/chain_session.h` `vumps_build_environments`,
`vx_op_transfer_matrix`, `vumps_precompute_bond_environments`.

The script compares with the sequential solver of the same backend, which
needs 7.8 s for the same model. This is a proxy of the gain and not the gain
of the fix.

Repro, `cppinfinite/c2.py`:

````python
"""cppinfinite c2 (optimization): the grouped v3 VUMPS (cell of 1 or 2 sites,
reach 1: the default route) builds rank-4 (D,D,D,D) transfer tensors and applies
them at O(D^4) in every fixed-point and environment solve. The sequential solver
in the same file does the same maps by vms_push_left/right at O(D^3 d). Same
chain, forced onto the sequential solver by a reach-2 term of 1e-7: it carries
one automaton channel MORE, so the comparison is against the present code's
disadvantage. Fixed outer iterations, one start."""
import os
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import sys, time, warnings
sys.path.insert(0, "<src>")
warnings.simplefilter("ignore")
import numpy as np
from dmrgpy.infinitechain import Infinite_Spin_Chain

def solve(D, seq, maxiter=8):
    c = Infinite_Spin_Chain(["1/2"], itensor_version=3)
    c.gs_method = "vumps"
    c.maxm, c.maxiter, c.etol, c.niter, c.vumps_nrestarts = D, maxiter, 1e-13, 12, 1
    h = -4.0*c.SxC[0]*c.SxR[0] - 2.0*c.SzC[0]           # critical TFIM, e = -4/pi
    if seq:
        h = h + 1e-7*c.SxC[0]*c.get_operator("Sx", 0, group=2)
    c.set_hamiltonian(h)
    t0 = time.perf_counter(); e = c.gs_energy()
    return time.perf_counter() - t0, float(np.real(e))

# the identity behind the change: E applied to X == two pushes
rng = np.random.default_rng(0)
cr = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
D = 12; A, O, X = cr(D, 2, D), cr(2, 2), cr(D, D)
AO = np.einsum("io,lir->lor", O, A)
E = np.einsum("lsr,LsR->lLrR", AO, A.conj())
a = np.einsum("lL,lLrR->rR", X, E)
b = np.tensordot(np.tensordot(X, AO, ([0], [0])), A.conj(), ([0, 1], [0, 1]))
print("rank-4 vs pushed map, max relative difference %.1e" % (abs(a-b).max()/abs(a).max()))

solve(4, False); solve(4, True)
T0 = time.perf_counter()
Ds, tg, ts = [20, 24, 32], [], []
for D in Ds:
    nrep = 2 if D < 32 and time.perf_counter()-T0 < 30 else 1
    rg = [solve(D, False) for _ in range(nrep)]
    rs = [solve(D, True) for _ in range(nrep)]
    tg.append(min(r[0] for r in rg)); ts.append(min(r[0] for r in rs))
    eg, es = min(r[1] for r in rg), min(r[1] for r in rs)
    print("D %2d  grouped %.3f s  sequential %.3f s  ratio %.2f   e+4/pi: %.2e %.2e"
          "   one rank-4 tensor %.0f MB" % (D, tg[-1], ts[-1], tg[-1]/ts[-1],
                                         eg+4/np.pi, es+4/np.pi, 16*D**4/1e6))
s = lambda t: np.polyfit(np.log(Ds), np.log(t), 1)[0]
print("exponent in D: grouped %.2f, sequential %.2f" % (s(tg), s(ts)))
print("bound: BUG if grouped/sequential >= 1.3 at the largest D and grows with D")
r = [x/y for x, y in zip(tg, ts)]
print("VERDICT:", "BUG" if r[-1] >= 1.3 and r[-1] > r[0] else "OK")
````
Observed:

````
rank-4 vs pushed map, max relative difference 5.2e-16
D 20  grouped 4.807 s  sequential 1.883 s  ratio 2.55   e+4/pi: 1.39e-05 1.49e-05   one rank-4 tensor 3 MB
D 24  grouped 13.056 s  sequential 3.571 s  ratio 3.66   e+4/pi: 1.59e-05 1.65e-05   one rank-4 tensor 5 MB
D 32  grouped 96.261 s  sequential 7.755 s  ratio 12.41   e+4/pi: 1.82e-05 2.05e-05   one rank-4 tensor 17 MB
exponent in D: grouped 6.43, sequential 2.98
bound: BUG if grouped/sequential >= 1.3 at the largest D and grows with D
VERDICT: BUG
````
### 65. The v3 iDMRG keeps matrices of size chi^2 by chi^2: its memory goes from 104 to 259 MB between chi=24 and 48, and the time is 27.9 s for 1.4 s on "python"

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `cppinfinite`

**Status**: FIXED in b66a3b05. The site tensors are kept, and a dense matrix
is formed only for chi^2 up to 64
(`tests/test_audit_2026_12_23_infperf.py::test_v3_idmrg_static_observables_match_free_fermions`).

**Where**: `src/dmrgpy/mpscpp3/chain_session.h` `ic_transfer`,
`ic_canonicalize_cell`, `ic_build_cache`, `iw_build_cache`.

"python" already had this shape, and its memory stays at 95 to 103 MB.

Repro, `cppinfinite/c3.py`:

````python
"""cppinfinite c3 (optimization, memory): the v3 iDMRG unit cell machinery keeps
transfer matrices as dense chi^2 x chi^2 arrays: two in ic_canonicalize_cell at
the end of every solve, two more kept by ic_build_cache at the first vev or
correlator. "python" carries the site tensors instead (_TransferChain, 2026-09
audit finding 20). One process per point, peak RSS; the Heisenberg chain."""
import os, sys, subprocess
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
CHILD = r'''
import sys, time, resource, warnings
sys.path.insert(0, "<src>")
warnings.simplefilter("ignore")
import numpy as np
from dmrgpy.infinitechain import Infinite_Spin_Chain
ver, chi, maxiter = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ver = 3 if ver == "3" else ver
rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024.
c = Infinite_Spin_Chain(["1/2"], itensor_version=ver)
c.gs_method = "idmrg"
c.maxm, c.cutoff, c.maxiter, c.etol = chi, 1e-16, maxiter, 1e-14
c.set_hamiltonian(c.SxC[0]*c.SxR[0] + c.SyC[0]*c.SyR[0] + c.SzC[0]*c.SzR[0])
r0 = rss(); t0 = time.perf_counter(); e = c.gs_energy(); t1 = time.perf_counter(); r1 = rss()
z = c.correlator("Sz", 0, "Sz", 1); t2 = time.perf_counter(); r2 = rss()
print(r0, r1, r2, t1-t0, t2-t1, float(np.real(e)), float(np.real(z)))
'''
def run(ver, chi, maxiter=30):
    out = subprocess.run([sys.executable, "-c", CHILD, str(ver), str(chi), str(maxiter)],
                         capture_output=True, text=True)
    if out.returncode:
        print(out.stderr[-1500:]); raise SystemExit("child failed")
    return [float(x) for x in out.stdout.split()[-7:]]
res = {}
for ver, chi in ((3, 24), (3, 36), (3, 48), ("python", 24), ("python", 48)):
    r = res[ver, chi] = run(ver, chi)
    print("%-6s chi %2d  RSS MB: start %.0f, after gs %.0f, after correlator %.0f |"
          " gs %.2f s, first correlator %.2f s | e %.7f  <SzSz(1)> %.7f"
          % ((ver, chi) + tuple(r)))
grow = lambda v: res[v, 48][2] - res[v, 24][2]
one = 16*48**4/1e6
print("one chi^2 x chi^2 matrix at chi 48: %.0f MB; the two site tensors: %.2f MB"
      % (one, 2*16*2*48**2/1e6))
print("growth of the peak from chi 24 to 48: v3 %.0f MB, python %.0f MB"
      % (grow(3), grow("python")))
print("bound: BUG if v3 grows by at least 2 such matrices and python by less than one")
print("VERDICT:", "BUG" if grow(3) >= 1.8*one and grow("python") < one else "OK")
````
Observed:

````
3      chi 24  RSS MB: start 84, after gs 104, after correlator 104 | gs 2.27 s, first correlator 0.00 s | e -0.4430949  <SzSz(1)> -0.1369294
3      chi 36  RSS MB: start 84, after gs 147, after correlator 147 | gs 7.43 s, first correlator 0.00 s | e -0.4430975  <SzSz(1)> -0.1377074
3      chi 48  RSS MB: start 84, after gs 259, after correlator 259 | gs 27.93 s, first correlator 0.01 s | e -0.4430979  <SzSz(1)> -0.1380365
python chi 24  RSS MB: start 84, after gs 95, after correlator 95 | gs 0.40 s, first correlator 0.00 s | e -0.4430949  <SzSz(1)> -0.1369297
python chi 48  RSS MB: start 84, after gs 103, after correlator 103 | gs 1.41 s, first correlator 0.00 s | e -0.4430979  <SzSz(1)> -0.1380374
one chi^2 x chi^2 matrix at chi 48: 85 MB; the two site tensors: 0.15 MB
growth of the peak from chi 24 to 48: v3 155 MB, python 8 MB
bound: BUG if v3 grows by at least 2 such matrices and python by less than one
VERDICT: BUG
````
### 66. The four-point tensor on v3 folds one tuple at a time: 8.5 s for 0.48 s on 7 spinful sites

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lenses `cppground`, `cppdynamics`

**Status**: FIXED in c590604e. On v3, `ctmode="batched"` is the default for a
chain of one fermionic site type. It exports the site tensors of the state and
uses the batched engine of "python". The tests came with fad37cef
(`tests/test_audit_2026_12_23_esrent.py::test_v3_four_point_tensor_of_free_fermions`,
`::test_v3_four_point_tensor_is_that_of_the_cpp_routes`).

**Where**: `src/dmrgpy/entropytk/correlationentropy.py`
`_four_correlation_tensor_default_ctmode`; v3 `four_correlation_tensor_sweep`
and `four_correlation_tensor_fold`.

The gain is 10.6 to 27.1 on 8 to 16 spinless sites, and 17.7 to 20.7 on 7
native spinful sites. On 3 sites it is 1.2. The tensors differ by at most
1.2e-14.

Repro, `cppground/c1.py`:

````python
"""c1 (optimization): on itensor_version=3, the default backend,
wf.get_four_correlation_tensor() takes the C++ "sweep" (spinless sites) or
"fold" (native spinful sites). The sweep folds one environment per
(a,b,c,d) leaf and refolds the whole span of every repeated-index tuple; the
fold refolds the span of every tuple. The batched engine of "python"
(pyitensor/fourpoint.py) needs only the site arrays, which v3 exports.
PROPOSED: export the arrays, run that engine, same tensor.
Checks: max difference against the present route, for a unit state, a state
of norm 1.3, a conserved sector and native spinful sites; and against
single vevs, one MPO per tuple (wf.aMb)."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
warnings.simplefilter("ignore")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import fermionchain, cppext, mpsinterop
from dmrgpy.entropytk import correlationentropy as ce
from dmrgpy.pyitensor.chain import Chain as PChain
assert cppext.available(3), "needs the compiled v3 extension"

TOL = 1e-10      # bound on the difference of the two routes
GAIN = 1.3       # smallest speedup that counts


def proposed(wf):
    """The tensor of a v3 state by the batched engine on its site arrays
    (QN blocks are made dense by the export)."""
    ch = wf.MBO
    pch = PChain([int(s) for s in ch.sites])
    psi = pch.mps_from_site_arrays(mpsinterop.export_arrays(wf))
    return pch.four_correlation_tensor_batched(
        psi, ce._single_factor_modes(ch.Cdag), ce._single_factor_modes(ch.C))


def spinless(n, maxm, sector=None):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
    h = sum(np.exp(0.4j)*fc.Cdag[i]*fc.C[i+1] for i in range(n-1))
    h = h + h.get_dagger()
    h = h + sum(1.0*(fc.N[i]-0.5)*(fc.N[i+1]-0.5) for i in range(n-1))
    h = h + sum(0.2*(-1)**i*fc.N[i] for i in range(n))
    fc.maxm, fc.nsweeps = maxm, 8
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


def native(n, maxm):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=3)
    h = 0
    for i in range(n-1):
        h = h + (0.9+0.2j)*fc.Cdagup[i]*fc.Cup[i+1]
        h = h + (0.9+0.2j)*fc.Cdagdn[i]*fc.Cdn[i+1]
    for i in range(n):
        h = h + 1.3*(fc.Nup[i]-.5)*(fc.Ndn[i]-.5)
    h = h + h.get_dagger() + 0.3*(fc.Nup[0]-fc.Ndn[0])
    fc.maxm, fc.nsweeps = maxm, 8
    fc.set_hamiltonian(h)
    return fc


def best(f, reps):
    ts = []
    for _ in range(reps):
        t = time.perf_counter()
        out = f()
        ts.append(time.perf_counter()-t)
    return min(ts), np.asarray(out)


ok, gains, times = True, {}, {}


def compare(label, wf, reps=3):
    global ok
    ctmode = ce._four_correlation_tensor_default_ctmode(wf)
    t0, T0 = best(lambda: wf.get_four_correlation_tensor(), reps)
    t1, T1 = best(lambda: proposed(wf), 3)
    d = np.max(np.abs(T0-T1))
    ok = ok and d < TOL
    gains[label], times[label] = t0/t1, t0
    print("%-26s present (%s) %8.3f s   proposed %7.3f s   gain %6.1f   "
          "max diff %.1e   max|T| %.2f"
          % (label, ctmode, t0, t1, t0/t1, d, np.max(np.abs(T0))), flush=True)
    return T0, T1


# warm up (imports, the cached combinations)
w = spinless(5, 10).get_gs()
w.get_four_correlation_tensor(); proposed(w)

wf = spinless(8, 20).get_gs()
T0, T1 = compare("spinless n=8", wf)
# third route: one MPO per tuple, on random tuples, repeated indices included
rng = np.random.default_rng(1)
C, Cd = wf.MBO.C, wf.MBO.Cdag
dev = [0., 0.]
for _ in range(25):
    i, j, k, l = (int(x) for x in rng.integers(0, 8, 4))
    ref = wf.aMb((Cd[i]*C[j])*(Cd[k]*C[l]), wf)
    dev = [max(dev[0], abs(T0[i, j, k, l]-ref)),
           max(dev[1], abs(T1[i, j, k, l]-ref))]
print("against one MPO per tuple (25 tuples): present %.1e  proposed %.1e"
      % tuple(dev))
ok = ok and max(dev) < 1e-8
compare("spinless n=8, norm 1.3", 1.3*wf, reps=1)
compare("spinless n=8, Nf=4 sector", spinless(8, 20, dict(Nf=4)).get_gs(), 1)
compare("spinless n=12", spinless(12, 20).get_gs())
fc = spinless(16, 20)
t = time.perf_counter(); wf = fc.get_gs()
print("ground state n=16: %.3f s (for scale)" % (time.perf_counter()-t))
compare("spinless n=16", wf, reps=2)
# share of the call that is the C++ session method
t = time.perf_counter()
fc._session.four_correlation_tensor_sweep(wf.cpp_handle, True)
ts = time.perf_counter()-t
print("share of the C++ sweep in the public call, n=16: %.2f"
      % min(1., ts/times["spinless n=16"]))
compare("native spinful 4 sites", native(4, 30).get_gs())
compare("native spinful 7 sites", native(7, 30).get_gs(), reps=1)

big = [gains["spinless n=12"], gains["spinless n=16"],
       gains["native spinful 7 sites"]]
print("smallest gain at the larger sizes: %.1f (bound %.1f)"
      % (min(big), GAIN))
print("same tensor on both routes (diff < %.0e): %s" % (TOL, ok))
confirmed = ok and min(big) >= GAIN
print("optimization confirmed:", confirmed)
print("VERDICT:", "BUG" if confirmed else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
spinless n=8               present (sweep)    0.252 s   proposed   0.015 s   gain   16.7   max diff 6.6e-15   max|T| 0.69
against one MPO per tuple (25 tuples): present 1.1e-16  proposed 1.2e-15
spinless n=8, norm 1.3     present (sweep)    0.274 s   proposed   0.015 s   gain   18.2   max diff 1.2e-14   max|T| 1.17
spinless n=8, Nf=4 sector  present (sweep)    0.237 s   proposed   0.015 s   gain   15.7   max diff 8.4e-15   max|T| 0.69
spinless n=12              present (sweep)    1.745 s   proposed   0.165 s   gain   10.6   max diff 4.9e-15   max|T| 0.71
ground state n=16: 0.534 s (for scale)
spinless n=16              present (sweep)    6.568 s   proposed   0.250 s   gain   26.3   max diff 5.6e-15   max|T| 0.71
share of the C++ sweep in the public call, n=16: 1.00
native spinful 4 sites     present (fold)    0.253 s   proposed   0.076 s   gain    3.3   max diff 1.2e-15   max|T| 0.75
native spinful 7 sites     present (fold)    8.462 s   proposed   0.479 s   gain   17.7   max diff 2.5e-15   max|T| 0.85
smallest gain at the larger sizes: 10.6 (bound 1.3)
same tensor on both routes (diff < 1e-10): True
optimization confirmed: True
VERDICT: BUG
````
Repro, `cppdynamics/c1.py`:

````python
"""c1: the four-point tensor <Cdag_i C_j Cdag_k C_l> on itensor_version=3.
Present default: Chain::four_correlation_tensor_fold on native spinful sites
(every tuple folds its sites from scratch) and four_correlation_tensor_sweep
on spinless ones (the repeated-index tuples and the last operator of every
distinct tuple are folds too). Proposed: read the site arrays of the v3 state
(mpsinterop.export_arrays) and run the batched kernel that "python" already
has (pyitensor/fourpoint.py). Same tensor, checked entry by entry, and both
against the vev of a few tuples (one MPO each). A sector state is included."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
import numpy as np
import dmrgpy
from dmrgpy import fermionchain, mpsinterop, cppext
from dmrgpy.entropytk import correlationentropy as ce
print("dmrgpy from", dmrgpy.__file__)
if not cppext.available(3):
    print("v3 extension not available"); print("VERDICT: OK"); sys.exit()


def proposed(wf):
    """the batched kernel on the exported arrays of a v3 state"""
    from dmrgpy.pyitensor.chain import Chain as PChain
    from dmrgpy.pyitensor.fourpoint import four_correlation_tensor_batched
    MBO = wf.MBO
    pc = PChain([int(s) for s in MBO.sites])
    psi = pc.mps_from_site_arrays(
        [np.asarray(a) for a in mpsinterop.export_arrays(wf)])
    return four_correlation_tensor_batched(pc, psi,
        ce._single_factor_modes(MBO.Cdag), ce._single_factor_modes(MBO.C))


def best(f, m):
    ts = []
    for _ in range(m):
        t0 = time.perf_counter(); out = f(); ts.append(time.perf_counter()-t0)
    return min(ts), out


def spinful(n):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=3)
    h = 0
    for i in range(n-1):
        for s in (0, 1):
            h = h + (1.0+0.2j)*fc.Cdag[2*i+s]*fc.C[2*i+2+s]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 2.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5)
        h = h + 0.15*(i+1)*(fc.Nup[i]-fc.Ndn[i])
    return fc, h


def spinless(n, sector=False):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
    h = 0
    for i in range(n-1):
        h = h + (1.0+0.2j)*fc.Cdag[i]*fc.C[i+1]
    h = h + h.get_dagger()
    for i in range(n-1):
        h = h + 0.7*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    if sector: fc.set_conserved_sector(Nf=n//2)
    return fc, h


rows, ok = [], True
cases = [("spinful native", spinful(3), 3), ("spinful native", spinful(5), 3),
         ("spinful native", spinful(7), 2),
         ("spinless", spinless(8), 3), ("spinless", spinless(14), 2),
         ("spinless Nf=4", spinless(8, True), 2)]
proposed_warm = False
rng = np.random.default_rng(0)
for name, (fc, h), m in cases:
    try:
        fc.maxm, fc.nsweeps = 20, 6
        fc.set_hamiltonian(h)
        t0 = time.perf_counter(); wf = fc.get_gs(); tgs = time.perf_counter()-t0
        if not proposed_warm: proposed(wf); proposed_warm = True
        mode = ce._four_correlation_tensor_default_ctmode(wf)
        told, T0 = best(lambda: wf.get_four_correlation_tensor(), m)
        tnew, T1 = best(lambda: proposed(wf), m)
        diff = np.max(np.abs(T0-T1))
        nm, ref = len(fc.C), 0.
        for _ in range(4): # independent: one vev per tuple
            i, j, k, l = [int(x) for x in rng.integers(0, nm, 4)]
            v = fc.vev(fc.Cdag[i]*fc.C[j]*fc.Cdag[k]*fc.C[l])
            ref = max(ref, abs(v-T1[i, j, k, l]))
        print("%-15s sites %2d modes %2d default %-6s gs %6.2f s | present %8.3f s"
              "  proposed %8.3f s  ratio %6.1f | max diff %.1e  vs vev %.1e"
              % (name, len(fc.sites), nm, mode, tgs, told, tnew, told/tnew,
                 diff, ref))
        ok = ok and diff < 1e-9 and ref < 1e-8
        rows.append((nm, told/tnew))
    except Exception as e: # one failed case does not hide the others
        print(name, 'failed:', type(e).__name__, str(e)[:200])
        ok = False
print("results equal within 1e-9 (tensor) and 1e-8 (vev):", ok)
big = [r for nm, r in rows if nm >= 10]
print("ratio at 10 modes and more:", np.round(big, 2), "(bound 1.3)")
print("VERDICT:", "BUG" if ok and big and min(big) > 1.3 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
spinful native  sites  3 modes  6 default fold   gs   0.05 s | present    0.061 s  proposed    0.050 s  ratio    1.2 | max diff 1.0e-15  vs vev 3.8e-17
spinful native  sites  5 modes 10 default fold   gs   0.12 s | present    0.838 s  proposed    0.103 s  ratio    8.1 | max diff 2.2e-15  vs vev 9.8e-17
spinful native  sites  7 modes 14 default fold   gs   0.46 s | present    5.391 s  proposed    0.260 s  ratio   20.7 | max diff 3.4e-15  vs vev 3.6e-16
spinless        sites  8 modes  8 default sweep  gs   0.08 s | present    0.253 s  proposed    0.016 s  ratio   15.9 | max diff 9.4e-16  vs vev 6.6e-17
spinless        sites 14 modes 14 default sweep  gs   0.30 s | present    3.253 s  proposed    0.120 s  ratio   27.1 | max diff 3.6e-15  vs vev 4.5e-16
spinless Nf=4   sites  8 modes  8 default sweep  gs   0.32 s | present    0.234 s  proposed    0.014 s  ratio   16.2 | max diff 2.4e-15  vs vev 2.6e-16
results equal within 1e-9 (tensor) and 1e-8 (vev): True
ratio at 10 modes and more: [ 8.13 20.71 27.05] (bound 1.3)
VERDICT: BUG
````
**Reader**: the first test did not see which route runs. It now also checks
that the default is the batched one.

### 67. `get_kondo_spectrum(mode="DMRG", submode="TASK")` at T=0 loses two thirds of dI/dV at exactly eV=0: 0.386 for 1.159 on a truncated doublet

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `kondo`

**Status**: FIXED in a4eec895. The window that counts a pole as elastic
follows the energy spread of the state
(`taskkondo.zero_window`), and a pole that the solve does not resolve is
warned. NUMBERS CHANGE at and next to eV=0 for a truncated state
(`tests/test_audit_2026_12_23_kondotk.py::test_zero_bias_of_a_truncated_doublet`,
`::test_a_field_that_the_solve_resolves_keeps_its_splitting`,
`::test_which_poles_are_partners`).

**Where**: `src/dmrgpy/kondospectrumtk/taskkondo.py`
`TaskKondoSpectrum.__init__`.

The chain has 9 sites, so its ground state is a doublet. At `maxm=10` the
partner state comes out 1.5e-9 eV above the ground state. The window for zero
energy was 5.7e-12, which assumes a state exact to rounding. The partner is
then an inelastic pole, and at T=0 its step is open at any finite bias but not
at zero. The point at eV=0 is off by 0.64 to 0.68 in all 6 runs, with no
warning, while the points at 1e-6 are right. After the fix the review ran 16
cases, and the point at zero is off by 5.5e-6 or less.

Repro, `kondo/c1.py`:

````python
"""c1: get_kondo_spectrum(mode="DMRG", submode="TASK", T=0) on a doublet ground
state (odd chain) at a truncated bond dimension. The degenerate partner of the
state comes out of the Ritz solve at +-1e-9 eV and not at 0, above the snapping
window of TaskKondoSpectrum (1e-9 of the bandwidth, about 1e-11 eV). Theta0 is
then 0 or 1 for the elastic spin flips in BOTH tunnelling directions instead of
1/2 and 1/2, so the point eV=0 (the Kondo peak) is off by order one, while the
points at +-1 microeV next to it are right. n_gs=2 does not repair it, although
the T>0 guard of the same class has the rule that would (manifold_window).
Reference: mode="ED" (9 sites) and the curve at +-1 microeV (15 sites): on ED
the value at 0 and at 1 microeV agree to (1 microeV/Gamma0)^2, about 4e-4."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext
from dmrgpy.kondospectrumtk import conductance
from dmrgpy.kondospectrumtk.taskkondo import TaskKondoSpectrum
print("dmrgpy from", dmrgpy.__file__)

EV = np.array([-1e-3, -1e-6, 0., 1e-6, 1e-3])
KW = dict(site=0, Jrho_s=-0.1, U=0., T=0., omega0=20e-3, Gamma0=5e-5, order=3)


def odd_chain(n, maxm, version, delta=1.):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + 1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                      + delta*sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = maxm, 20
    return sc


def task(sc, n_gs):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, y = sc.get_kondo_spectrum(EV, mode="DMRG", submode="TASK", nkry=60,
                                     n_gs=n_gs, **KW)
    texts = [str(r.message) for r in rec if issubclass(r.category, RuntimeWarning)]
    return y, sum("below it, so the state" in t for t in texts), len(texts)


def snapped(sc, window):
    """The sums on the chain's current state with every Ritz energy within
    window of zero set to 0 (the proposed repair)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ks = TaskKondoSpectrum(sc, 0, nkry=60)
    near = np.sort(ks.e[1:][np.abs(ks.e[1:]) < window])
    width = np.max(np.abs(ks.e))
    ks.e[np.abs(ks.e) < window] = 0.
    y = (conductance.second_order_dIdV(ks, EV)
         + conductance.third_order_kondo_dIdV(ks, EV, KW["Jrho_s"], omega0=KW["omega0"],
                                              Gamma0=KW["Gamma0"]))
    return y, near, width


t0 = time.time()
bad = []
print("dI/dV at eV = -1e-3, -1e-6, 0, 1e-6, 1e-3 eV")
for label, delta, n_gs, tries in (("Heisenberg", 1., 2, 2), ("Heisenberg", 1., 1, 2),
                                  ("XXZ delta=0.8", 0.8, 2, 2)):
    for k in range(tries):
        sc = odd_chain(9, 10, "python", delta)
        _, ed = sc.get_kondo_spectrum(EV, mode="ED", **KW)
        y, below, nw = task(sc, n_gs)
        off0 = abs(y[2] - ed[2])/abs(ed[2])
        off1 = max(abs(y[1] - ed[1])/abs(ed[1]), abs(y[3] - ed[3])/abs(ed[3]))
        ys, near, width = snapped(sc, 1e-3*KW["Gamma0"])
        print("9 sites maxm 10 %s n_gs=%d run %d" % (label, n_gs, k))
        print("   ED  ", np.round(ed, 5))
        print("   TASK", np.round(y, 5), " off at 0: %.2e, at +-1e-6: %.2e" % (off0, off1))
        print("   poles next to zero (eV):", near, "; snapping window %.1e" % (1e-9*width))
        print("   state of the chain, those poles set to 0:", np.round(ys, 5))
        print("   warnings %d, of them 'the state is not the ground state': %d" % (nw, below))
        if n_gs == 2 or delta == 1.: # one member of an SU(2) doublet is the average
            bad.append((off0 > 0.05 and off1 < 0.02, nw == 0))
version = 3 if cppext.available(3) else "python"
sc = odd_chain(15, 30, version)
y, below, nw = task(sc, 1)
mid = 0.5*(y[1] + y[3])
print("15 sites maxm 30 backend %s n_gs=1: %s, off at 0 from its neighbours %.2e, "
      "warnings %d (below: %d)" % (version, np.round(y, 5), abs(y[2] - mid)/abs(mid), nw, below))
ys, near, width = snapped(sc, 1e-3*KW["Gamma0"])
print("   poles next to zero (eV):", near, "; snapped:", np.round(ys, 5))
print("time %.0f s" % (time.time() - t0))
print("runs with a wrong zero-bias point: %d of %d, silent ones: %d"
      % (sum(b for b, _ in bad), len(bad), sum(b and s for b, s in bad)))
print("bound: off by more than 5% at eV=0 and by less than 2% one microeV away")
print("VERDICT: BUG" if any(b for b, _ in bad) else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
dI/dV at eV = -1e-3, -1e-6, 0, 1e-6, 1e-3 eV
9 sites maxm 10 Heisenberg n_gs=2 run 0
   ED   [4.90788 1.15863 1.15864 1.15863 4.90788]
   TASK [4.90813 1.15859 0.38619 1.15859 4.90813]  off at 0: 6.67e-01, at +-1e-6: 3.82e-05
   poles next to zero (eV): [1.54548319e-09] ; snapping window 5.7e-12
   state of the chain, those poles set to 0: [4.90807 1.15861 1.15861 1.15861 4.90807]
   warnings 0, of them 'the state is not the ground state': 0
9 sites maxm 10 Heisenberg n_gs=2 run 1
   ED   [4.90788 1.15863 1.15864 1.15863 4.90788]
   TASK [4.90808 1.1586  0.38621 1.1586  4.90808]  off at 0: 6.67e-01, at +-1e-6: 2.60e-05
   poles next to zero (eV): [1.54542512e-09] ; snapping window 5.7e-12
   state of the chain, those poles set to 0: [4.90807 1.15861 1.15861 1.15861 4.90807]
   warnings 0, of them 'the state is not the ground state': 0
9 sites maxm 10 Heisenberg n_gs=1 run 0
   ED   [4.90788 1.15863 1.15864 1.15863 4.90788]
   TASK [4.90807 1.15861 0.38621 1.15861 4.90807]  off at 0: 6.67e-01, at +-1e-6: 2.19e-05
   poles next to zero (eV): [1.5459342e-09] ; snapping window 5.7e-12
   state of the chain, those poles set to 0: [4.90807 1.15861 1.15861 1.15861 4.90807]
   warnings 0, of them 'the state is not the ground state': 0
9 sites maxm 10 Heisenberg n_gs=1 run 1
   ED   [4.90788 1.15863 1.15864 1.15863 4.90788]
   TASK [4.90807 1.15861 0.38621 1.15861 4.90807]  off at 0: 6.67e-01, at +-1e-6: 2.20e-05
   poles next to zero (eV): [1.54534504e-09] ; snapping window 5.7e-12
   state of the chain, those poles set to 0: [4.90807 1.15861 1.15861 1.15861 4.90807]
   warnings 0, of them 'the state is not the ground state': 0
9 sites maxm 10 XXZ delta=0.8 n_gs=2 run 0
   ED   [4.89984 1.16763 1.16763 1.16763 4.89984]
   TASK [4.90011 1.1676  0.41581 1.1676  4.90011]  off at 0: 6.44e-01, at +-1e-6: 2.06e-05
   poles next to zero (eV): [1.62940582e-09] ; snapping window 5.3e-12
   state of the chain, those poles set to 0: [4.90009 1.1676  1.16761 1.1676  4.90009]
   warnings 0, of them 'the state is not the ground state': 0
9 sites maxm 10 XXZ delta=0.8 n_gs=2 run 1
   ED   [4.89984 1.16763 1.16763 1.16763 4.89984]
   TASK [4.90005 1.1676  0.37722 1.1676  4.90005]  off at 0: 6.77e-01, at +-1e-6: 2.10e-05
   poles next to zero (eV): [1.53531261e-09] ; snapping window 5.3e-12
   state of the chain, those poles set to 0: [4.90007 1.1676  1.16761 1.1676  4.90007]
   warnings 0, of them 'the state is not the ground state': 0
15 sites maxm 30 backend 3 n_gs=1: [4.43202 0.57808 0.57808 0.57808 4.43202], off at 0 from its neighbours 3.79e-06, warnings 1 (below: 0)
   poles next to zero (eV): [0.] ; snapped: [4.43202 0.57808 0.57808 0.57808 4.43202]
time 15 s
runs with a wrong zero-bias point: 6 of 6, silent ones: 6
bound: off by more than 5% at eV=0 and by less than 2% one microeV away
VERDICT: BUG
````
**Reader**: a Hamiltonian given as an MPO would have raised in the new code,
which has no list of terms to read there
(`::test_the_doublet_of_an_mpo_hamiltonian`).

### 68. The Kondo dI/dV evaluates both signs of the bias: 1.8 to 1.9 times the time that is needed

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `kondo`

**Status**: FIXED in a4eec895 (`conductance.folded_dIdV`)
(`::test_sums_over_the_distinct_biases`).

**Where**: `src/dmrgpy/kondospectrumtk/conductance.py` `second_order_dIdV`,
`third_order_kondo_dIdV`, `third_order_potential_dIdV`.

The second order and the Kondo term are even in the bias, and the potential
term is odd. A symmetric grid needs only one sign. The curves move by
2.3e-15 or less.

Repro, `kondo/c2.py`:

````python
"""c2: every sum of conductance.py is even in the bias (second order, Kondo
term) or odd (potential term), because both tunnelling directions are summed,
g(eV) +- g(-eV). On a bias grid that is symmetric about zero, the usual one,
each |eV| is therefore evaluated twice. Proposed: evaluate the distinct |eV|
only (equal up to 8 eps of the largest one, since np.linspace(-a,a,n) is not
symmetric to the last bit) and copy the result back with its parity."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.kondospectrumtk import conductance
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)

ORIG = {k: getattr(conductance, k) for k in
        ("second_order_dIdV", "third_order_kondo_dIdV", "third_order_potential_dIdV")}
SPENT = [0.]


def fold(eVs):
    """(distinct |eV|, index of each bias in them)"""
    a = np.abs(np.asarray(eVs, dtype=float))
    o = np.argsort(a, kind="stable")
    s = a[o]
    new = np.concatenate([[True], np.diff(s) > 8*np.finfo(float).eps*s[-1]])
    inv = np.empty(len(a), dtype=int)
    inv[o] = np.cumsum(new) - 1
    return s[new], inv


def folded(name, odd):
    f = ORIG[name]
    def g(ks, eVs, *a, **k):
        t0 = time.perf_counter()
        v, inv = fold(eVs)
        y = f(ks, v, *a, **k)[inv]
        if odd: y = np.sign(eVs)*y
        SPENT[0] += time.perf_counter() - t0
        return y
    return g


def timed(name):
    f = ORIG[name]
    def g(*a, **k):
        t0 = time.perf_counter()
        y = f(*a, **k)
        SPENT[0] += time.perf_counter() - t0
        return y
    return g


def install(new):
    for name in ORIG:
        setattr(conductance, name, folded(name, name == "third_order_potential_dIdV")
                if new else timed(name))


def chain(n, field):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        J = 1e-3*(1. + 0.3*np.cos(i))
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        if field == "z": h = h + 2e-4*sc.Sz[i]
        if field == "xz":
            h = h + 2e-4*(np.cos(2*np.pi*i/3)*sc.Sx[i] + np.sin(2*np.pi*i/3)*sc.Sz[i])
    sc.set_hamiltonian(h)
    return sc


EV = np.linspace(-4e-3, 4e-3, 121)
print("grid of %d biases: %d distinct |eV| to the bit, %d to rounding"
      % (len(EV), len(np.unique(np.abs(EV))), len(fold(EV)[0])))
CASES = [("ED, 8 spins, field along z (blocks), 4 K", 8, "z", dict(T=4., mode="ED"), 2),
         ("ED, 9 spins, field along z (blocks), T=0", 9, "z", dict(T=0., mode="ED"), 2),
         ("ED, 7 spins, field in xz (dense), 4 K", 7, "xz", dict(T=4., mode="ED"), 2),
         ("KRYLOV, 8 spins, field in xz, 0.7 K, nkry 60", 8, "xz",
          dict(T=0.7, mode="ED", submode="KRYLOV", nkry=60), 1)]
gains, moved = [], []
for label, n, field, kw, reps in CASES:
    sc = chain(n, field)
    kw = dict(site=0, Jrho_s=-0.08, U=0.3, omega0=20e-3, Gamma0=5e-5, order=3, **kw)
    res = {}
    install(False)
    sc.get_kondo_spectrum(EV[::12], **kw) # warm up: eigh, F table, numba
    for new in (False, True):
        install(new)
        best = None
        for _ in range(reps):
            SPENT[0] = 0.
            t0 = time.perf_counter()
            y = sc.get_kondo_spectrum(EV, **kw)[1]
            t = time.perf_counter() - t0
            if best is None or t < best[0]: best = (t, SPENT[0], y)
        res[new] = best
    old, neu = res[False], res[True]
    d = np.max(np.abs(old[2] - neu[2]))/np.max(np.abs(old[2]))
    gains.append(old[0]/neu[0]); moved.append(d)
    print("%s: call %.2f s old, %.2f s new (%.2fx); share of the sums in the old "
          "call %.2f; curve moved %.1e of the peak"
          % (label, old[0], neu[0], old[0]/neu[0], old[1]/old[0], d), flush=True)
print("bound: gain of the whole call above 1.3 in at least two cases, every curve "
      "moved below 1e-12")
print("VERDICT: BUG" if sum(g > 1.3 for g in gains) >= 2 and max(moved) < 1e-12
      else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
grid of 121 biases: 88 distinct |eV| to the bit, 61 to rounding
ED, 8 spins, field along z (blocks), 4 K: call 1.67 s old, 0.91 s new (1.85x); share of the sums in the old call 0.98; curve moved 2.0e-16 of the peak
ED, 9 spins, field along z (blocks), T=0: call 0.37 s old, 0.20 s new (1.83x); share of the sums in the old call 0.95; curve moved 1.9e-16 of the peak
ED, 7 spins, field in xz (dense), 4 K: call 0.82 s old, 0.44 s new (1.84x); share of the sums in the old call 1.00; curve moved 3.1e-16 of the peak
KRYLOV, 8 spins, field in xz, 0.7 K, nkry 60: call 1.34 s old, 0.69 s new (1.93x); share of the sums in the old call 0.85; curve moved 2.3e-15 of the peak
bound: gain of the whole call above 1.3 in at least two cases, every curve moved below 1e-12
VERDICT: BUG
````
### 69. The leading-log flow is solved again for energies that are equal up to rounding: 175 energies for 121

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `kondo`

**Status**: FIXED in a4eec895 (`conductance.distinct_energies`)
(`::test_leading_log_flow_over_the_distinct_energies`).

**Where**: `src/dmrgpy/kondospectrumtk/leadinglog.py` `tip_vertex`.

The gain is 1.46 and 1.34 on the two cases, and the curves move by 4.6e-13
and 2.5e-11.

Repro, `kondo/c3.py`:

````python
"""c3: leadinglog.tip_vertex removes the repeated incoming energies of a
symmetric bias grid with np.unique ("a symmetric bias grid asks for each energy
twice"), but np.unique compares to the last bit and np.linspace(-a,a,n) is not
symmetric to the last bit, so most energies are still integrated twice.
Proposed: the same step with energies equal up to 8 eps of the largest one."""
import os, sys, time, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.kondospectrumtk import leadinglog
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)

OLD = leadinglog.tip_vertex
FLOW = leadinglog._joint_flow
COUNT = [0, 0.]


def unique_close(x):
    o = np.argsort(x, kind="stable")
    s = x[o]
    new = np.concatenate([[True], np.diff(s) > 8*np.finfo(float).eps*np.max(np.abs(s))])
    inv = np.empty(len(x), dtype=int)
    inv[o] = np.cumsum(new) - 1
    return s[new], inv


def new_tip_vertex(ks, omegas, Us, Jrho_s, omega0=20e-3, Gamma0=5e-6, rtol=1e-10,
                   atol=1e-14, pole_threshold=1.0, cols=None, kernel=None,
                   onshell_kernel=None, sz_blocks=None):
    omegas = np.asarray(omegas, dtype=float)
    w, inv = unique_close(omegas)
    # the energies handed on are distinct, so the np.unique inside keeps them
    A, info = OLD(ks, w, 0., Jrho_s, omega0=omega0, Gamma0=Gamma0, rtol=rtol, atol=atol,
                  pole_threshold=pole_threshold, cols=cols, kernel=kernel,
                  onshell_kernel=onshell_kernel, sz_blocks=sz_blocks)
    A = A[inv]
    cols = np.arange(len(ks.e)) if cols is None else np.asarray(cols, dtype=int)
    Us = np.broadcast_to(np.asarray(Us, dtype=float), omegas.shape)
    A[:, 0, cols, np.arange(len(cols))] += Us[:, None]
    return A, info


def counted_flow(ks, omegas, *a, **k):
    COUNT[0] = len(omegas)
    t0 = time.perf_counter()
    out = FLOW(ks, omegas, *a, **k)
    COUNT[1] += time.perf_counter() - t0
    return out


leadinglog._joint_flow = counted_flow
for a, n in ((1., 21), (4e-3, 61), (5e-3, 101), (4e-3, 121), (6e-3, 241)):
    v = np.linspace(-a, a, n)
    om = np.concatenate([v, -v])
    print("linspace(-%g,%g,%d): %d energies, np.unique keeps %d, equal to rounding %d"
          % (a, a, n, len(om), len(np.unique(om)), len(unique_close(om)[0])))


def chain(n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        J = 1e-3*(1. + 0.3*np.cos(i))
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        h = h + 3e-4*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


gains, moved = [], []
for label, n, T, npts, reps in (("6 spins, T=0", 6, 0., 121, 2), ("5 spins, 1 K", 5, 1., 61, 2)):
    sc = chain(n)
    EV = np.linspace(-4e-3, 4e-3, npts)
    kw = dict(site=0, Jrho_s=-0.05, U=0.2, T=T, omega0=20e-3, Gamma0=5e-5,
              order="LL", mode="ED")
    sc.get_kondo_spectrum(EV[::20], **kw) # warm up: numba, eigh
    res = {}
    for new in (False, True):
        leadinglog.tip_vertex = new_tip_vertex if new else OLD
        best = None
        for _ in range(reps):
            COUNT[1] = 0.
            t0 = time.perf_counter()
            y = sc.get_kondo_spectrum(EV, **kw)[1]
            t = time.perf_counter() - t0
            if best is None or t < best[0]: best = (t, COUNT[1], COUNT[0], y)
        res[new] = best
    o, w = res[False], res[True]
    d = np.nanmax(np.abs(o[3] - w[3]))/np.nanmax(np.abs(o[3]))
    same_nan = np.array_equal(np.isnan(o[3]), np.isnan(w[3]))
    gains.append(o[0]/w[0]); moved.append(d if same_nan else np.inf)
    print("%s, %d biases: call %.2f s old (%d energies), %.2f s new (%d energies), "
          "%.2fx; share of the flow %.2f; curve moved %.1e of the peak"
          % (label, npts, o[0], o[2], w[0], w[2], o[0]/w[0], o[1]/o[0], d), flush=True)
print("bound: gain of the whole call above 1.3 in one case, curves moved below 1e-9 "
      "(the flow has rtol 1e-10)")
print("VERDICT: BUG" if max(gains) > 1.3 and max(moved) < 1e-9 else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
linspace(-1,1,21): 42 energies, np.unique keeps 35, equal to rounding 21
linspace(-0.004,0.004,61): 122 energies, np.unique keeps 91, equal to rounding 61
linspace(-0.005,0.005,101): 202 energies, np.unique keeps 155, equal to rounding 101
linspace(-0.004,0.004,121): 242 energies, np.unique keeps 175, equal to rounding 121
linspace(-0.006,0.006,241): 482 energies, np.unique keeps 365, equal to rounding 241
6 spins, T=0, 121 biases: call 2.28 s old (175 energies), 1.56 s new (121 energies), 1.46x; share of the flow 1.00; curve moved 4.6e-13 of the peak
5 spins, 1 K, 61 biases: call 6.18 s old (91 energies), 4.63 s new (61 energies), 1.34x; share of the flow 0.95; curve moved 2.5e-11 of the peak
bound: gain of the whole call above 1.3 in one case, curves moved below 1e-9 (the flow has rtol 1e-10)
VERDICT: BUG
````
### 70. The ESR rate equation is solved on pairs of states: 36 s for 1.3 s at 8 spins and 400 frequencies

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `esr`

**Status**: FIXED in fad37cef (`Lines.solve_states`). The code takes the
cheaper of the two forms at each frequency (`lineshape.PAIR_COST`). NUMBERS
CHANGE at the level of the solver, 1.1e-9 of the peak in the DC signal and up
to 3.5e-8 in the homodyne signal in the runs of the script, and 3.0e-7 and
4.4e-7 between each form and the default in the review
(`tests/test_audit_2026_12_23_esrent.py::test_both_forms_of_the_rate_equation_are_the_dense_null_vector`).

**Where**: `src/dmrgpy/esrtk/lineshape.py` `Lines.K`, `Lines.solve`,
`Lines.signal`.

The driven transitions close to the frequency form a low-rank change of the
rate matrix. Their number grows with the pairs of states, while the matrix
only has the size of the states. The gain per frequency is 3.3, 5.8, 16.5 and
29 at 5, 6, 7 and 8 spins. The review found no wrong choice between the two
forms in its table.

Repro, `esr/c2.py`:

````python
"""c2 (optimization): lineshape.Lines.signal solves, at every frequency, a
linear system on the PAIRS of states whose saturation parameter is above
SAT_TOL, and forms the matrices K(near, far) and K(far, near) of all the
other pairs. The number of pairs grows as M^2 for M kept states. The same
steady state is one M x M solve: with R1 = R - pi 1^T (block by block, the
matrix rates.resolvent inverts) and L(w) = A diag(w) A^T,

    (L(w) - R1) p = p0,   y_p = p_u - p_l,   dc = D^T G L(w) p.

It also drops the SAT_TOL approximation. Example: spins 1/2 coupled by
exchanges of the order of the Zeeman energy at 1.2 K, mode="ED", defaults
(every state is kept). Reference: null vector of the dense R - L."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain
from dmrgpy.esrtk import lineshape, spectrum

HP = 4.135667696e-6


def fast_signal(self, f, vrf_over_vdc=0., phase=0.):
    f = np.asarray(f, dtype=float)
    dc, hom = np.zeros(len(f)), np.zeros(len(f))
    if self.npairs == 0: return dc, hom
    M = self.spec.dim
    R1 = self.R.copy()
    for b in np.unique(self.labels):
        idx = np.flatnonzero(self.labels == b)
        pb = self.p0[idx]
        if np.sum(pb) > 0.: pi = pb/np.sum(pb)
        else:
            pi = np.zeros(len(idx)); pi[np.argmin(self.spec.e[idx])] = 1.
        R1[np.ix_(idx, idx)] -= np.outer(pi, np.ones(len(idx)))
    u, l = self.u, self.l
    ph = np.exp(1j*phase)
    pref = 0.5*self.Omega**2*self.v2*self.gam
    di = np.arange(M)
    for i, fi in enumerate(f):
        dw = 2.*np.pi*fi - self.w_p
        w = pref/(dw**2 + self.gam**2)
        A = -R1
        A[u, l] -= w
        A[l, u] -= w
        A[di, di] += (np.bincount(u, w, minlength=M)
                      + np.bincount(l, w, minlength=M))
        p = np.linalg.solve(A, self.p0)
        y = p[u] - p[l]
        dc[i] = np.sum(w*y*self.d)
        if vrf_over_vdc != 0.:
            rho = -0.5*self.Omega*self.Vul*y/(dw + 1j*self.gam)
            rho = rho*lineshape.homodyne_taper(dw, self.T2, self.hom_unit)
            hom[i] = vrf_over_vdc*np.real(ph*np.sum(rho*self.Dlu))
    return dc, hom


def dense_dc(L, fi):
    """the null vector of the dense R - L(w), one row replaced by sum p"""
    M = L.spec.dim
    dw = 2.*np.pi*fi - L.w_p
    w = 0.5*L.Omega**2*L.v2*L.gam/(dw**2 + L.gam**2)
    A = np.array(L.R)
    for q in range(L.npairs):
        a, b = L.u[q], L.l[q]
        A[a, a] -= w[q]; A[b, b] -= w[q]; A[a, b] += w[q]; A[b, a] += w[q]
    A[0] = 1.
    b = np.zeros(M); b[0] = 1.
    p = np.linalg.solve(A, b)
    return np.dot(p - L.p0, np.real(np.diag(L.spec.D)))


old = lineshape.Lines.signal
state = {}


def timed(fun):
    def wrapped(self, *a, **k):
        state["lines"] = self
        t = time.perf_counter()
        out = fun(self, *a, **k)
        state["t"] = time.perf_counter() - t
        return out
    return wrapped


gains, ref_old, ref_new = [], [], []
last = 0. # measured time per frequency of the old route
for n, nf in ((5, 200), (6, 100), (7, 12), (8, 4)):
    if n == 8 and 40.*last*nf > 60.: # M doubles: at most about 32x per point
        print("n=8 skipped, the old route would take too long"); break
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n - 1):
        h = h + (15. + 1.3*i)*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                               + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n): h = h + (20. + 0.37*i)*sc.Sz[i]
    h = h + 2.*sc.Sz[0] + 0.5*sc.Sx[0]
    sc.set_hamiltonian(HP*h)
    f = np.linspace(10., 30., nf)
    kw = dict(tip=[0.6, 0., 0.8], T=1.2, T1=100., T2=50., f_ref=20.,
              rabi=1e-3, vrf_over_vdc=0.3, phase=0.4, return_parts=True)
    if n >= 7: # few frequencies: the ends of the window and strong lines
        lineshape.Lines.signal = fast_signal
        po = sc.get_esr_spectrum(np.array([10., 30.]), return_poles=True,
                                 **kw)[3]
        x = np.asarray(po["frequency"])
        s = np.abs(np.asarray(po["weight"])*np.asarray(po["form_factor"])
                   * np.asarray(po["population_difference"]))
        s = s*((x > 10.) & (x < 30.))
        f = np.sort(np.append(x[np.argsort(-s)[:nf - 2]], [10., 30.]))
    res, tim, tot = {}, {}, {}
    for name, fun, rep in (("old", old, 1 if n > 7 else 2),
                           ("new", fast_signal, 3)):
        lineshape.Lines.signal = timed(fun)
        best, full = 1e99, 1e99
        for _ in range(rep):
            t = time.perf_counter()
            res[name] = sc.get_esr_spectrum(f, **kw)[2]
            full = min(full, time.perf_counter() - t)
            best = min(best, state["t"])
        tim[name], tot[name] = best, full
    L = state["lines"]
    s = np.array([np.sum(-0.5*L.Omega**2*L.v2*L.gam*L.Kdiag
                         / ((2*np.pi*x - L.w_p)**2 + L.gam**2)
                         > lineshape.SAT_TOL) for x in f])
    pk = np.max(np.abs(res["old"]["dc"]))
    ph = np.max(np.abs(res["old"]["homodyne"]))
    d1 = np.max(np.abs(res["old"]["dc"] - res["new"]["dc"]))/pk
    d2 = np.max(np.abs(res["old"]["homodyne"] - res["new"]["homodyne"]))/ph
    q = np.unique(np.linspace(0, nf - 1, 4).astype(int))
    ref = np.array([dense_dc(L, f[a]) for a in q])
    eo = np.max(np.abs(res["old"]["dc"][q] - ref))/pk
    en = np.max(np.abs(res["new"]["dc"][q] - ref))/pk
    print("n=%d: %d states kept, %d driven pairs, near pairs %d to %d"
          % (n, L.spec.dim, L.npairs, s.min(), s.max()))
    print("   signal per frequency: old %.3f ms, new %.3f ms, factor %.1f"
          % (1e3*tim["old"]/nf, 1e3*tim["new"]/nf, tim["old"]/tim["new"]))
    rest = tot["new"] - tim["new"]
    print("   the rest of the call %.3f s; at 400 frequencies signal is "
          "%.0f%% of the old call; the call goes from %.2f to %.2f s"
          % (rest, 100*tim["old"]/nf*400/(tim["old"]/nf*400 + rest),
             tim["old"]/nf*400 + rest, tim["new"]/nf*400 + rest))
    print("   max |old - new| / peak: dc %.2e, homodyne %.2e; off the dense "
          "null vector: old %.2e, new %.2e" % (d1, d2, eo, en), flush=True)
    gains.append((tim["old"]/nf*400 + rest)/(tim["new"]/nf*400 + rest))
    ref_new.append(en); ref_old.append(eo)
    last = tim["old"]/nf
lineshape.Lines.signal = old
print("old route, off the dense null vector: %.2e of the peak at most "
      "(docs/development.md states 1e-8 at strong drive; the far-far "
      "coupling is dropped)" % max(ref_old))
print("bound: whole call at 400 frequencies at least 1.3x faster on the "
      "largest chain run, new route within 1e-8 of the dense null vector")
ok = gains[-1] >= 1.3 and max(ref_new) < 1e-8
print("VERDICT:", "BUG" if ok else "OK", "(BUG = the gain is real)")
````
Observed:

````
<scratch>/hunt/esr/c2.py:124: ExperimentalWarning: get_esr_spectrum() is experimental (capability 'esr.spectrum'): its validation tests (ED on two models and a second MPS backend at a larger size) are not written down yet, so check its resu
  res[name] = sc.get_esr_spectrum(f, **kw)[2]
dmrgpy from <src>/dmrgpy/__init__.py
n=5: 32 states kept, 370 driven pairs, near pairs 0 to 17
   signal per frequency: old 0.296 ms, new 0.090 ms, factor 3.3
   the rest of the call 0.010 s; at 400 frequencies signal is 92% of the old call; the call goes from 0.13 to 0.05 s
   max |old - new| / peak: dc 1.14e-09, homodyne 8.96e-09; off the dense null vector: old 1.44e-10, new 5.21e-12
n=6: 64 states kept, 1447 driven pairs, near pairs 0 to 36
   signal per frequency: old 1.076 ms, new 0.185 ms, factor 5.8
   the rest of the call 0.012 s; at 400 frequencies signal is 97% of the old call; the call goes from 0.44 to 0.09 s
   max |old - new| / peak: dc 4.92e-10, homodyne 3.51e-08; off the dense null vector: old 2.76e-10, new 4.56e-12
n=7: 128 states kept, 5682 driven pairs, near pairs 6 to 58
   signal per frequency: old 10.384 ms, new 0.631 ms, factor 16.5
   the rest of the call 0.019 s; at 400 frequencies signal is 100% of the old call; the call goes from 4.17 to 0.27 s
   max |old - new| / peak: dc 8.49e-10, homodyne 1.38e-08; off the dense null vector: old 4.22e-10, new 1.12e-11
n=8: 256 states kept, 22231 driven pairs, near pairs 14 to 72
   signal per frequency: old 89.925 ms, new 3.102 ms, factor 29.0
   the rest of the call 0.058 s; at 400 frequencies signal is 100% of the old call; the call goes from 36.03 to 1.30 s
   max |old - new| / peak: dc 7.16e-10, homodyne 2.61e-08; off the dense null vector: old 6.85e-10, new 3.04e-11
old route, off the dense null vector: 6.85e-10 of the peak at most (docs/development.md states 1e-8 at strong drive; the far-far coupling is dropped)
bound: whole call at 400 frequencies at least 1.3x faster on the largest chain run, new route within 1e-8 of the dense null vector
VERDICT: BUG (BUG = the gain is real)
````
### 71. `submode="SECTOR"` solves the unconstrained ground state again for every site: 39 solves in a sweep of 14 sites, 95 percent of the time of the later sites

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `esr`

**Status**: FIXED in fad37cef. The measured charges are kept with the solved
sectors (`sectordc._SectorCache.charges`) and dropped with them
(`::test_the_reference_sector_is_solved_once_and_follows_the_hamiltonian`).

**Where**: `src/dmrgpy/sectordc.py` `_quantum_numbers`, `_measure_charge`.

The solve only finds the number of particles and the spin of the reference
sector. The sweep goes from 66.4 to 45.1 s, and the sites after the first one
from 21.3 to 1.65 s.

Repro, `esr/c3.py`:

````python
"""c3 (optimization): a site sweep of the sector spectral functions solves the
unconstrained ground state again at every sector_poles call when no sector
is set on the chain: _prepare makes a new clone (which carries no ground
state) and _measure_charge reads the charge on it, before the cache of
sector states is looked at. The states themselves are cached, so after the
first site this solve is most of the cost. Proposed: keep the measured
reference with the key of the reference state (_reference_key without the
sector). Heisenberg chain, S(w) at every site; both sweeps read the same
cached sector states, so the poles must be equal."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import warnings
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain, sectordc, cppext
backend = 3 if cppext.available(3) else "python"
n, nex = (14, 6) if backend == 3 else (10, 4)
sc = spinchain.Spin_Chain([2]*n, itensor_version=backend)
sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                       + sc.Sz[i]*sc.Sz[i+1] for i in range(n - 1)))
sc.maxm = 40
present = sectordc._measure_charge
stat = dict(calls=0, t=0.)


def counted(self, clone, name):
    t = time.perf_counter()
    out = present(self, clone, name)
    stat["calls"] += 1; stat["t"] += time.perf_counter() - t
    return out


memo = {}


def cached(self, clone, name):
    # the reference key of the module, with no sector in it, plus the name
    key = (sectordc._reference_key(self, {}), name)
    if key not in memo: memo[key] = counted(self, clone, name)
    return memo[key]


def sweep(sites):
    t = time.perf_counter()
    out = [sc.get_spin_spectral_function(i=i, nex=nex, quiet=True,
                                         return_poles=True)[2] for i in sites]
    return time.perf_counter() - t, out


warnings.simplefilter("ignore")
sectordc._measure_charge = counted
t0, _ = sweep([0]) # fills the cache of sector states
c0, m0 = stat["calls"], stat["t"]
print("%s, n=%d: first site %.2f s, %d unconstrained solves in it, %.2f s"
      % (backend, n, t0, c0, m0), flush=True)
stat.update(calls=0, t=0.)
t1, old = sweep(range(1, n))
c1, m1 = stat["calls"], stat["t"]
print("present code, the other %d sites: %.2f s, %d unconstrained solves, "
      "%.2f s = %.0f%% of it" % (n - 1, t1, c1, m1, 100*m1/t1), flush=True)
sectordc._measure_charge = cached
stat.update(calls=0, t=0.)
t2, new = sweep(range(1, n))
print("reference kept, the same sites: %.2f s, %d unconstrained solves"
      % (t2, stat["calls"]))
diff = 0.
for a, b in zip(old, new):
    for k in ("pm", "mp", "zz"):
        for q in ("energies", "weights"):
            diff = max(diff, np.max(np.abs(np.asarray(a["channels"][k][q])
                                           - np.asarray(b["channels"][k][q]))))
sectordc._measure_charge = present
whole_old, whole_new = t0 + t1, t0 - m0*(c0 - 1)/max(c0, 1) + t2 - stat["t"]
print("whole sweep over %d sites: %.2f s now, %.2f s with the reference "
      "kept, factor %.2f; max difference of poles and weights %.2e"
      % (n, whole_old, whole_new, whole_old/whole_new, diff))
print("bound: factor >= 1.3 on the whole sweep and difference < 1e-10")
print("VERDICT:", "BUG" if whole_old/whole_new >= 1.3 and diff < 1e-10
      else "OK", "(BUG = the gain is real)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
3, n=14: first site 45.07 s, 3 unconstrained solves in it, 1.51 s
present code, the other 13 sites: 21.33 s, 39 unconstrained solves, 20.26 s = 95% of it
reference kept, the same sites: 1.65 s, 1 unconstrained solves
whole sweep over 14 sites: 66.40 s now, 45.10 s with the reference kept, factor 1.47; max difference of poles and weights 0.00e+00
bound: factor >= 1.3 on the whole sweep and difference < 1e-10
VERDICT: BUG (BUG = the gain is real)
````
### 72. `get_correlation_entropy_density` has one entry per mode on native spinful chains and in the Nambu basis: 8 entries for 4 sites

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `gaussian`

**Status**: FIXED in fad37cef, with the ED side in c590604e. There is one entry
per physical site on every fermionic chain, in both bases and for ED states.
NUMBERS CHANGE, in shape and in value of each entry
(`::test_the_entropy_density_of_electrons_has_one_entry_per_site`).

**Where**: `src/dmrgpy/entanglement.py` `get_correlation_entropy_density`.

The interleaved chain already added its two spins. The native chain did not,
and in the Nambu basis the electron and hole halves were not added. The sum
over all entries was right, so a check of the total does not find it. Read as
a site profile, the entries are off by up to 0.35 in the electron basis.

Repro, `gaussian/c1.py`:

````python
"""c1: get_correlation_entropy_density is the correlation entropy resolved by
site (docs/guide/entanglement.md). The up and down modes are folded only when
type(chain) is Spinful_Fermionic_Chain, so on Spinful_Fermionic_Chain_Native
the array has 2n entries, entry i being a mode and not site i, and with
basis="Nambu" the particle and the hole half come one after the other, each
with half of the entropy of the site. ED on both classes, the same Hubbard H."""
import os, sys
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import fermionchain
n = 4


def solved(cls):
    fc = cls(n)
    h = 0
    for i in range(n-1):
        h = h + (1 + 0.3*i)*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + h.get_dagger()
    for i in range(n):
        h = h + (1.0 + i)*fc.Nup[i]*fc.Ndn[i] - 0.5*(1 + i)*(fc.Nup[i] + fc.Ndn[i])
        h = h + 0.05*(i + 1)*(fc.Nup[i] - fc.Ndn[i])
    fc.set_hamiltonian(h)
    return fc, fc.get_gs(mode="ED")


a, wa = solved(fermionchain.Spinful_Fermionic_Chain)
b, wb = solved(fermionchain.Spinful_Fermionic_Chain_Native)


def dens(fc, wf, **kw):
    from dmrgpy import entanglement
    return np.array(entanglement.get_correlation_entropy_density(fc, wf=wf, **kw))


# reference built here: s_k |u_ik|^2 of <c+_i c_j>, summed over the two spins
cm = np.array(a.get_correlation_matrix(wf=wa))
nu, u = np.linalg.eigh(cm)
nu = np.clip(nu, 1e-12, 1 - 1e-12)
m = np.abs(u)**2 @ (-(nu*np.log(nu) + (1-nu)*np.log(1-nu)))
ref = m[0::2] + m[1::2]
print("reference per site          ", np.round(ref, 6), "sum", ref.sum())
out = {}
for lab, d in (("interleaved", dens(a, wa)), ("native", dens(b, wb)),
               ("interleaved Nambu", dens(a, wa, basis="Nambu")),
               ("native Nambu", dens(b, wb, basis="Nambu"))):
    out[lab] = d
    err = np.max(np.abs(d[:n] - ref))
    print("%-18s %2d entries, first %d:" % (lab, len(d), n), np.round(d[:n], 6),
          "sum of all %.6f, error of entry i as site i %.3e" % (d.sum(), err))
fold = out["native"][0::2] + out["native"][1::2] if len(out["native"]) == 2*n \
    else out["native"]
print("native folded by hand, error", np.max(np.abs(fold - ref)))
bad = np.max(np.abs(out["interleaved"] - ref)) < 1e-8 and (
    len(out["native"]) != n or np.max(np.abs(out["native"] - ref)) > 1e-3)
print("bound: the interleaved chain gives the reference to 1e-8, the native one "
      "does not have one entry per site")
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
reference per site           [0.317091 0.232157 0.381328 0.467093] sum 1.3976701349704215
interleaved         4 entries, first 4: [0.317091 0.232157 0.381328 0.467093] sum of all 1.397670, error of entry i as site i 6.106e-15
native              8 entries, first 4: [0.158546 0.158546 0.116079 0.116079] sum of all 1.397670, error of entry i as site i 3.510e-01
interleaved Nambu   8 entries, first 4: [0.158546 0.116079 0.190664 0.233547] sum of all 1.397670, error of entry i as site i 2.335e-01
native Nambu       16 entries, first 4: [0.079273 0.079273 0.058039 0.058039] sum of all 1.397670, error of entry i as site i 4.091e-01
native folded by hand, error 6.106226635438361e-15
bound: the interleaved chain gives the reference to 1e-8, the native one does not have one entry per site
VERDICT: BUG
````
**Reader**: the route of an ED state still had one entry per mode after the
first fix, and it was corrected.

## Findings of hunt 4

### 73. `cluster_poles` at T=4e-3 next to a Coulomb step loses the upper Hubbard line: weight 0.0007 for 0.1996, sum 0.80 for 1, with `converged` True

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgcluster`

**Status**: PARTIAL in 6ff77cec. The joined poles of a tip must add up to 1
within `JOINED_WEIGHT_TOL=0.05`. If not, `converged` is False and a warning
names the charge sectors that are missing. The spectrum itself is not
corrected, since TASK on a thermal mixture of heads is not built
(`tests/test_audit_2026_12_23_clusternrg.py::test_the_joined_weight_shows_the_lines_of_the_other_charge`).

**Where**: `src/dmrgpy/nrgclustermps.py` `_phase_a`, `_join_poles`,
`_phase_b`, `_tip_task_run`.

Above the join the spectrum comes from TASK on the lowest state of the head
alone. Next to a Coulomb step a second charge state is 0.004 above it, and at
this temperature it is occupied. Its lines are at high energy, so they are not
in the tail and not in TASK. The sum rule was set to 1 for each tip and never
compared with the poles.

Repro, `nrgcluster/c1.py`:

````python
"""nrgcluster c1: the head route takes every energy above w_join from TASK on
ONE state, the lowest state of the head. When two charge states of the
cluster lie within T of each other (a level near a Coulomb step, Gamma < T),
the upper Hubbard line has the weight of the thermal <n_dn>, which the ground
state of the head does not hold: the line is missing and the joined poles do
not add up to the sum rule 1. T is far below w_join/Lambda, the documented
condition, and nothing warns. Reference: the exact-shell route (impurity_poles) on the same
chain, and the thermal occupation of the isolated level.
Model: one level, eps, U = 0.6, D = 0.5, Gamma = 1e-4."""
import warnings
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral

U, GAMMA, D, N, NH, K0 = 0.6, 1e-4, 0.5, 24, 6, 2
TIP = {"o0": 0}


def level(eps):
    def h(fc, pos):
        p = pos[0]
        return eps*(fc.Nup[p] + fc.Ndn[p]) + U*fc.Nup[p]*fc.Ndn[p]
    return h


def exact(eps, T):
    a, Z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    cu, cd = np.kron(a, np.eye(2)), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    E, F, ops = nrgspectral.dense_cluster_blocks(
        eps*(nu + nd) + U*nu @ nd, [cu], [cd], v=[1.0], tips=TIP)
    st = nrgspectral.fermion_impurity_shell(E, F, ops)
    return nrgspectral.impurity_poles(st, GAMMA, n=N, D=D, keep=300, T=T)


def upper(r):
    om, wt = r.by_operator["o0_up"]
    return float(np.sum(wt[(om > 0.45) & (om < 0.75)])), float(np.sum(wt))


bad = False
rows = [("near step, T = 4e-3", 4e-3, 4e-3, True),
        ("control, T = 4e-5", 4e-3, 4e-5, False)]
for name, eps, T, info in rows:
    np.random.seed(0)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        out = ncm.cluster_poles(level(eps), [1.0], GAMMA, TIP, nh=NH, k0=K0,
                                n=N, D=D, maxm=32, nsweeps=10, keep=300, T=T,
                                itensor_version="python", info=info)
    r, inf = out if info else (out, None)
    x = exact(eps, T)
    (u1, t1), (u0, t0) = upper(r), upper(x)
    es = np.array([-0.1, eps + U])
    A1 = nrgspectral.curve(es, *r.by_operator["o0_up"], T=T, b=0.3,
                           omega_N=r.tail.omega_n[-1])
    A0 = nrgspectral.curve(es, *x.by_operator["o0_up"], T=T, b=0.3,
                           omega_N=x.omega_n[-1])
    print("\n%s: eps %g, head sector %s, fade from %.3g to %.3g, T/lower "
          "edge %.3g" % (name, eps, r.sector, r.w_join/r.window,
                         r.w_join*r.window, T/(r.w_join/r.window)))
    print("  scan energies above the head:", {k: round(e - r.head_energy, 5)
                                              for k, e in
                                              r.head_scan["lowest"].items()})
    if T > 0:
        z = np.exp(-eps/T)
        print("  isolated level: thermal <n_dn> = %.4f" % (z/(1 + 2*z)))
    print("  weight of the upper Hubbard line: head route %.4f, exact shell "
          "%.4f" % (u1, u0))
    print("  sum of all weights (sum rule 1):  head route %.4f, exact shell "
          "%.4f" % (t1, t0))
    print("  A at eps + U: head route %.4f, exact shell %.4f" % (A1[1], A0[1]))
    if inf is not None:
        print("  converged %s, basis_change %.3g, handover_change %.3g, "
              "task_missing %s" % (inf["converged"],
                                   inf["basis_change"]["max"],
                                   inf["handover_change"]["max"],
                                   inf["task_missing"]))
    for w in wl:
        if "Experimental" not in w.category.__name__:
            print("  warning:", str(w.message)[:170])
    if T == 4e-3:
        bad = abs(u1 - u0) > 0.05
print("\nbound: at T = 4e-3 the weight of the upper line is off by more than "
      "0.05 of the sum rule")
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
<scratch>/hunt/nrgcluster/c1.py:29: ExperimentalWarning: dense_cluster_blocks() is experimental (capability 'stm.nrg_cluster'): its validation tests (ED on two models and a second MPS backend at a larger size) are not written down yet, so c
  E, F, ops = nrgspectral.dense_cluster_blocks(

near step, T = 4e-3: eps 0.004, head sector {'Nf': 6, 'Sz': 0}, fade from 0.104 to 0.416, T/lower edge 0.0385
  scan energies above the head: {(5, 1): 0.05968, (6, 0): 0.0, (7, 1): 0.00407, (8, 0): 0.06364}
  isolated level: thermal <n_dn> = 0.2119
  weight of the upper Hubbard line: head route 0.0007, exact shell 0.1996
  sum of all weights (sum rule 1):  head route 0.8017, exact shell 1.0000
  A at eps + U: head route 0.0020, exact shell 0.5775
  converged True, basis_change 0.0172, handover_change 0.00179, task_missing {'o0_up': 3.3306690738754696e-15}
  warning: the DMRG ground state did not converge: the energy changed by 1.45e-06 over the last of 10 sweeps, above 1e-09 of the energy scale of H (4.03); the energy and state are r
  warning: the DMRG ground state did not converge: the energy changed by 1.16e-07 over the last of 10 sweeps, above 1e-09 of the energy scale of H (4.03); the energy and state are r

control, T = 4e-5: eps 0.004, head sector {'Nf': 6, 'Sz': 0}, fade from 0.104 to 0.416, T/lower edge 0.000385
  scan energies above the head: {(5, 1): 0.05968, (6, 0): 0.0, (7, 1): 0.00407, (8, 0): 0.06364}
  isolated level: thermal <n_dn> = 0.0000
  weight of the upper Hubbard line: head route 0.0007, exact shell 0.0070
  sum of all weights (sum rule 1):  head route 0.9937, exact shell 1.0000
  A at eps + U: head route 0.0020, exact shell 0.0196
  warning: the DMRG ground state did not converge: the energy changed by 1.45e-06 over the last of 10 sweeps, above 1e-09 of the energy scale of H (4.03); the energy and state are r
  warning: the DMRG ground state did not converge: the energy changed by 1.16e-07 over the last of 10 sweeps, above 1e-09 of the energy scale of H (4.03); the energy and state are r

bound: at T = 4e-3 the weight of the upper line is off by more than 0.05 of the sum rule
VERDICT: BUG
````
**Reader**: the warning named the sector of the head itself, and it was
corrected. The bound is not calibrated. In the review, the joined weight of a
head at T=0 is off by 0.183 at `maxm=32` and by 0.035 at `maxm=64`.

### 74. The certificates of the cluster spectra are read on a grid that ends at twice the largest hopping: with U=2 the peak they divide by is 0.27 for 0.49

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `nrgcluster`

**Status**: FIXED in 6ff77cec. The grid gets points up to the largest pole
(`_reach_poles`). NUMBERS CHANGE in `basis_change` and `handover_change` when
lines lie above the band
(`::test_the_certificates_read_the_lines_above_the_band`).

**Where**: `src/dmrgpy/nrgclustermps.py` `_check_grid`.

With U=2 the grid ends at 0.545, and 0.95 of the weight is above it. Then
`basis_change` is 0.036 where the full grid gives 0.020. No certificate
changes side of its bound there. The script prints BUG because of its control
row, where `handover_change` is 0.0440 on one grid and 0.0523 on the other.
This difference comes from the density of the grid, and it stays.

Repro, `nrgcluster/c2.py`:

````python
"""nrgcluster c2: the default energies of the certificates of the cluster
route end at twice the largest Wilson hopping (about 1.09 D), also when the
lines of the cluster lie above the band of the metal. basis_change is then
measured in units of a peak that is only the tail of the real line, and it
does not see the energies where the curve sits. cluster_didv cannot change
this grid (its own es is the bias grid). Same head, same half head: the
certificate with the default es and with an es that covers the poles."""
import warnings
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral, wilsonchain

D, GAMMA, NH, K0, N, TIP = 0.5, 0.05, 5, 1, 20, {"o0": 0}
EPS, T_ = wilsonchain.wilson_chain(N, Lambda=2.0, band=(-D, D), z=0.0,
                                   mesh="zp")
TDH = nrgspectral.bath_hopping(GAMMA, D=D)


def dimer(U, t):
    def h(fc, pos):
        out = t*ncm._hop(fc, pos[0], pos[1])
        for p in pos:
            out = out + U*fc.Nup[p]*fc.Ndn[p] - 0.5*U*(fc.Nup[p] + fc.Ndn[p])
        return out
    return h


bad = []
for name, U, t, maxm in [("lines inside the band (control)", 0.4, 0.2, 16),
                         ("U = 2", 2.0, 0.4, 16), ("U = 2", 2.0, 0.4, 32)]:
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fc = ncm.cluster_head_chain(dimer(U, t), [1.0, 0.0], TDH, EPS[:NH],
                                    T_[:NH - 1], itensor_version="python",
                                    maxm=maxm, nsweeps=8)
        c, _ = ncm.sector_state(fc, 2 + NH)
        kw = dict(wilson=(EPS, T_), keep=200, Lambda=2.0, info=True)
        r, i0 = ncm.head_tail_poles(c, K0, TIP, **kw)
        x = np.logspace(-5, np.log10(5.0), 400)
        wide = np.concatenate([-x[::-1], x])
        r1, i1 = ncm.head_tail_poles(c, K0, TIP, es=wide, **kw)
    k = "o0_up"
    grid = ncm._check_grid(c, r.tail)
    om, wt = r.by_operator[k]
    p0 = np.max(np.abs(nrgspectral.curve(grid, om, wt, b=ncm.CHECK_B)))
    p1 = np.max(np.abs(nrgspectral.curve(wide, om, wt, b=ncm.CHECK_B)))
    b0, b1 = i0["basis_change"]["max"], i1["basis_change"]["max"]
    h0, h1 = i0["handover_change"]["max"], i1["handover_change"]["max"]
    print("\n%s: U %g, t %g, maxm %d" % (name, U, t, maxm))
    print("  top of the default grid %.3f, |weight| of the poles above it "
          "%.3f of 1" % (grid[-1], np.sum(np.abs(wt[np.abs(om) > grid[-1]]))))
    print("  peak on the default grid %.4f, on the wide grid %.4f" % (p0, p1))
    print("  basis_change    default %.4g, wide %.4g (bound %g)"
          % (b0, b1, ncm.BASIS_CHANGE_TOL))
    print("  handover_change default %.4g, wide %.4g (bound %g)"
          % (h0, h1, ncm.HANDOVER_CHANGE_TOL))
    print("  converged       default %s, wide %s"
          % (i0["converged"], i1["converged"]))
    tol = ncm.BASIS_CHANGE_TOL
    if (b0 <= tol) != (b1 <= tol):
        bad.append("%s maxm %d: basis_change %s on the default grid only"
                   % (name, maxm, "passes" if b0 <= tol else "fails"))
    if (h0 <= ncm.HANDOVER_CHANGE_TOL) != (h1 <= ncm.HANDOVER_CHANGE_TOL):
        bad.append("%s maxm %d: handover_change %s on the default grid only"
                   % (name, maxm, "passes" if h0 <= ncm.HANDOVER_CHANGE_TOL
                      else "fails"))
print("\nbound: a certificate changes side of its own bound between the "
      "default grid and the one that holds the poles:")
for x in bad:
    print("  ", x)
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````

lines inside the band (control): U 0.4, t 0.2, maxm 16
  top of the default grid 0.545, |weight| of the poles above it 0.052 of 1
  peak on the default grid 1.1235, on the wide grid 1.1233
  basis_change    default 0.3746, wide 0.3754 (bound 0.05)
  handover_change default 0.04397, wide 0.05233 (bound 0.05)
  converged       default False, wide False

U = 2: U 2, t 0.4, maxm 16
  top of the default grid 0.545, |weight| of the poles above it 0.952 of 1
  peak on the default grid 0.2685, on the wide grid 0.4914
  basis_change    default 0.03588, wide 0.01966 (bound 0.05)
  handover_change default 0.0003463, wide 0.0002103 (bound 0.05)
  converged       default True, wide True

U = 2: U 2, t 0.4, maxm 32
  top of the default grid 0.545, |weight| of the poles above it 0.965 of 1
  peak on the default grid 0.2718, on the wide grid 0.4919
  basis_change    default 0.0328, wide 0.01812 (bound 0.05)
  handover_change default 0.001408, wide 0.0009555 (bound 0.05)
  converged       default True, wide True

bound: a certificate changes side of its own bound between the default grid and the one that holds the poles:
   lines inside the band (control) maxm 16: handover_change passes on the default grid only
VERDICT: BUG
````
### 75. `head_tail_poles(task=False)` with its other defaults raises a TypeError

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `nrgcluster`

**Status**: FIXED in 6ff77cec
(`::test_the_tail_alone_with_the_default_join`).

**Where**: `src/dmrgpy/nrgclustermps.py` `_phase_a`.

The window of the join is None when TASK is off, and the code divided by it.

Repro, `nrgcluster/c3.py`:

````python
"""nrgcluster c3: head_tail_poles(task=False) without Lambda= or window=, with
the default join="fade": the window is left at None (the tail alone does not
need one), and the T check then divides w_join by it."""
import warnings
import numpy as np
from dmrgpy import nrgclustermps as ncm, nrgspectral, wilsonchain

eps, t = wilsonchain.wilson_chain(4, Lambda=2.0, band=(-0.5, 0.5), z=0.0,
                                  mesh="zp")


def level(fc, pos):
    p = pos[0]
    return 0.6*fc.Nup[p]*fc.Ndn[p] - 0.3*(fc.Nup[p] + fc.Ndn[p])


np.random.seed(0)
warnings.simplefilter("ignore")
fc = ncm.cluster_head_chain(level, [1.0], nrgspectral.bath_hopping(0.05),
                            eps, t, itensor_version="python", maxm=32,
                            nsweeps=8)
c, e0 = ncm.sector_state(fc, 4)
crashed = False
for name, kw in (("Lambda=2 given", dict(Lambda=2.0)), ("join='cut'",
                 dict(join="cut")), ("defaults", {})):
    try:
        r = ncm.head_tail_poles(c, 1, {"o0": 0}, keep=100, task=False, **kw)
        print("task=False, %-15s: %d poles, weight %.6f"
              % (name, len(r.omega), np.sum(r.weight)))
    except TypeError as err:
        print("task=False, %-15s: TypeError: %s" % (name, err))
        crashed = crashed or name == "defaults"
print("VERDICT: BUG" if crashed else "VERDICT: OK")
````
Observed:

````
task=False, Lambda=2 given : 5 poles, weight 0.322523
task=False, join='cut'     : 5 poles, weight 0.322523
task=False, defaults       : TypeError: unsupported operand type(s) for /: 'float' and 'NoneType'
VERDICT: BUG
````
### 76. An STM spectrum by TASK runs four correlators where the symmetry leaves one or two: 4.0 times the work on a singlet, 2.0 on a doublet

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `ysrrest`

**Status**: FIXED in 6ff77cec (`ysr.stm_twins`). A run is replaced by its
partner only if the symmetry holds for H and for the state, which is checked
at each call
(`::test_the_spectrum_from_the_runs_a_symmetry_leaves`,
`::test_a_broken_symmetry_keeps_its_runs`).

**Where**: `src/dmrgpy/ysr.py` `get_stm_spectrum`;
`src/dmrgpy/ysrtk/zaverage.py` `stm_poles`.

A spin flip relates the two spins of the tip, and a particle-hole map relates
the electron and the hole part. The gain is 4.00 and 2.01 on v3, and 3.98 and
2.05 on "python". The curves of the script differ by 2.8e-7 at most. The
committed code agrees with the four separate runs to 1e-10 to 1e-14 for spin
1/2. For a spin 1 it is 1e-8 on "python" and 1e-5 on v3. The check takes 0.03
to 0.9 s, where one TASK run takes 8 to 32 s.

Repro, `ysrrest/c1.py`:

````python
"""c1 (optimization): ysr.get_stm_spectrum(submode="TASK") and
zaverage.stm_poles run four Lanczos passes, (X_s^dag, X_s) for the electrons
and (X_s, X_s^dag) for the holes, s = up, dn. Two exact local symmetries make
most of them copies of one:
(i)  U = 0 and eps_n = 0 (the default vertex on the symmetric band): the map
     f_n,up -> i(-1)^n f^dag_n,dn, f_n,dn -> -i(-1)^n f^dag_n,up leaves every
     spin, the hopping and the pairing as they are and sends X_s^dag to
     X_-s up to a phase, so sum_s A^h_s(w) = sum_s A^e_s(w): no hole pass;
(ii) B = Dz = 0 and <Sz_tot^2> = 0 (the screened singlet): the spin flip
     gives A_up = A_dn: one spin only.
Both are products of one-site unitaries, so the one-site tangent space of the
state maps onto itself and TASK is exact in them at any bond dimension.
The present call is compared with the reduced one on both sides of the
transition, on v3 and "python", and with ED on a short chain."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
import numpy as np
import dmrgpy
from dmrgpy import ysr, cppext
from dmrgpy.ysrtk import paritystate
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)


def sz2(c):
    s = sum(c.Sz[1:], c.Sz[0])
    return float(np.real(c.vev(s*s)))


def reduced(c, es, delta, mode="DMRG", submode="TASK"):
    """the same curve from one or two electron passes; es symmetric, U = 0"""
    assert np.allclose(es, -es[::-1])
    ysr.check_built_hamiltonian(c, "reduced")   # H is the recorded one
    assert np.max(np.abs(c.wilson_chain[0])) < 1e-12 # particle-hole symmetric
    flip = c.B_imp == 0.0 and c.Dz == 0.0 and sz2(c) < 1e-9
    Xs = ysr.tunneling_operators(c)
    if flip:
        Xs = Xs[:1]
    out = 0.0
    for X in Xs:
        out = out + np.real(c.get_dynamical_correlator(mode=mode,
            submode=submode, name=(X.get_dagger(), X), es=es, delta=delta)[1])
    if flip:
        out = 2.0*out
    return out + out[::-1], len(Xs)


def clock(f, n):
    best, r = 1e99, None
    for _ in range(n):
        t = time.time(); r = f(); best = min(best, time.time() - t)
    return best, r


es, delta = np.linspace(-1.2, 1.2, 241), 0.05
gain, worst = [], 0.0
versions = [v for v in (3, "python") if v == "python" or cppext.available(3)]
for v in versions:
    for J, side in ((1.6, "singlet"), (0.3, "doublet")):
        fc = ysr.kondo_chain(7 if v == 3 else 6, J=J, Delta=0.1, Lambda=4.0,
                             itensor_version=v)
        fc.maxm, fc.nsweeps = 60, 15
        t = time.time(); c, info = paritystate.parity_ground_state(fc)
        tgs = time.time() - t
        t0, A = clock(lambda: ysr.get_stm_spectrum(c, es, delta=delta)[1], 2)
        t1, (R, np_) = clock(lambda: reduced(c, es, delta), 2)
        err = np.max(np.abs(R - A))/np.max(np.abs(A))
        worst = max(worst, err); gain.append(t0/t1)
        print("%-6s J=%.1f %s (2Sz=%d): two sector solves %.2f s | present "
              "%.2f s, reduced %.2f s with %d pass(es), %.2fx | share of the "
              "present TASK in solve+spectrum %.2f | max diff/peak %.1e"
              % (v, J, side, info["Sz_ground"], tgs, t0, t1, np_, t0/t1,
                 t0/(t0 + tgs), err), flush=True)
# the identity itself on ED, dense limit: total = 2 x mirrored electron part
fc = ysr.kondo_chain(4, J=1.6, Delta=0.1, Lambda=4.0)
ee = np.linspace(-1.2, 1.2, 25)
ref = ysr.get_stm_spectrum(fc, ee, delta=0.08, mode="ED", submode="CVM")[1]
tot = 0.0
for X in ysr.tunneling_operators(fc)[:1]:
    tot = 2*np.real(fc.get_dynamical_correlator(mode="ED", submode="CVM",
        name=(X.get_dagger(), X), es=ee, delta=0.08)[1])
eed = np.max(np.abs(tot + tot[::-1] - ref))/np.max(ref)
print("ED identity on 5 sites, max diff/peak %.1e" % eed)
print("gains", ["%.2f" % g for g in gain], "worst diff %.1e" % worst)
# bound: same curve to 1e-6 of the peak, every case at least 1.3x faster
ok = worst < 1e-6 and eed < 1e-6 and min(gain) > 1.3
print("VERDICT: BUG" if ok else "VERDICT: OK", "(BUG = the optimization holds)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
3      J=1.6 singlet (2Sz=0): two sector solves 8.73 s | present 8.37 s, reduced 2.09 s with 1 pass(es), 4.00x | share of the present TASK in solve+spectrum 0.49 | max diff/peak 2.8e-07
3      J=0.3 doublet (2Sz=1): two sector solves 8.51 s | present 6.58 s, reduced 3.27 s with 2 pass(es), 2.01x | share of the present TASK in solve+spectrum 0.44 | max diff/peak 7.9e-08
python J=1.6 singlet (2Sz=0): two sector solves 3.75 s | present 8.88 s, reduced 2.23 s with 1 pass(es), 3.98x | share of the present TASK in solve+spectrum 0.70 | max diff/peak 1.1e-08
python J=0.3 doublet (2Sz=1): two sector solves 3.98 s | present 10.68 s, reduced 5.21 s with 2 pass(es), 2.05x | share of the present TASK in solve+spectrum 0.73 | max diff/peak 2.4e-08
ED identity on 5 sites, max diff/peak 2.3e-11
gains ['4.00', '2.01', '3.98', '2.05'] worst diff 2.8e-07
VERDICT: BUG (BUG = the optimization holds)
````
**Reader**: on the merged grid the height of the flagged pole lines was not
right, and it was corrected.

### 77. The seed that sets the charge of a superconducting island uses an absolute hopping of 0.1: in units where D=1e-3, v3 misses a sector energy by 0.63 D in 1 of 3 draws

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `ysrrest`

**Status**: FIXED in 6ff77cec. The hopping is 0.1 of the band scale of the
chain (`::test_the_seed_hopping_scales_with_the_band`,
`::test_island_energies_in_small_units`).

**Where**: `src/dmrgpy/ysr.py` `_seed_impurity_charge`.

The start state comes from a chain with this extra hopping. In small units the
hopping is 100 times the band, and the start is far from the ground state. No
draw failed at D=1 and D=1000, or in the second model of the script. The
number of draws is small, so 1 of 3 is not a rate.

Repro, `ysrrest/c3.py`:

````python
"""c3 (crash): ysr._seed_impurity_charge binds the penalized spin sites to
the bath with a hopping t = 0.1 in absolute units, whatever the units of H
(surrogate._warm_sector_solve uses 0.1 Upen). H -> s H is a change of units,
so every sector energy must scale with s. With energies in meV (D = 1000) the
seed hopping is 1e-4 of D and 4e-5 of Upen, and the seed should no longer move the charges.
Part A: island_chain with 6 spins at JK = 0, exact reference: the Heisenberg
chain plus the Bogoliubov-de Gennes vacuum (2Sz = 0), plus one quasiparticle
(2Sz = 1). Part B: a spin 2 on 3 Wilson sites against ED. The patched seed
(t = 0.1 s) is the control of the mechanism."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
import numpy as np
import dmrgpy
from dmrgpy import ysr, spinchain, cppext
warnings.simplefilter("ignore")
print("dmrgpy from", dmrgpy.__file__)
seed0 = ysr._seed_impurity_charge
versions = [v for v in (3, "python") if v == "python" or cppext.available(3)]


def island(s, v, ns=6):
    fc = ysr.island_chain(ns, 1, 3, Js=0.5*s, JK=0.0, Delta=0.2*s,
                          t_c=0.3*s, t_island=0.5*s, D=1.0*s,
                          itensor_version=v)
    fc.maxm, fc.nsweeps = 24, 10
    return fc


def island_exact(ns=6):
    sc = spinchain.Spin_Chain(["1/2"]*ns); h = 0
    for i in range(ns - 1):
        h = h + 0.5*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                     + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    eps, t, P = island(1.0, "python").bdg_params
    m = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    w = np.linalg.eigvalsh(np.block([[m, np.diag(P)], [np.diag(P), -m]]))
    e = float(np.real(sc.gs_energy(mode="ED"))) + np.sum(eps) + np.sum(w[w < 0])
    return {0: e, 1: e + np.min(np.abs(w))}


def spin2(s, v):
    fc = ysr.kondo_chain(3, J=0.6*s, Delta=0.1*s, D=1.0*s, S="2",
                         itensor_version=v)
    fc.maxm, fc.nsweeps = 60, 12
    return fc


def run(build, solve, ref, s, v, draws, patched=False):
    ysr._seed_impurity_charge = (
        (lambda c, ni: seed0(c, ni, t=0.1*s)) if patched else seed0)
    bad, notes, t = 0, [], time.time()
    for _ in range(draws):
        try:
            e = solve(build(s, v))["sectors"]
            d = max(abs(e[q]/s - ref[q]) for q in ref)
            notes.append("dE/s=%.1e" % d); bad += d > 1e-4
        except RuntimeError as x:
            notes.append("RuntimeError: " + str(x)[:62]); bad += 1
    ysr._seed_impurity_charge = seed0
    print("  s=%-7g v=%-6s %-9s failures %d of %d (%.1f s) %s"
          % (s, v, "patched" if patched else "as is", bad, draws,
             time.time() - t, notes), flush=True)
    return bad


tot = {"unit": 0, "scaled": 0, "patched": 0}
cases = (("A: island, 6 spins, JK=0", island, ysr.island_energies,
          island_exact(), versions),
         ("B: spin 2 on 3 Wilson sites", spin2, ysr.subgap_energies,
          ysr.subgap_energies(spin2(1.0, "python"), mode="ED")["sectors"],
          [v for v in versions if v == 3])) # the seed is v3 only there
for name, build, solve, ref, vs in cases:
    print(name, "reference", {k: round(float(x), 8) for k, x in ref.items()})
    for v in vs:
        draws = 3 if v == 3 else 1
        tot["unit"] += run(build, solve, ref, 1.0, v, draws)
        tot["scaled"] += run(build, solve, ref, 1e3, v, draws)
        if v == 3: # the small units too
            tot["scaled"] += run(build, solve, ref, 1e-3, v, draws)
        tot["patched"] += run(build, solve, ref, 1e3, v, draws, patched=True)
print("failures", tot)
# bound: a failure is a raise or an error above 1e-4 (in units of D); the
# defect is there if the rescaled H fails and the same H at D = 1 does not
print("VERDICT: BUG" if tot["scaled"] > 0 and tot["unit"] == 0
      else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
A: island, 6 spins, JK=0 reference {0: -3.14593197, 1: -3.04145444}
  s=1       v=3      as is     failures 0 of 3 (18.2 s) ['dE/s=8.0e-15', 'dE/s=1.5e-14', 'dE/s=1.3e-14']
  s=1000    v=3      as is     failures 0 of 3 (16.3 s) ['dE/s=7.1e-15', 'dE/s=1.3e-15', 'dE/s=8.0e-15']
  s=0.001   v=3      as is     failures 1 of 3 (16.8 s) ['dE/s=6.3e-01', 'dE/s=1.2e-14', 'dE/s=1.2e-14']
  s=1000    v=3      patched   failures 0 of 3 (18.5 s) ['dE/s=3.1e-15', 'dE/s=2.7e-15', 'dE/s=6.2e-15']
  s=1       v=python as is     failures 0 of 1 (1.6 s) ['dE/s=1.7e-14']
  s=1000    v=python as is     failures 0 of 1 (1.5 s) ['dE/s=2.3e-10']
  s=1000    v=python patched   failures 0 of 1 (1.6 s) ['dE/s=2.3e-10']
B: spin 2 on 3 Wilson sites reference {0: -6.59703968, 1: -6.82628163}
  s=1       v=3      as is     failures 0 of 3 (12.2 s) ['dE/s=8.0e-15', 'dE/s=5.3e-15', 'dE/s=5.3e-15']
  s=1000    v=3      as is     failures 0 of 3 (11.7 s) ['dE/s=1.3e-14', 'dE/s=7.1e-15', 'dE/s=7.1e-15']
  s=0.001   v=3      as is     failures 0 of 3 (12.0 s) ['dE/s=2.7e-15', 'dE/s=6.2e-15', 'dE/s=2.7e-15']
  s=1000    v=3      patched   failures 0 of 3 (12.2 s) ['dE/s=7.1e-15', 'dE/s=3.6e-15', 'dE/s=2.7e-15']
failures {'unit': np.int64(0), 'scaled': np.int64(1), 'patched': np.int64(0)}
VERDICT: BUG
````
### 78. The variance of each excited state on "python" is computed with an exact MPO application: 0.74 s and 53 MB for 0.19 s and 14 MB at 24 sites

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `scaling`

**Status**: FIXED in cb7f5dde. The two layers of H are contracted with the
state. Below `VARIANCE_ROUND_TOL=1e-13` of the scale squared the exact
application is still used, since there the difference of <H^2> and E^2 is
rounding
(`tests/test_audit_2026_12_23_scaling.py::test_the_two_routes_of_python_agree`,
`::test_variance_of_an_exact_state_is_below_the_rounding_of_e2`).

**Where**: `src/dmrgpy/pyitensor/chain.py` `_energy_fluctuation`.

The variances are 0.29 of a short call with two states.

Repro, `scaling/c1.py`:

````python
"""scaling c1 (optimization): itensor_version="python", get_excited().
Chain._energy_fluctuation reads the variance of every state it returns (n+2 of
them) off the exact, uncompressed (H-E)|psi>, a chain of QRs at bond D*chi
(D the MPO bond, chi the state's), O(L (D chi)^3) time and all the Q kept.
PROPOSED: the same number <psi|(H-E)^dagger (H-E)|psi> with the two MPO layers
in one left environment (mpsalgebra.overlap_matrix(square=True), already
there), O(L (chi^3 D^2 + chi^2 D^3)).
Part A: equality, time (best of 3) and peak memory on a random MPS, whose
variance is large. Part B: one public get_excited(), both readers on each of
its states; share of the call.
argv: L (part A and B), chi."""
import os, sys, time, tracemalloc, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
warnings.simplefilter("ignore")
import numpy as np
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.groundstate import energy_scale
from dmrgpy.pyitensor import chain as pc
from dmrgpy.pyitensor.mpsalgebra import overlap_matrix, randomMPS, mpo_bond

def say(*a): print(*a, flush=True)

say("dmrgpy from", dmrgpy.__file__)
L = int(sys.argv[1]) if len(sys.argv) > 1 else 24
CHI = int(sys.argv[2]) if len(sys.argv) > 2 else 16
FLOOR = 1e-12     # the check's own floor, in units of S^2 (excited.py)
RTOL = 1e-9       # relative, on a state with a large variance

present = pc.Chain._energy_fluctuation

def proposed(self, psi1, H):
    psi1 = psi1.copy()
    psi1.normalize()
    e = pc.inner(psi1, H, psi1).real
    ampo = pc.AutoMPO(self.sites)
    ampo.add(1.0, "Id", 1)
    dh = pc.mps_sum(H, pc.to_mpo(ampo, cutoff=pc._BUILD_CUTOFF,
                                 maxdim=self.mpomaxm) * (-e),
                    cutoff=0.0, maxdim=None)
    ws = [psi1]
    return float(abs(overlap_matrix(ws, ws, K=dh, square=True)[0, 0]))

def build():
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
    h = 0
    for i in range(L):
        for j in range(i+1, L):
            J = 1.0/(j-i)**2
            h = h + J*(sc.Sx[i]*sc.Sx[j]+sc.Sy[i]*sc.Sy[j]+sc.Sz[i]*sc.Sz[j])
    sc.maxm, sc.nsweeps = CHI, 4
    sc.set_hamiltonian(h)
    return sc

np.random.seed(1)
sc = build()
sc.gs_energy()
S = energy_scale(sc)
ses = sc._session
D = mpo_bond(ses.H)
say("L %d chi %d MPO bond %d  D*chi %d  S %.4f" % (L, CHI, D, D*CHI, S))

def best(f, n=3):
    t = []
    for _ in range(n):
        t0 = time.perf_counter(); v = f(); t.append(time.perf_counter()-t0)
    return min(t), v

def peak(f):
    tracemalloc.start(); f(); p = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop(); return p/1e6

psi = randomMPS(ses.sites, CHI)
proposed(ses, psi, ses.H)                      # warm up
tn, vn = best(lambda: proposed(ses, psi, ses.H))
to, vo = best(lambda: present(ses, psi, ses.H))
relA = abs(vn-vo)/abs(vo)
say("A random state: variance present %.12e proposed %.12e rel diff %.2e"
    % (vo, vn, relA))
say("A time present %.3f s  proposed %.3f s  ratio %.1f" % (to, tn, to/tn))
mo, mn = peak(lambda: present(ses, psi, ses.H)), \
         peak(lambda: proposed(ses, psi, ses.H))
say("A peak memory present %.1f MB  proposed %.1f MB" % (mo, mn))

rec = []
def both(self, psi1, H):
    t0 = time.perf_counter(); a = present(self, psi1, H)
    t1 = time.perf_counter(); b = proposed(self, psi1, H)
    t2 = time.perf_counter()
    rec.append((a, b, t1-t0, t2-t1))
    return a

sc = build()
pc.Chain._energy_fluctuation = both
t0 = time.perf_counter()
es = sc.get_excited(n=2)
tot = time.perf_counter()-t0
pc.Chain._energy_fluctuation = present
r = np.array(rec)
tcall = tot-r[:, 3].sum()                      # the call as it is now
share = r[:, 2].sum()/tcall
absB = np.max(np.abs(r[:, 0]-r[:, 1]))/S**2
say("B energies", np.real(es))
say("B variances present ", r[:, 0]); say("B variances proposed", r[:, 1])
say("B max |diff|/S^2 %.2e (bound %.0e)" % (absB, FLOOR))
say("B get_excited(n=2), nsweeps 4: %.2f s, variances %.2f s (share %.2f), "
    "proposed variances %.2f s" % (tcall, r[:, 2].sum(), share, r[:, 3].sum()))
same = relA < RTOL and absB < FLOOR
gain = to/tn > 1.3 and share > 0.1
say("same numbers:", same, " worth it (ratio > 1.3, share > 0.1):", gain)
say("VERDICT:", "BUG" if same and gain else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
L 24 chi 16 MPO bond 20  D*chi 320  S 104.1690
A random state: variance present 4.556826491694e+00 proposed 4.556826491694e+00 rel diff 9.55e-15
A time present 0.739 s  proposed 0.190 s  ratio 3.9
A peak memory present 53.0 MB  proposed 14.2 MB
B energies [-9.75696675 -9.57960222]
B variances present  [3.08330656e-05 7.84994835e-05 4.78794607e-05 1.00040068e-04]
B variances proposed [3.08330654e-05 7.84994834e-05 4.78794606e-05 1.00040068e-04]
B max |diff|/S^2 1.41e-17 (bound 1e-12)
B get_excited(n=2), nsweeps 4: 9.97 s, variances 2.92 s (share 0.29), proposed variances 0.73 s
same numbers: True  worth it (ratio > 1.3, share > 0.1): True
VERDICT: BUG
````
### 79. `get_excited_states` on v3 builds the MPO of H again for every matrix element of the final diagonalization: 2.81 s for 0.41 s at 50 sites

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `scaling`

**Status**: FIXED in cb7f5dde. The MPO is built once, on v3 and `julia_live`
(`::test_purified_levels_are_the_ed_ones`).

**Where**: `src/dmrgpy/excited.py`; `src/dmrgpy/algebra/krylov.py`
`rediagonalize`.

The step is 0.276 of a call with 3 sweeps. At the default 15 sweeps the script
estimates 0.07, so the gain of a normal call is small.

Repro, `scaling/c2.py`:

````python
"""scaling c2 (optimization): itensor_version=3 (the default backend),
get_excited(n). The purification step, algebra/krylov.rediagonalize, reads
<i|H|j> for all (n+2)^2 pairs with the MultiOperator H, and Chain::overlap_aMb
of v3 compiles its MPO anew in every call ("python" keeps the last one).
PROPOSED: one MPO (chain.toMPO(H)) for all pairs, nothing else changed.
Both versions run inside one public get_excited(); they must give the same
matrix and energies. argv: L, maxm, nsweeps."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
warnings.simplefilter("ignore")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext
from dmrgpy.algebra import arnolditk

def say(*a): print(*a, flush=True)

say("dmrgpy from", dmrgpy.__file__)
assert cppext.available(3), "needs the compiled v3 extension"
L = int(sys.argv[1]) if len(sys.argv) > 1 else 50
MAXM = int(sys.argv[2]) if len(sys.argv) > 2 else 20
NSW = int(sys.argv[3]) if len(sys.argv) > 3 else 3
TOL = 1e-9

sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=3)
DEFAULT_NSW = sc.nsweeps
h = 0
for i in range(L):
    for j in range(i+1, L):
        J = 1.0/(j-i)**2
        h = h + J*(sc.Sx[i]*sc.Sx[j]+sc.Sy[i]*sc.Sy[j]+sc.Sz[i]*sc.Sz[j])
sc.maxm, sc.nsweeps = MAXM, NSW
sc.set_hamiltonian(h)
assert sc.get_mode() == "DMRG", "fell back to ED"

present = arnolditk.rediagonalize

def proposed(H, wfs):
    return present(wfs[0].MBO.toMPO(H), wfs)

out = {}
def both(H, wfs):
    def matrix(op):
        n = len(wfs)
        return np.array([[wfs[j].aMb(op, wfs[i]) for j in range(n)]
                         for i in range(n)])
    to, tn = [], []
    for _ in range(3):
        t0 = time.perf_counter(); r = present(H, wfs)
        t1 = time.perf_counter(); q = proposed(H, wfs)
        t2 = time.perf_counter()
        to.append(t1-t0); tn.append(t2-t1)
    t0 = time.perf_counter(); Hop = sc.toMPO(H)
    out["build"] = time.perf_counter()-t0
    out["dm"] = np.max(np.abs(matrix(H)-matrix(Hop)))
    out["de"] = np.max(np.abs(np.array(r[0])-np.array(q[0])))
    # distance of the two sets of states
    out["dw"] = max(abs(abs(a.dot(b))-1.0) for a, b in zip(r[1], q[1]))
    out["to"], out["tn"], out["n"] = min(to), min(tn), len(wfs)
    out["end"] = time.perf_counter()
    out["in"] = out["end"]-out["start"]
    return r

def wrapper(H, wfs):
    out["start"] = time.perf_counter()
    return both(H, wfs)

arnolditk.rediagonalize = wrapper
t0 = time.perf_counter()
es = sc.get_excited(n=2)
tot = time.perf_counter()-t0
arnolditk.rediagonalize = present
assert "to" in out, "rediagonalize was not reached"
solve = tot-out["in"]                          # everything else of the call
share = out["to"]/(solve+out["to"])
say("L %d maxm %d nsweeps %d, %d terms, %d states purified"
    % (L, MAXM, NSW, len(h.op), out["n"]))
say("energies", np.real(es))
say("max diff: matrix %.2e  energies %.2e  1-|overlap| of states %.2e"
    % (out["dm"], out["de"], out["dw"]))
say("one MPO build %.3f s" % out["build"])
say("rediagonalize present %.3f s  proposed %.3f s  ratio %.1f"
    % (out["to"], out["tn"], out["to"]/out["tn"]))
say("rest of get_excited %.2f s; share of rediagonalize %.3f; if the rest "
    "grew as nsweeps to the default %d: %.3f"
    % (solve, share, DEFAULT_NSW,
       out["to"]/(solve*DEFAULT_NSW/NSW+out["to"])))
same = max(out["dm"], out["de"]) < TOL
gain = out["to"]/out["tn"] > 1.3 and share > 0.1
say("same numbers:", same, " worth it (ratio > 1.3, share > 0.1):", gain)
say("VERDICT:", "BUG" if same and gain else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
L 50 maxm 20 nsweeps 3, 3676 terms, 4 states purified
energies [-20.44535824 -20.35434161]
max diff: matrix 0.00e+00  energies 0.00e+00  1-|overlap| of states 7.44e-06
one MPO build 0.158 s
rediagonalize present 2.811 s  proposed 0.413 s  ratio 6.8
rest of get_excited 7.37 s; share of rediagonalize 0.276; if the rest grew as nsweeps to the default 15: 0.071
same numbers: True  worth it (ratio > 1.3, share > 0.1): True
VERDICT: BUG
````
### 80. `gs_energy_fluctuation` builds two MPOs and applies them without a cap: 2.18 s for 0.12 s on v3 at 32 sites, more than the solve

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `scaling`

**Status**: FIXED in cb7f5dde (`groundstate.session_energy_variance`, used by
`vev.energy_variance` and by `maxde=`). At 40 sites the time goes from 4.4 to
0.33 s on v3 and from 3.4 to 0.71 s on "python". NUMBERS CHANGE at the level
of the truncation, 5.6e-10 of a variance of 1.0e-4 on v3 and 1.7e-9 on
"python" (`::test_variance_of_loose_states_is_the_dense_one`).

**Where**: `src/dmrgpy/vev.py` `energy_variance`.

Repro, `scaling/c3.py`:

````python
"""scaling c3 (optimization): gs_energy_fluctuation() (and gs_energy(maxde=),
the ESR and Kondo-cloud variances) on v3 and "python". vev.energy_variance
compiles the MPO of H, then that of H-E, and applies H-E to the state with no
cap on the bond dimension (up to D*chi).
PROPOSED: when the H asked for is the one the session holds, <H H> - 2E<H> +
E^2 by the session's own MPO in two uncompressed layers
(operator_set_matrix_element), the reader v3 already uses for its excited
states: no build and no apply.
Compared on the loosely converged ground state and on a random state.
argv: L, maxm."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
warnings.simplefilter("ignore")
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext, vev
from dmrgpy.groundstate import energy_scale, hamiltonian_on_session

def say(*a): print(*a, flush=True)

say("dmrgpy from", dmrgpy.__file__)
L = int(sys.argv[1]) if len(sys.argv) > 1 else 32
MAXM = int(sys.argv[2]) if len(sys.argv) > 2 else 16
FLOOR = 1e-12     # of S^2, the floor of the excited-state check
RTOL = 1e-6       # present route: cutoff 1e-12 relative to the residual

def proposed(sc, h, wf):
    assert hamiltonian_on_session(sc)
    s, w = sc._session, wf.cpp_handle
    H = s.hamiltonian_mpo()
    n = s.overlap(w, w).real
    e = s.overlap_aMb_operator(w, H, w).real/n
    return abs(s.operator_set_matrix_element(
        [(1.0, [H, H]), (-2.0*e, [H])], e*e, w, w).real/n)

def best(f, n=3):
    t = []
    for _ in range(n):
        t0 = time.perf_counter(); v = f(); t.append(time.perf_counter()-t0)
        if t[0] > 5.0: break
    return min(t), v

assert cppext.available(3), "needs the compiled v3 extension"
ok = True
for ver in (3, "python"):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=ver)
    h = 0
    for i in range(L):
        for j in range(i+1, L):
            J = 1.0/(j-i)**2
            h = h + J*(sc.Sx[i]*sc.Sx[j]+sc.Sy[i]*sc.Sy[j]+sc.Sz[i]*sc.Sz[j])
    sc.maxm, sc.nsweeps = MAXM, 3
    sc.set_hamiltonian(h)
    assert sc.get_mode() == "DMRG", "fell back to ED"
    t0 = time.perf_counter(); sc.gs_energy(); ts = time.perf_counter()-t0
    S2 = energy_scale(sc)**2
    gs = sc.get_gs()
    rnd = sc.random_mps()
    say("--- itensor_version %s, L %d, maxm %d, solve of 3 sweeps %.2f s"
        % (ver, L, MAXM, ts))
    good = True
    for name, wf in (("random", rnd), ("ground", gs)):
        if name == "ground":
            to, vo = best(lambda: sc.gs_energy_fluctuation()**2)
        else:
            to, vo = best(lambda: sc.gs_energy_fluctuation(wf=wf)**2, 1)
        proposed(sc, h, wf)
        tn, vn = best(lambda: proposed(sc, h, wf))
        d = abs(vo-vn)
        good = good and d < RTOL*abs(vo)+FLOOR*S2
        say("%s: variance present %.10e proposed %.10e |diff| %.2e (bound "
            "%.2e)" % (name, vo, vn, d, RTOL*abs(vo)+FLOOR*S2))
        say("%s: time present %.3f s proposed %.3f s ratio %.1f"
            % (name, to, tn, to/tn))
    share = to/(ts+to)
    t0 = time.perf_counter(); sc.toMPO(h); tb = time.perf_counter()-t0
    say("one MPO build %.3f s (two per call); share of the variance in "
        "solve + variance %.2f" % (tb, share))
    ok = ok and good and to/tn > 1.3
say("VERDICT:", "BUG" if ok else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
--- itensor_version 3, L 32, maxm 16, solve of 3 sweeps 0.46 s
random: variance present 6.0508880286e+00 proposed 6.0508880288e+00 |diff| 2.55e-10 (bound 6.07e-06)
random: time present 6.781 s proposed 0.393 s ratio 17.3
ground: variance present 1.0137615349e-04 proposed 1.0137559622e-04 |diff| 5.57e-10 (bound 2.05e-08)
ground: time present 2.177 s proposed 0.120 s ratio 18.1
one MPO build 0.046 s (two per call); share of the variance in solve + variance 0.83
--- itensor_version python, L 32, maxm 16, solve of 3 sweeps 1.25 s
random: variance present 6.0509307767e+00 proposed 6.0509307765e+00 |diff| 2.10e-10 (bound 6.07e-06)
random: time present 5.183 s proposed 0.682 s ratio 7.6
ground: variance present 1.0075096503e-04 proposed 1.0074930299e-04 |diff| 1.66e-09 (bound 2.05e-08)
ground: time present 5.405 s proposed 0.678 s ratio 8.0
one MPO build 0.223 s (two per call); share of the variance in solve + variance 0.81
VERDICT: BUG
````
### 81. `pole_eigenvalue_degeneracy` counts 0.505 levels at 8 spins and -0.477 at 10, where the answer is 1

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `smallphysics`

**Status**: FIXED in cb7f5dde. NUMBERS CHANGE to the exact count
(`tests/test_audit_2026_12_23_smallmods.py::test_pole_count_does_not_grow_with_the_space`).
In the same commit, `eigenvalue_degeneracy` counts the levels within `delta`
of the level nearest to the target
(`::test_eigenvalue_degeneracy_counts_the_level_of_the_target`).

**Where**: `src/dmrgpy/degeneracy.py` `pole_eigenvalue_degeneracy`.

The count is a contour integral of the trace of the resolvent. The circle had
its first point twice, at angle 0 and at 2 pi. The levels far outside the
circle then do not cancel. Each one adds a small amount, and the number of
levels grows with the space, so the error grows with the size.

Repro, `smallphysics/c1.py`:

````python
"""c1: degeneracy.pole_eigenvalue_degeneracy counts a nondegenerate ground
state wrong, by an amount that grows with the dimension of the space.
The contour sum runs over np.linspace(0,1,20), which holds theta=0 and
theta=1, the same point, so z=delta has weight 2/20. A level at distance x
outside the circle should give 0 and gives -(delta/20)/(x-delta) (up to
(delta/x)^19), and all the 2^L-g outside levels add with one sign.
Reference: the exact count from eigvalsh, and the closed form of the error.
Fixed: the same contour with endpoint=False."""
import os, sys, time, warnings, io, contextlib
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

from dmrgpy import spinchain
from dmrgpy.degeneracy import pole_eigenvalue_degeneracy

DELTA = 0.1


def heis(n, sign):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1): h = h + sign*sc.SS(i, i+1)
    sc.set_hamiltonian(h)
    return sc, h


worst = 0.
fixed_worst = 0.
for n, sign, name in ((2, -1, "FM"), (4, 1, "AFM"), (6, 1, "AFM"),
                      (8, 1, "AFM"), (10, 1, "AFM")):
    t0 = time.time()
    sc, h = heis(n, sign)
    M = np.asarray(sc.toMPO(h, mode="ED").SO.todense())
    es = np.linalg.eigvalsh(M)
    e0 = es[0]
    g = int(np.sum(es-e0 < 1e-8)) # exact count
    x = es[es-e0 >= 1e-8] - e0
    got = float(np.real(pole_eigenvalue_degeneracy(sc, h, e0, delta=DELTA)))
    predicted = g - np.sum(DELTA/20./(x-DELTA)) # doubled contour point
    zs = DELTA*np.exp(2j*np.pi*np.linspace(0., 1., 20, endpoint=False))
    fixed = -np.mean([z*np.sum(1./(es-e0-z)) for z in zs]).real
    worst = max(worst, abs(got-g))
    fixed_worst = max(fixed_worst, abs(fixed-g))
    print("%-3s L=%2d D=%4d gap %.4f exact count %d  dmrgpy %.5f  "
          "closed form %.5f  endpoint=False %.8f  (%.1f s)"
          % (name, n, 2**n, x[0], g, got, predicted, fixed, time.time()-t0))
print("largest error of dmrgpy: %.4f, of endpoint=False: %.2e"
      % (worst, fixed_worst))
print("bound: a count must be within 0.1 of the integer, every outside level "
      "being farther than 3 delta")
print("VERDICT:", "BUG" if worst > 0.1 and fixed_worst < 1e-3 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
FM  L= 2 D=   4 gap 1.0000 exact count 3  dmrgpy 2.99444  closed form 2.99444  endpoint=False 3.00000000  (0.1 s)
AFM L= 4 D=  16 gap 0.6589 exact count 1  dmrgpy 0.93962  closed form 0.93962  endpoint=False 1.00000000  (0.1 s)
AFM L= 6 D=  64 gap 0.4916 exact count 1  dmrgpy 0.82592  closed form 0.82592  endpoint=False 1.00000000  (0.1 s)
AFM L= 8 D= 256 gap 0.3927 exact count 1  dmrgpy 0.50463  closed form 0.50463  endpoint=False 1.00000000  (0.4 s)
AFM L=10 D=1024 gap 0.3274 exact count 1  dmrgpy -0.47745  closed form -0.47745  endpoint=False 1.00000000  (15.7 s)
largest error of dmrgpy: 1.4774, of endpoint=False: 1.50e-10
bound: a count must be within 0.1 of the integer, every outside level being farther than 3 delta
VERDICT: BUG
````
### 82. `submode="maxent"` fits the spectrum on an absolute window from -0.1 to 5: its curve depends on the units of H, and at larger couplings the weight is about 1e300

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED (the reader overturned a first "refuted") &middot; lens `smallphysics`

**Status**: FIXED in cb7f5dde. By default the interval is [-b/50, b], where b
is twice the ratio of the last two moments, so the curve follows the units of
H. `bnds=` gives another interval. NUMBERS CHANGE for every call of this
submode (`::test_maxent_follows_the_units_of_h_with_its_window`,
`::test_maxent_curve_does_not_depend_on_the_units`).

**Where**: `src/dmrgpy/distribution.py`
`dynamical_correlator_positive_defined`.

The script asks for a distance above 0.1 without a warning, and prints OK. The
silent distances are 0.066 and 0.079, at H scaled by 0.3 and 0.1. At 0.03 and
0.01 the distance is 0.36 and 0.38, with a warning. The rows at 3 and 10 are
the reason to keep the finding. There the spectrum goes beyond the window, and
the total weight is a number of 300 digits.

Repro, `smallphysics/c2.py`:

````python
"""c2: submode="maxent" reconstructs the spectrum on the fixed window
[-0.1, 5.0] in ABSOLUTE energy (distribution.dynamical_correlator_positive_
defined, bnds=[-0.1,5.0]), so the curve depends on the units of H.
Exact property: with H -> s H the spectrum is y_s(w) = y_1(w/s)/s.
References: that rescaled curve of s=1, and the library's own maxent on the
rescaled window s*[-0.1,5] (which must agree with it, so the moments and the
Newton solve are fine and the window is the cause)."""
import os, sys, time, warnings, io, contextlib
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

from dmrgpy import spinchain
from dmrgpy.distribution import get_distribution_maxent

L = 6
X = np.linspace(-1., 5., 2401) # energies in units of J


def chain(s):
    sc = spinchain.Spin_Chain(["S=1/2"]*L)
    h = 0
    for i in range(L-1): h = h + s*sc.SS(i, i+1)
    sc.set_hamiltonian(h)
    return sc


def run(s):
    sc = chain(s)
    name = (sc.Sz[0], sc.Sz[0])
    with warnings.catch_warnings(record=True) as w, \
            contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("always")
        _, y = sc.get_dynamical_correlator(submode="maxent", name=name,
                                           es=s*X)
        msg = [str(a.message)[:70] for a in w if "maxent" in str(a.message)]
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter("ignore")
        h0 = sc.hamiltonian - sc.gs_energy()*(1.+0j)
        _, yb = get_distribution_maxent(sc, X=h0, wf=sc.Sz[0]*sc.get_gs(),
                                        bnds=[-0.1*s, 5.0*s], x=s*X, n=6)
    return s*np.real(y), s*np.real(yb), msg # densities per unit of w/J


def integ(y): return float(np.sum(y)*(X[1]-X[0]))


ref, _, msg = run(1.0)
print("s=1: weight %.5f (exact <Sz^2> = 0.25), mean %.4f J, warnings %s"
      % (integ(ref), integ(X*ref)/integ(ref), msg))
bug = False
for s in (0.3, 0.1, 0.03, 0.01, 3.0, 10.0):
    try: y, yb, msg = run(s)
    except Exception as e:
        print("s=%5.2f raised %s: %s" % (s, type(e).__name__, str(e)[:80]))
        continue
    d = integ(np.abs(y-ref))/integ(ref)
    db = integ(np.abs(yb-ref))/integ(ref)
    print("s=%5.2f: L1 distance to the rescaled s=1 curve %.4f (scaled window:"
          " %.1e); weight %.4f; share at w<0 %.4f (s=1: %.4f); peak at %.2f J"
          " (s=1: %.2f J); warned: %s"
          % (s, d, db, integ(y), integ(y*(X < 0))/0.25,
             integ(ref*(X < 0))/0.25, X[np.argmax(y)], X[np.argmax(ref)],
             bool(msg)))
    if d > 0.1 and db < 0.01 and not msg: bug = True
print("bound: distance above 0.1 with no maxent warning, while the scaled "
      "window is within 0.01")
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
s=1: weight 0.25000 (exact <Sz^2> = 0.25), mean 0.8900 J, warnings []
s= 0.30: L1 distance to the rescaled s=1 curve 0.0655 (scaled window: 2.4e-10); weight 0.2500; share at w<0 0.0000 (s=1: 0.0000); peak at 0.58 J (s=1: 0.55 J); warned: False
s= 0.10: L1 distance to the rescaled s=1 curve 0.0792 (scaled window: 3.6e-12); weight 0.2500; share at w<0 0.0000 (s=1: 0.0000); peak at 0.59 J (s=1: 0.55 J); warned: False
s= 0.03: L1 distance to the rescaled s=1 curve 0.3605 (scaled window: 5.7e-10); weight 0.2500; share at w<0 0.0054 (s=1: 0.0000); peak at 0.83 J (s=1: 0.55 J); warned: True
s= 0.01: L1 distance to the rescaled s=1 curve 0.3848 (scaled window: 2.8e-10); weight 0.2500; share at w<0 0.0109 (s=1: 0.0000); peak at 0.89 J (s=1: 0.55 J); warned: True
s= 3.00: L1 distance to the rescaled s=1 curve 1491495008408878620013510589448627655536814825169909154553947125270465255653897436645859164492655613688155019501310373678862602797186439511356801722482632536294731814327915744330220554069439263
s=10.00: L1 distance to the rescaled s=1 curve 2982990016817754194616392616397542700641633439343471160287001252101078365087026994245252464477154206871601950874414739449938883279164071691723020568998375516968433530951637885136159871741056691
bound: distance above 0.1 with no maxent warning, while the scaled window is within 0.01
VERDICT: OK
````
### 83. `berry_phase_matrix` has the opposite sign of the formula in the documentation: -1.571 for +1.571

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `smallphysics`

**Status**: FIXED in cb7f5dde by stating the convention. The function keeps
its numbers, gamma = -Im ln det of the product of the overlaps, and its
docstring now says so. `berry_phase_old` was changed to the same sign
(`::test_berry_phase_sign`).

**Where**: `src/dmrgpy/topology.py` `occupied_states`, `berry_phase_matrix`.

The rows of `occupied_states` are complex conjugates of the eigenvectors, and
the overlap conjugates them again. The phase of a chain with inversion is 0
or pi, where the sign is not seen. The script takes a winding with a phase of
a quarter turn.

Repro, `smallphysics/c3.py`:

````python
"""c3: topology.berry_phase_matrix returns minus the Berry phase of the
formula in docs/guide/topology.md, gamma = arg det prod_j U(k_j,k_j+1),
U_mn = <u_m(k_j)|u_n(k_j+1)>. The quantized 0 or pi of the SSH example hides
the sign; without inversion symmetry it is visible.
Reference 1: H(k) = -|u><u| with u = (cos th, sin th exp(2 pi i k)), where the
overlaps are c^2+s^2 exp(2 pi i/nk), so gamma is nk*arg of it by hand.
Reference 2: the Rice-Mele chain, the product of overlaps made here."""
import os, sys, time, warnings, io, contextlib
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

from dmrgpy import topology


def wrap(x): return float(np.angle(np.exp(1j*x)))


def loop(hk, nk): # the formula of the guide, lowest band
    us = [np.linalg.eigh(hk(k))[1][:, 0]
          for k in np.linspace(0., 1., nk, endpoint=False)]
    p = 1.
    for j in range(nk): p = p*np.vdot(us[j], us[(j+1) % nk])
    return float(np.angle(p))


def flat(s2):
    def hk(k):
        u = np.array([np.sqrt(1-s2), np.sqrt(s2)*np.exp(2j*np.pi*k)])
        return -np.outer(u, u.conj())
    return hk


def rice_mele(d, m):
    def hk(k):
        z = (1+d) + (1-d)*np.exp(2j*np.pi*k)
        return np.array([[m, np.conj(z)], [z, -m]])
    return hk


nk = 200
same, opposite = 0., 0.
for name, hk, exact in (
        ("winding s2=0.25", flat(0.25), nk*np.angle(.75+.25*np.exp(2j*np.pi/nk))),
        ("winding s2=0.40", flat(0.40), nk*np.angle(.60+.40*np.exp(2j*np.pi/nk))),
        ("Rice-Mele m=0.5", rice_mele(0.3, 0.5), None),
        ("Rice-Mele m=-0.5", rice_mele(0.3, -0.5), None),
        ("Rice-Mele d=-0.3", rice_mele(-0.3, 0.8), None)):
    ref = loop(hk, nk)
    got = float(topology.berry_phase_matrix(hk, nk=nk))
    print("%-17s dmrgpy %+.5f   formula of the guide %+.5f   by hand %s"
          % (name, got, ref, "-" if exact is None else "%+.5f" % wrap(exact)))
    if exact is not None: assert abs(wrap(exact-ref)) < 1e-8
    same = max(same, abs(wrap(got-ref)))
    opposite = max(opposite, abs(wrap(got+ref)))
print("max |got - ref| = %.2e, max |got + ref| = %.2e" % (same, opposite))
print("bound: got = ref within 1e-6; a sign error is got = -ref within 1e-6")
print("VERDICT:", "BUG" if same > 1e-6 and opposite < 1e-6 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
winding s2=0.25   dmrgpy -1.57070   formula of the guide +1.57070   by hand +1.57070
winding s2=0.40   dmrgpy -2.51322   formula of the guide +2.51322   by hand +2.51322
Rice-Mele m=0.5   dmrgpy +0.17942   formula of the guide -0.17942   by hand -
Rice-Mele m=-0.5  dmrgpy -0.17942   formula of the guide +0.17942   by hand -
Rice-Mele d=-0.3  dmrgpy +1.29489   formula of the guide -1.29489   by hand -
max |got - ref| = 3.14e+00, max |got + ref| = 0.00e+00
bound: got = ref within 1e-6; a sign error is got = -ref within 1e-6
VERDICT: BUG
````
### 84. `get_effective_hamiltonian_couplings` puts the coupling on a bond that the model does not have, and the bond depends on the order of the operators

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `smallphysics`

**Status**: FIXED in cb7f5dde. It raises a ValueError that names the group of
operators that the manifold does not separate
(`::test_a_coupling_that_the_manifold_does_not_determine_is_refused`,
`::test_the_same_coupling_is_unique_with_one_operator_per_dimer`).

**Where**: `src/dmrgpy/effectivehamiltonian.py` `acceptable_matrix`
(removed by the fix).

The model is two dimers coupled by the bond (2,3). In the low manifold the
four products between the dimers are the same matrix. A filter kept the first
one and dropped the others before the check of the rank. The result is 0.4 on
(1,3) in one order, and 0.4 on (4,2) in the reversed order, without a
warning.

Repro, `smallphysics/c4.py`:

````python
"""c4: get_effective_hamiltonian_couplings puts a coupling on a bond that the
model does not have, with no error, although fit_matrix promises a ValueError
when the couplings are not unique. The pre-filter acceptable_matrix drops
every operator parallel to one already kept, so the fit never sees the
dependence and the rank check passes.
Model: four spins 1/2, H = -J(Sz0 Sz1 + Sz2 Sz3) + j Sz1 Sz2, J=4, j=0.4. In
the four lowest states Sz0=Sz1 and Sz2=Sz3, so Sz1Sz2, Sz0Sz2, Sz0Sz3 and
Sz1Sz3 are one matrix. The model has only the bond (2,3) in the 1-based names.
Independent test: the answer must not depend on the order of the operators;
and the unfiltered fit (fit_matrix on the same matrices) must refuse."""
import os, sys, time, warnings, io, contextlib
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

from dmrgpy import spinchain
from dmrgpy import effectivehamiltonian as eh

J, j = 4.0, 0.4
sc = spinchain.Spin_Chain(["S=1/2"]*4)
sc.set_hamiltonian(-J*sc.Sz[0]*sc.Sz[1] - J*sc.Sz[2]*sc.Sz[3]
                   + j*sc.Sz[1]*sc.Sz[2])
es = np.real(sc.get_excited(n=6, mode="ED"))
print("levels", np.round(es, 4), "(n=4 is a clean cut)")

ops = eh.get_projection_operators(sc)
orders = {"default": None,
          "reversed": dict(reversed(list(ops.items())))}
found = {}
for name, o in orders.items():
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            c = eh.get_effective_hamiltonian_couplings(sc, mode="ED", n=4,
                                                       operators=o)
        found[name] = {k: float(np.real(v)) for k, v in c.items()}
        print("%-9s order: %s   warnings: %s"
              % (name, found[name], [str(a.message)[:60] for a in w]))
    except ValueError as e:
        print("%-9s order: ValueError %s" % (name, str(e)[:120]))

# the same fit without the pre-filter, on the products of different sites
_, ws = eh.get_manifold(sc, 4, mode="ED")
z = [eh.get_representation(ws, o) for o in sc.Sz]
h = eh.get_representation(ws, sc.hamiltonian)
d = {"Id": np.eye(4)}
for (a, b) in ((0, 2), (0, 3), (1, 2), (1, 3)): d[(a, b)] = z[a]@z[b]
print("spread of the four inter-dimer products on the manifold: %.1e"
      % max(np.max(np.abs(d[k]-d[(1, 2)])) for k in d if k != "Id"))
try: print("unfiltered fit:", eh.fit_matrix(h, d)) ; refused = False
except ValueError as e:
    print("unfiltered fit: ValueError", str(e)[:100]) ; refused = True

true = {frozenset(("S^z_2", "S^z_3"))}
wrong = any({frozenset(k) for k in c} != true for c in found.values())
orderdep = len(found) == 2 and {frozenset(k) for k in found["default"]} != \
    {frozenset(k) for k in found["reversed"]}
print("a returned bond is not the bond of the model:", wrong,
      "| the bond depends on the order of the operators:", orderdep)
print("bound: a returned set of bonds must be that of the model or the call "
      "must refuse, as the unfiltered fit does")
print("VERDICT:", "BUG" if wrong and refused else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
levels [-2.1 -2.1 -1.9 -1.9 -0.1 -0.1] (n=4 is a clean cut)
default   order: {('S^z_1', 'S^z_3'): 0.39999999999999986}   warnings: []
reversed  order: {('S^z_4', 'S^z_2'): 0.39999999999999986}   warnings: []
spread of the four inter-dimer products on the manifold: 0.0e+00
unfiltered fit: ValueError effectivehamiltonian: the 5 candidate operators are linearly dependent on this manifold (rank 2, so
a returned bond is not the bond of the model: True | the bond depends on the order of the operators: True
bound: a returned set of bonds must be that of the model or the call must refuse, as the unfiltered fit does
VERDICT: BUG
````
### 85. `spinchain_meanfield` at p=0 solves the chain by DMRG at every iteration, where the spins are free: 60 solves, 5.1 s for 0.085 s

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `smallphysics`

**Status**: FIXED in cb7f5dde, with the closed form of a spin in a field. The
committed code is 54 times faster with linear mixing and 6 times with
Broyden, with the same moments to 7e-15
(`::test_meanfield_of_free_spins_is_the_loop_over_solves`).

**Where**: `src/dmrgpy/meanfield.py` `spinchain_meanfield`.

Repro, `smallphysics/c5.py`:

````python
"""c5 (optimization): spinchain_meanfield at its default p=0 runs one full
DMRG solve and 3n expectation values per iteration, although H_MF is then
sum_i f_i.S_i, whose ground state is known by hand: <S_i> = -S_i f_i/|f_i|.
Proposed: iterate that formula and solve the chain once, at the end. The old
loop stays for p != 0 and when a field f_i vanishes (m_i undetermined).
Model: Heisenberg chain of 12 spins 1/2 in a transverse field, canted start.
"""
import os, sys, time, warnings, io, contextlib
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, "<src>")
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)

import tempfile
os.chdir(tempfile.mkdtemp()) # get_magnetization writes a file
from dmrgpy import spinchain, meanfield as mf

N = 12
KW = dict(mix=0.5, maxerror=1e-6, maxite=60)


def chain():
    sc = spinchain.Spin_Chain(["S=1/2"]*N)
    h = 0
    for i in range(N-1): h = h + sc.SS(i, i+1)
    for i in range(N): h = h + 0.5*sc.Sx[i] + 0.05*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


M0 = np.array([[-0.1, 0., -0.4*(-1)**i] for i in range(N)])
count = [0]


def proposed(sc, m0, mix, maxerror, maxite):
    sc0 = sc.copy()
    b, J, const = mf.decompose_spin_hamiltonian(sc0)
    S = (np.array([int(d) for d in sc0.sites]) - 1)/2.
    scale = mf._scale(b, J)
    mold = np.array(m0, dtype=float)
    count[0] = 0
    for ite in range(maxite):
        count[0] += 1
        f = np.real(b + mf._weiss_field(J, mold.astype(complex)))
        nrm = np.linalg.norm(f, axis=1)
        if np.min(nrm) < 1e-6*scale: raise RuntimeError("field vanishes: old loop")
        mnew = -S[:, None]*f/nrm[:, None]
        last = mold
        error = np.sum(np.abs(mnew-mold))
        mold = mix*mnew + (1.-mix)*mold
        if error < maxerror: break
    m = last.astype(complex) # the field of the last iteration, as the old loop
    dc = -np.einsum("ijab,ia,jb->", J, m, m)
    out = sc0.copy()
    out.set_hamiltonian(mf._mean_field_hamiltonian(
        out, [], b, const+dc, mf._weiss_field(J, m), 0.0))
    out.gs_energy()
    return out


def quiet(f):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = time.time() ; r = f() ; t = time.time()-t
    return t, r, buf.getvalue()


solve = [0., 0]
_gs = spinchain.Spin_Chain.gs_energy


def timed(self, *a, **k):
    t = time.time()
    try: return _gs(self, *a, **k)
    finally: solve[0] += time.time()-t ; solve[1] += 1


quiet(lambda: chain().gs_energy()) # warm up
spinchain.Spin_Chain.gs_energy = timed
t, _, out = quiet(lambda: mf.spinchain_meanfield(chain(), p=0.0, m0=M0, **KW))
spinchain.Spin_Chain.gs_energy = _gs
print("present code: %d solves, %.1f%% of %.2f s in gs_energy; converged: %s"
      % (solve[1], 100*solve[0]/t, t, "did not converge" not in out))
told, old = t, None
for _ in range(2):
    t, old, _o = quiet(lambda: mf.spinchain_meanfield(chain(), p=0.0, m0=M0, **KW))
    told = min(told, t)
tnew = 1e9
for _ in range(3):
    t, new, _o = quiet(lambda: proposed(chain(), M0, **KW))
    tnew = min(tnew, t)
mo, mn = [np.array(c.get_magnetization()) for c in (old, new)]
eo, en = [float(np.real(c.gs_energy())) for c in (old, new)]
hc = chain()
ec = sum(float(mn[:, i]@mn[:, i+1]) for i in range(N-1)) + sum(
    0.5*mn[0, i] + 0.05*(-1)**i*mn[2, i] for i in range(N)) # classical energy
dm, de = np.max(np.abs(mo-mn)), abs(eo-en)
print("iterations of the formula: %d; m of site 5: %s" % (count[0], np.round(mn[:, 5], 5)))
print("time: present %.3f s, proposed %.3f s, ratio %.1f" % (told, tnew, told/tnew))
print("max |m_old - m_new| = %.2e, |E_old - E_new| = %.2e, "
      "|E_new - classical energy of m_new| = %.2e" % (dm, de, abs(en-ec)))
print("bound: the same answer within 1e-5 and at least 1.3x faster")
print("VERDICT:", "BUG" if dm < 1e-5 and de < 1e-5 and told/tnew > 1.3 else "OK",
      "(BUG = the optimization holds)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
present code: 60 solves, 94.5% of 5.14 s in gs_energy; converged: False
iterations of the formula: 60; m of site 5: [-0.11637  0.       0.48627]
time: present 5.137 s, proposed 0.085 s, ratio 60.7
max |m_old - m_new| = 7.53e-15, |E_old - E_new| = 0.00e+00, |E_new - classical energy of m_new| = 2.25e-09
bound: the same answer within 1e-5 and at least 1.3x faster
VERDICT: BUG (BUG = the optimization holds)
````
**Reader**: the first test compared numbers only and passed on the old code.
It now counts the solves.

### 86. `get_fermionic_parity` returns 0 on `Spinful_F_Fermionic_Chain` where the parity is +1 or -1, and raises on native and mixed chains

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `models`

**Status**: FIXED in 22a373f8. The string is built from the types of the sites
(`fermionicparity.parity_strings`). NUMBERS CHANGE from 0 to +1 or -1
(`tests/test_audit_2026_12_23_models.py::test_parity_is_minus_one_to_the_number`,
`::test_parity_in_a_conserved_sector_on_ed`).

**Where**: `src/dmrgpy/fermionicparity.py`.

The code took the attribute `F` of the chain for the Fermi string. On this
chain `F` is the annihilation operator of the f orbital. A product of
annihilation operators has no expectation value, and the result is below
5e-14. The native and mixed chains have no attribute `F`.

Repro, `models/c1.py`:

````python
"""c1: MPS.get_fermionic_parity() is <prod_i F_i> over MBO.F. On
Spinful_F_Fermionic_Chain the attribute F is overwritten by the annihilators of
the f orbitals, so the value is <prod f_i> = 0 for a state of fixed N; the native
spinful and the mixed chain have no attribute F and the call raises.
Reference: free fermions, parity (-1)^N with N the number of negative levels,
and the interleaved spinful chain as control. Bound 1e-3."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
from dmrgpy import fermionchain, mixedchain


def quadratic(nm, k):
    """real symmetric one-body matrix with exactly k negative levels, the
    chemical potential in the middle of the gap above level k"""
    rng = np.random.default_rng(3)
    a = rng.normal(size=(nm, nm))
    a = a + a.T
    e = np.linalg.eigvalsh(a)
    a = a - 0.5*(e[k-1] + e[k])*np.eye(nm)
    e = np.linalg.eigvalsh(a)
    return a, float(np.sum(e[e < 0])), float(np.min(np.abs(e)))


def solve(chain, C, Cd, k, extra=0, e_extra=0.0):
    nm = len(C)
    a, e0, gap = quadratic(nm, k)
    h = extra
    for i in range(nm):
        for j in range(nm):
            h = h + a[i, j]*Cd[i]*C[j]
    chain.set_hamiltonian(h)
    chain.maxm, chain.nsweeps = 40, 20
    wf = chain.get_gs(mode="DMRG")
    n = sum(chain.vev(Cd[i]*C[i], mode="DMRG").real for i in range(nm))
    return wf, chain.gs_energy(mode="DMRG") - e0 - e_extra, n, gap


def case(label, itv, k):
    if label == "Spinful_Fermionic_Chain (control)":
        c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=itv)
        return c, solve(c, c.C, c.Cdag, k)
    if label == "Spinful_F_Fermionic_Chain":
        c = fermionchain.Spinful_F_Fermionic_Chain(2, itensor_version=itv)
        return c, solve(c, c.C, c.Cdag, k)
    if label == "Spinful_Fermionic_Chain_Native":
        c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=itv)
        return c, solve(c, c.C, c.Cdag, k)
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                            itensor_version=itv)
    C = [c.Cup[0], c.Cdn[0], c.Cup[2], c.Cdn[2]]
    Cd = [c.Cdagup[0], c.Cdagdn[0], c.Cdagup[2], c.Cdagdn[2]]
    return c, solve(c, C, Cd, k, extra=1.0*c.Sz[1], e_extra=-0.5)


def parity(wf, **kw):
    try:
        return complex(wf.get_fermionic_parity(**kw)).real
    except Exception as e:
        return "%s: %s" % (type(e).__name__, str(e)[:70])


bug, control_ok = False, True
for itv in BACKENDS:
    for label in ["Spinful_Fermionic_Chain (control)",
                  "Spinful_F_Fermionic_Chain",
                  "Spinful_Fermionic_Chain_Native",
                  "Mixed_Spin_Fermion_Chain"]:
        for k in (2, 3):   # even and odd particle number
            c, (wf, de, n, gap) = case(label, itv, k)
            exact = (-1.0)**k
            solved = abs(de) < 1e-5 and abs(n - k) < 1e-4
            got = [parity(wf), parity(wf, fpmode="iterative")]
            try:
                ed = parity(c.get_gs(mode="ED"))
            except Exception as e:
                ed = type(e).__name__
            bad = [isinstance(g, str) or abs(g - exact) > 1e-3 for g in got]
            print("%s | %s | N=%d gap=%.2f dE=%.1e <N>-N=%.1e | exact %+.0f |"
                  " full %s | iterative %s | ED %s"
                  % (itv, label, k, gap, de, n - k, exact, got[0], got[1], ed))
            if not solved:
                print("   (not converged, this row is not counted)")
            elif "control" in label:
                control_ok = control_ok and not any(bad)
            else:
                bug = bug or any(bad)
print("control chain right:", control_ok)
print("VERDICT: BUG" if bug and control_ok else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
python | Spinful_Fermionic_Chain (control) | N=2 gap=1.68 dE=7.1e-15 <N>-N=8.9e-16 | exact +1 | full 0.999999999999998 | iterative 0.9999999999999967 | ED 1.0000000000000004
python | Spinful_Fermionic_Chain (control) | N=3 gap=1.19 dE=-7.1e-15 <N>-N=0.0e+00 | exact -1 | full -1.0000000000000002 | iterative -1.0000000000000013 | ED -1.0
python | Spinful_F_Fermionic_Chain | N=2 gap=1.68 dE=6.2e-15 <N>-N=1.3e-15 | exact +1 | full -5.411435958405756e-17 | iterative -2.685129447825082e-17 | ED 1.0000000000000004
python | Spinful_F_Fermionic_Chain | N=3 gap=1.19 dE=5.3e-15 <N>-N=-4.4e-16 | exact -1 | full -4.550987460932444e-16 | iterative -4.632671490658554e-16 | ED -1.0
python | Spinful_Fermionic_Chain_Native | N=2 gap=1.68 dE=0.0e+00 <N>-N=-2.2e-16 | exact +1 | full AttributeError: 'Spinful_Fermionic_Chain_Native' object has no attribute 'F' | iterative AttributeError: 'Spinful_Fermionic_Chain_Native' obj
python | Spinful_Fermionic_Chain_Native | N=3 gap=1.19 dE=-7.1e-15 <N>-N=0.0e+00 | exact -1 | full AttributeError: 'Spinful_Fermionic_Chain_Native' object has no attribute 'F' | iterative AttributeError: 'Spinful_Fermionic_Chain_Native' obj
python | Mixed_Spin_Fermion_Chain | N=2 gap=1.74 dE=8.9e-16 <N>-N=-1.3e-15 | exact +1 | full AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F' | iterative AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribu
python | Mixed_Spin_Fermion_Chain | N=3 gap=1.96 dE=-1.4e-14 <N>-N=0.0e+00 | exact -1 | full AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F' | iterative AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribu
3 | Spinful_Fermionic_Chain (control) | N=2 gap=1.68 dE=2.7e-15 <N>-N=4.4e-16 | exact +1 | full 1.0 | iterative 1.000000000000003 | ED 1.0000000000000004
3 | Spinful_Fermionic_Chain (control) | N=3 gap=1.19 dE=-1.1e-14 <N>-N=8.9e-16 | exact -1 | full -1.0000000000000013 | iterative -1.0000000000000024 | ED -1.0
3 | Spinful_F_Fermionic_Chain | N=2 gap=1.68 dE=5.3e-15 <N>-N=4.4e-16 | exact +1 | full 1.4855007390398637e-14 | iterative 4.2426567097554184e-15 | ED 1.0000000000000004
3 | Spinful_F_Fermionic_Chain | N=3 gap=1.19 dE=-7.1e-15 <N>-N=-8.9e-16 | exact -1 | full 3.595824449891848e-14 | iterative 4.066702214038542e-14 | ED -1.0
3 | Spinful_Fermionic_Chain_Native | N=2 gap=1.68 dE=8.9e-16 <N>-N=0.0e+00 | exact +1 | full AttributeError: 'Spinful_Fermionic_Chain_Native' object has no attribute 'F' | iterative AttributeError: 'Spinful_Fermionic_Chain_Native' object ha
3 | Spinful_Fermionic_Chain_Native | N=3 gap=1.19 dE=0.0e+00 <N>-N=4.4e-16 | exact -1 | full AttributeError: 'Spinful_Fermionic_Chain_Native' object has no attribute 'F' | iterative AttributeError: 'Spinful_Fermionic_Chain_Native' object ha
3 | Mixed_Spin_Fermion_Chain | N=2 gap=1.74 dE=-2.7e-15 <N>-N=0.0e+00 | exact +1 | full AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F' | iterative AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F
3 | Mixed_Spin_Fermion_Chain | N=3 gap=1.96 dE=-1.1e-14 <N>-N=0.0e+00 | exact -1 | full AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F' | iterative AttributeError: 'Mixed_Spin_Fermion_Chain' object has no attribute 'F
control chain right: True
VERDICT: BUG
````
### 87. S^2 of a spin-2 site is 0 in the state m=-2 on the MPS backends, where it is 6

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `models`

**Status**: FIXED in 22a373f8 for the finite chains, which now write S(S+1)
times the identity for this name, and in b66a3b05 for the infinite ones. The
site table of "python" is corrected too. NUMBERS CHANGE: 4.8 to 6 in the
Heisenberg state of the script
(`::test_total_spin_of_a_spin_two`, `::test_s2_of_the_python_spin_sites`).

**Where**: `src/dmrgpy/pyitensor/sites/spin.py` `SpinTwoSite`, and the
headers of the spin-2 site of v3 and v2, from which the table was copied.

The last entry of the table is off the diagonal, at (m=-2, m=-1). On a mixed
chain ED gives 6.0 and DMRG 0.004. The vendored headers were not touched.

Repro, `models/c2.py`:

````python
"""c2: the operator "S2" of a spin-2 site has its last entry at (5,4)
instead of (5,5) (pyitensor/sites/spin.py, transcribed from spintwo.h), so it is
not S(S+1). Reference: S(S+1)=6, Sx^2+Sy^2+Sz^2 of the same state, and the ED of
the mixed chain. Control: spin 1. Bound 1e-3."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
from dmrgpy import spinchain, mixedchain


def s2_exact(c, i):
    return c.Sx[i]*c.Sx[i] + c.Sy[i]*c.Sy[i] + c.Sz[i]*c.Sz[i]


bug, control_ok = False, True
for itv in BACKENDS:
    for spin, S in (("S=1", 1.0), ("S=2", 2.0)):
        for label in ("field", "Heisenberg"):
            sc = spinchain.Spin_Chain([spin]*4, itensor_version=itv)
            h = 0
            for i in range(3):
                h = h + sc.SS(i, i+1)
            if label == "field":     # ground state |-S,-S,-S,-S>
                h = 20.0*sum(sc.Sz) + h
            sc.set_hamiltonian(h)
            sc.maxm, sc.nsweeps = 40, 12
            sc.get_gs(mode="DMRG")
            a = [sc.vev(sc.get_operator("S2", i), mode="DMRG").real
                 for i in range(4)]
            b = [sc.vev(s2_exact(sc, i), mode="DMRG").real for i in range(4)]
            err = max(abs(np.array(a) - S*(S+1)))
            ref = max(abs(np.array(b) - S*(S+1)))
            print(itv, spin, label, "vev(S2) =", np.round(a, 5),
                  "| from Sx,Sy,Sz =", np.round(b, 5), "| exact", S*(S+1))
            if spin == "S=1":
                control_ok = control_ok and err < 1e-5
            elif ref < 1e-5:
                bug = bug or err > 1e-3
# the same public call on the two solvers of one chain: the ED of the mixed
# chain knows the name "S2" and builds it from the spin matrices
for itv in BACKENDS:
    c = mixedchain.Mixed_Spin_Fermion_Chain(["S=2", "F", "S=2"],
                                            itensor_version=itv)
    # field on the spins, a polarized electron on the fermion location
    h = 5.0*(c.Sz[0] + c.Sz[2]) + 1.0*c.Sz[1] - 3.0*c.Nup[1] - 3.0*c.Ndn[1]
    h = h + 8.0*c.Nup[1]*c.Ndn[1] + 0.3*(c.Sx[0]*c.Sx[1] + c.Sx[1]*c.Sx[2])
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps = 40, 12
    o = c.get_operator("S2", 0)
    e, d = c.vev(o, mode="ED").real, c.vev(o, mode="DMRG").real
    print(itv, "mixed chain, S=2 site: vev(S2) ED %.5f DMRG %.5f" % (e, d))
    bug = bug or (abs(e - 6) < 1e-6 and abs(d - 6) > 1e-3)
print("spin-1 control right:", control_ok)
print("VERDICT: BUG" if bug and control_ok else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
python S=1 field vev(S2) = [2. 2. 2. 2.] | from Sx,Sy,Sz = [2. 2. 2. 2.] | exact 2.0
python S=1 Heisenberg vev(S2) = [2. 2. 2. 2.] | from Sx,Sy,Sz = [2. 2. 2. 2.] | exact 2.0
python S=2 field vev(S2) = [ 0. -0.  0. -0.] | from Sx,Sy,Sz = [6. 6. 6. 6.] | exact 6.0
python S=2 Heisenberg vev(S2) = [4.8 4.8 4.8 4.8] | from Sx,Sy,Sz = [6. 6. 6. 6.] | exact 6.0
3 S=1 field vev(S2) = [2. 2. 2. 2.] | from Sx,Sy,Sz = [2. 2. 2. 2.] | exact 2.0
3 S=1 Heisenberg vev(S2) = [2. 2. 2. 2.] | from Sx,Sy,Sz = [2. 2. 2. 2.] | exact 2.0
3 S=2 field vev(S2) = [-0.  0. -0.  0.] | from Sx,Sy,Sz = [6. 6. 6. 6.] | exact 6.0
3 S=2 Heisenberg vev(S2) = [4.8 4.8 4.8 4.8] | from Sx,Sy,Sz = [6. 6. 6. 6.] | exact 6.0
python mixed chain, S=2 site: vev(S2) ED 6.00000 DMRG 0.00375
3 mixed chain, S=2 site: vev(S2) ED 6.00000 DMRG 0.00375
spin-1 control right: True
VERDICT: BUG
````
### 88. `get_correlator(name="+-")` raises an IndexError on interleaved spinful chains and on mixed chains

`bug` (crash) &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `models`

**Status**: FIXED in 22a373f8 (`operatornames.name2MO`)
(`::test_ladder_names_where_an_orbital_holds_two_sites`).

**Where**: `src/dmrgpy/operatornames.py` `name2MO`.

The ladder operators were built with one entry per physical site, but `Sx` of
these chains has one entry per orbital.

Repro, `models/c3.py`:

````python
"""c3: the correlator name "+-" (S+_i, S-_j) raises IndexError on the
interleaved spinful chain and on the mixed chain, since name2MO loops over the
ns physical sites and Sx has one entry per orbital. Reference: the explicit pair,
and the native spinful chain as control. Bound 1e-8."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
from dmrgpy import fermionchain, mixedchain

es = np.linspace(-1.0, 6.0, 80)


def hubbard(c, orbitals):
    h = 0
    for a, b in zip(orbitals[:-1], orbitals[1:]):
        for cd, cc in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + cd[a]*cc[b] + cd[b]*cc[a]
    for a in orbitals:
        h = h + 4.0*c.Nup[a]*c.Ndn[a] - 2.0*(c.Nup[a] + c.Ndn[a])
        h = h + 0.1*c.Sz[a]
    return h


def chains(itv):
    c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=itv)
    c.set_hamiltonian(hubbard(c, [0, 1, 2]))
    yield "native (control)", c, 1
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version=itv)
    c.set_hamiltonian(hubbard(c, [0, 1, 2]))
    yield "interleaved", c, 1
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                            itensor_version=itv)
    h = hubbard(c, [0, 2]) + 0.1*c.Sz[1]
    for a in (0, 2):
        h = h + 0.5*(c.Sx[a]*c.Sx[1] + c.Sy[a]*c.Sy[1] + c.Sz[a]*c.Sz[1])
    c.set_hamiltonian(h)
    yield "mixed", c, 1


bug, control_ok = False, True
for itv in BACKENDS:
    for label, c, i in chains(itv):
        kw = dict(es=es, delta=0.3, submode="ED", mode="ED")
        pair = (c.Sx[i] + 1j*c.Sy[i], c.Sx[i] - 1j*c.Sy[i])
        _, ref = c.get_dynamical_correlator(name=pair, **kw)
        weight = np.trapezoid(np.real(ref), es)
        _, zz = c.get_dynamical_correlator(name="ZZ", i=i, j=i, **kw)
        _, zz0 = c.get_dynamical_correlator(name=(c.Sz[i], c.Sz[i]), **kw)
        try:
            _, y = c.get_dynamical_correlator(name="+-", i=i, j=i, **kw)
            err = np.max(np.abs(y - ref))
            res, fail = "max |string - pair| = %.1e" % err, err > 1e-8
        except Exception as e:
            res, fail = "%s: %s" % (type(e).__name__, e), True
        print(itv, "|", label, "| pair weight %.4f |" % weight,
              'name="ZZ" differs by %.1e |' % np.max(np.abs(zz - zz0)),
              'name="+-":', res)
        if "control" in label:
            control_ok = control_ok and not fail
        else:
            bug = bug or fail
print("control right:", control_ok)
print("VERDICT: BUG" if bug and control_ok else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
python | native (control) | pair weight 0.4901 | name="ZZ" differs by 0.0e+00 | name="+-": max |string - pair| = 0.0e+00
python | interleaved | pair weight 0.4901 | name="ZZ" differs by 0.0e+00 | name="+-": IndexError: list index out of range
python | mixed | pair weight 0.0000 | name="ZZ" differs by 0.0e+00 | name="+-": IndexError: list index out of range
3 | native (control) | pair weight 0.4901 | name="ZZ" differs by 0.0e+00 | name="+-": max |string - pair| = 0.0e+00
3 | interleaved | pair weight 0.4901 | name="ZZ" differs by 0.0e+00 | name="+-": IndexError: list index out of range
3 | mixed | pair weight 0.0000 | name="ZZ" differs by 0.0e+00 | name="+-": IndexError: list index out of range
control right: True
VERDICT: BUG
````
### 89. The ED of `Parafermionic_Chain` refuses a constant in H, and the ED of fermions refuses the public Fermi string `F`

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lenses `models`, `operators`

**Status**: FIXED in 22a373f8
(`::test_constant_in_a_parafermion_operator`, `::test_fermi_string_on_ed`).

**Where**: `src/dmrgpy/pyparafermion/parafermion.py`;
`src/dmrgpy/pyfermion/mbfermion.py` `get_operator`.

The identity was not registered on the parafermion sites, so `h + 1.5` raises
KeyError ('Id', 1). A default v3 chain of 2 sites goes to ED by itself, so it
is hit without asking for ED.

Repro, `models/c4.py`:

````python
"""c4: a constant in an operator (H+2.5, N-0.5, Id) raises KeyError on the
ED of a parafermion chain, which has no "Id" operator. Reference: E0+const and
<N>-0.5 from the operators without the constant; DMRG takes them. Bound 1e-6."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
from dmrgpy import parafermionchain


def attempt(f):
    try:
        return float(np.real(f()))
    except Exception as e:
        return "%s(%s)" % (type(e).__name__, e)


bug, control_ok = False, True
for Z in (3, 4):
    def build(const):
        pc = parafermionchain.Parafermionic_Chain(4, Z=Z,
                                                  itensor_version="python")
        h = 0.3*pc.N[0]
        for i in range(3):
            b = pc.Sigd[i]*pc.Sig[i+1]
            h = h - (b + b.get_dagger())
        for i in range(4):
            h = h - 1.5*(pc.Tau[i] + pc.Taud[i])
        if const:
            h = h + const
        pc.set_hamiltonian(h)
        pc.maxm, pc.nsweeps = 40, 12
        return pc
    p0, p1 = build(0), build(2.5)
    e0 = p0.gs_energy(mode="ED")
    d0, d1 = p0.gs_energy(mode="DMRG"), p1.gs_energy(mode="DMRG")
    n0 = p0.vev(p0.N[0], mode="ED").real
    e1 = attempt(lambda: p1.gs_energy(mode="ED"))
    v1 = attempt(lambda: p0.vev(p0.N[0] - 0.5, mode="ED"))
    vd = attempt(lambda: p0.vev(p0.N[0] - 0.5, mode="DMRG"))
    vi = attempt(lambda: p0.vev(p0.Id, mode="ED"))
    print("Z=%d E(H): ED %.8f DMRG %.8f" % (Z, e0, d0))
    print("Z=%d E(H+2.5): exact %.8f DMRG %.8f ED %s" % (Z, e0+2.5, d1, e1))
    print("Z=%d <N0-0.5>: exact %.8f DMRG %s ED %s" % (Z, n0-0.5, vd, v1))
    print("Z=%d <Id>: exact 1 ED %s" % (Z, vi))
    control_ok = control_ok and abs(d0-e0) < 1e-5 and abs(d1-e0-2.5) < 1e-5
    for got, ex in ((e1, e0+2.5), (v1, n0-0.5), (vi, 1.0)):
        bug = bug or isinstance(got, str) or abs(got-ex) > 1e-6
print("DMRG takes the constant:", control_ok)
print("VERDICT: BUG" if bug and control_ok else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
Z=3 E(H): ED -12.73668068 DMRG -12.73668068
Z=3 E(H+2.5): exact -10.23668068 DMRG -10.23668068 ED KeyError(('Id', 1))
Z=3 <N0-0.5>: exact -0.45727385 DMRG -0.4572738524728652 ED KeyError(('Id', 1))
Z=3 <Id>: exact 1 ED KeyError(('Id', 0))
Z=4 E(H): ED -12.97687847 DMRG -12.97687847
Z=4 E(H+2.5): exact -10.47687847 DMRG -10.47687847 ED KeyError(('Id', 1))
Z=4 <N0-0.5>: exact -0.40812389 DMRG -0.40812389322489395 ED KeyError(('Id', 1))
Z=4 <Id>: exact 1 ED KeyError(('Id', 0))
DMRG takes the constant: True
VERDICT: BUG
````
Repro, `operators/c2.py`:

````python
"""c2 (crash on valid input): a constant in a parafermion Hamiltonian, or its
public Id, raises KeyError with mode="ED" (and on itensor_version=3 with 2
sites, which falls back to ED), while DMRG answers. Reference: a dense
matrix built here. Second check: the public Fermi string F[i] of
Fermionic_Chain with mode="ED" against 1-2<N_i>."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import parafermionchain, fermionchain, cppext

w = np.exp(2j*np.pi/3)
sig = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=complex)
tau = np.diag([1, w, w**2])
C0 = 1.5
bad = {"Id": False, "F": False}


def put(m, i, n):
    out = np.eye(1)
    for k in range(n): out = np.kron(out, m if k == i else np.eye(3))
    return out


def reference(n):
    H = np.zeros((3**n, 3**n), dtype=complex)
    for i in range(n-1): H -= put(sig, i, n)@put(sig.conj().T, i+1, n)
    for i in range(n): H -= 0.6*put(tau, i, n)
    return np.linalg.eigvalsh(H + H.conj().T)[0]


def chain(n, v, c):
    pc = parafermionchain.Parafermionic_Chain(n, Z=3, itensor_version=v)
    pc.maxm, pc.nsweeps = 30, 15
    h = 0
    for i in range(n-1): h = h - pc.Sig[i]*pc.Sigd[i+1]
    for i in range(n): h = h - 0.6*pc.Tau[i]
    h = h + h.get_dagger()
    if c != 0: h = h + c
    pc.set_hamiltonian(h)
    return pc


def run(label, f, ref, what="Id"):
    try:
        x = f()
        print("%-46s %.10f  (reference %.10f)" % (label, np.real(x), ref))
        if abs(x-ref) > 1e-5: bad[what] = True
    except Exception as e:
        print("%-46s RAISED %s: %s" % (label, type(e).__name__, str(e)[:90]))
        bad[what] = True


E4 = reference(4)
for c in (0, C0):
    run("n=4 python DMRG, constant %.1f" % c,
        lambda: chain(4, "python", c).gs_energy(), E4+c)
    run("n=4 mode=ED, constant %.1f" % c,
        lambda: chain(4, "python", c).gs_energy(mode="ED"), E4+c)
pc = chain(4, "python", 0)
run("<Id> mode=DMRG", lambda: pc.vev(pc.Id), 1.0)
run("<Id> mode=ED", lambda: pc.vev(pc.Id, mode="ED"), 1.0)
if cppext.available(3):
    run("n=2 itensor_version=3, constant %.1f" % C0,
        lambda: chain(2, 3, C0).gs_energy(), reference(2)+C0)

n = 4
fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
h = 0
for i in range(n-1): h = h + fc.Cdag[i]*fc.C[i+1]
h = h + h.get_dagger() + 0.3*fc.N[0] - 0.4*fc.N[2]
fc.set_hamiltonian(h)
T = np.diag(np.ones(n-1), 1); T = T + T.T + np.diag([0.3, 0, -0.4, 0])
e, u = np.linalg.eigh(T)
occ = (np.abs(u[:, e < 0])**2).sum(axis=1)
run("<F_0> fermions DMRG", lambda: fc.vev(fc.F[0]), 1-2*occ[0], "F")
run("<F_0> fermions mode=ED", lambda: fc.vev(fc.F[0], mode="ED"), 1-2*occ[0],
    "F")
print("secondary, F on the ED of Fermionic_Chain:", "BUG" if bad["F"] else "OK")
print("VERDICT:", "BUG" if bad["Id"] else "OK", "(decided by the parafermion "
      "lines alone; bound: each answers within 1e-5 of the reference)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
n=4 python DMRG, constant 0.0                  -6.9995549977  (reference -6.9995549977)
n=4 mode=ED, constant 0.0                      -6.9995549977  (reference -6.9995549977)
n=4 python DMRG, constant 1.5                  -5.4995549977  (reference -5.4995549977)
n=4 mode=ED, constant 1.5                      RAISED KeyError: ('Id', 1)
<Id> mode=DMRG                                 1.0000000000  (reference 1.0000000000)
<Id> mode=ED                                   RAISED KeyError: ('Id', 0)
ITensor v3's two-site DMRG can't handle a chain this short (n=2 < 3 sites), using default ED routines
n=2 itensor_version=3, constant 1.5            RAISED KeyError: ('Id', 1)
<F_0> fermions DMRG                            0.1675431842  (reference 0.1675431842)
<F_0> fermions mode=ED                         RAISED ValueError: Unrecognised operator F
secondary, F on the ED of Fermionic_Chain: BUG
VERDICT: BUG (decided by the parafermion lines alone; bound: each answers within 1e-5 of the reference)
````
### 90. `Lindblad_Chain` refuses the quadratures X and P of a boson

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `models`

**Status**: FIXED in 22a373f8 (`::test_lindbladian_of_the_quadratures`).

**Where**: `src/dmrgpy/lindblad.py` `_TRANSPOSE`, `_SYMMETRIC`.

The vectorized equation needs the transpose of each operator. X is symmetric
and P is antisymmetric, and the tables did not have them. With the two entries
the Liouvillian equals the one of the same model written with A and Adag, to
1.8e-15.

Repro, `models/c5.py`:

````python
"""c5: Lindblad_Chain refuses the boson quadratures X and P, which
Bosonic_Chain defines, as it has no transpose for these names. Reference: the
driven damped cavity, <a> = -iF/(kappa/2+i delta), and the same model with
X = A+Adag, P = i(Adag-A). Bound 1e-4."""
import os, sys, warnings
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
from dmrgpy import bosonchain, lindblad
from dmrgpy.lindblad import Lindblad_Chain

F, delta, kappa = 0.03, 0.4, 1.0
exact = -1j*F/(kappa/2 + 1j*delta)   # d<a>/dt = 0 of the driven cavity


def cavity(quadratures, full=False):
    bc = bosonchain.Bosonic_Chain(2, maxnb=[4, 4], itensor_version="python")
    if quadratures:
        X, P = bc.X, bc.P
    else:   # the documented definitions, X = A+Adag and P = i(Adag-A)
        X = [bc.A[i] + bc.Adag[i] for i in range(2)]
        P = [1j*(bc.Adag[i] - bc.A[i]) for i in range(2)]
    H = sum(F*X[i] + delta*bc.N[i] for i in range(2))
    jumps = [np.sqrt(kappa)*bc.A[i] for i in range(2)]
    if full:  # X and P in the coupling and in the jumps too
        H = H + 0.2*X[0]*P[1] + 0.1*P[0]
        jumps = jumps + [0.3*P[0], (0.2+0.1j)*X[1]*bc.A[0]]
    return bc, Lindblad_Chain(bc, jumps, H=H)


def dense(lc):
    m = lc.doubled.get_ED_obj().get_operator(lc.L)
    return m.toarray() if hasattr(m, "toarray") else np.asarray(m)


bc, lc = cavity(False)
a = lc.get_spectrum(mode="ED")[2](bc.A[0], 0)
print("exact <a> =", exact, " with H = F (A+Adag) + delta N:", a)
control_ok = abs(a - exact) < 1e-4
try:
    bc, lc = cavity(True)
    ax = lc.get_spectrum(mode="ED")[2](bc.A[0], 0)
    print("with H = F X + delta N:", ax)
    bug = abs(ax - exact) > 1e-4
except Exception as e:
    print("with H = F X + delta N:", type(e).__name__, e)
    bug = True
# the proposed fix: X is symmetric, P antisymmetric in the number basis
lindblad._TRANSPOSE.update({"X": (1.0, "X"), "P": (-1.0, "P")})
La, Lx = dense(cavity(False, True)[1]), dense(cavity(True, True)[1])
print("with the fix: max |L[X,P] - L[A,Adag]| = %.1e, max |L| = %.2f"
      % (np.max(np.abs(La - Lx)), np.max(np.abs(La))))
print("control right:", control_ok)
print("VERDICT: BUG" if bug and control_ok else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
exact <a> = (-0.029268292682926828-0.036585365853658534j)  with H = F (A+Adag) + delta N: (-0.029268292477143205-0.036585365596429074j)
with H = F X + delta N: ValueError Lindblad_Chain: no transpose known for the operator name 'X'; spin and boson operators only
with the fix: max |L[X,P] - L[A,Adag]| = 1.8e-15, max |L| = 6.72
control right: True
VERDICT: BUG
````
### 91. A Dzyaloshinskii-Moriya term is refused in a conserved Sz sector when its two products name the sites in opposite order

`bug` (crash) &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `operators`

**Status**: FIXED in 22a373f8. The factors of each term are sorted by site,
with the sign of exchanged fermions, before equal terms are added, on
"python" and on v3
(`::test_dzyaloshinskii_moriya_term_in_a_sector`,
`::test_hopping_written_in_both_orders_in_a_sector`,
`::test_reordered_fermion_terms_cancel`).

**Where**: `combine_terms` of `src/dmrgpy/pyitensor/sector.py` and of
`src/dmrgpy/mpscpp3/mo_terms.h`; `src/dmrgpy/multioperatortk/charge.py`.

D (Sx_i Sy_j - Sx_j Sy_i) conserves Sz, because the double flips of the two
products cancel. They were compared as written, so Sm_i Sm_j and Sm_j Sm_i
were two different terms and both stayed. The error says that H changes Sz.
For the same reason `conserved_qn_names(H)` returned no Sz. ED takes the term,
and DMRG takes it when the second product is written Sy_i Sx_j.

Repro, `operators/c1.py`:

````python
"""c1 (crash on valid input): a Dzyaloshinskii-Moriya term along z written as
D*(Sx[i]*Sy[j] - Sx[j]*Sy[i]) conserves Sz, but in a conserved sector the
DMRG backends refuse it, since combine_terms compares the factor strings
without sorting them by site. The same operator with the second product
written Sy[i]*Sx[j] is accepted. Reference: a dense matrix built here and
restricted to the sector, and mode="ED"."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain, cppext
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.multioperatortk import charge

n, D = 6, 0.7
sp = np.array([[0, 1], [0, 0]], dtype=complex)
loc = {"x": (sp+sp.T)/2, "y": (sp-sp.T)/2j, "z": np.diag([0.5, -0.5])+0j}


def dense(a, i):
    out = np.eye(1)
    for k in range(n):
        out = np.kron(out, loc[a] if k == i else np.eye(2))
    return out


S = {(a, i): dense(a, i) for a in "xyz" for i in range(n)}
H = sum(S[a, i]@S[a, i+1] for a in "xyz" for i in range(n-1)) \
    + D*sum(S["x", i]@S["y", i+1] - S["x", i+1]@S["y", i] for i in range(n-1))
SZ = sum(S["z", i] for i in range(n))
print("reference: |[H, Sz_tot]| = %.1e" % np.abs(H@SZ-SZ@H).max())
sel = np.abs(np.diag(SZ).real) < 1e-9
ref = np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0]
print("reference energy at Sz=0  %.10f" % ref)


def chain(v, swapped):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    sc.maxm, sc.nsweeps = 40, 12
    h = 0
    for i in range(n-1):
        h = h + sc.SS(i, i+1)
        if swapped: dm = sc.Sx[i]*sc.Sy[i+1] - sc.Sx[i+1]*sc.Sy[i]
        else: dm = sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1]
        h = h + D*dm
    sc.set_hamiltonian(h)
    return sc, h


def solve(v, swapped, mode):
    try:
        sc, h = chain(v, swapped)
        sc.set_conserved_sector(Sz=0)
        return sc.gs_energy(mode=mode)
    except Exception as e:
        print("     %s: %s" % (type(e).__name__, str(e)[:150]))
        return None


bad = False


def rows(v):
    global bad
    for swapped in (False, True):
        for mode in ("ED", "DMRG"):
            e = solve(v, swapped, mode)
            print("v=%-6s Sx_j*Sy_i order=%-5s mode=%-4s energy - reference = %s"
                  % (v, swapped, mode, "RAISED" if e is None else "%.1e" % (e-ref)),
                  flush=True)
            if e is None or abs(e-ref) > 1e-6: bad = True


rows("python")
for swapped in (False, True):
    sc, h = chain("python", swapped)
    q = charge.conserved_qn_names(sc, h)
    print("conserved_qn_names, Sx_j*Sy_i order=%s: %s" % (swapped, q))
    if tuple(q) != ("Sz",): bad = True

# the proposed fix, on "python": factors sorted by site (stable), the names
# being local operators after the Jordan-Wigner transformation
old = sectortk.combine_terms
sectortk.combine_terms = lambda terms: old(
    [(c, sorted(f, key=lambda x: x[1])) for c, f in terms])
e = solve("python", True, "DMRG")
print("with sorted factors, python: energy - reference = %s"
      % ("RAISED" if e is None else "%.1e" % (e-ref)), flush=True)
sectortk.combine_terms = old
if cppext.available(3): rows(3)   # last: compiled code
print("VERDICT:", "BUG" if bad else "OK",
      "(bound: every spelling answers within 1e-6 of the reference)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
reference: |[H, Sz_tot]| = 0.0e+00
reference energy at Sz=0  -2.8634678835
v=python Sx_j*Sy_i order=False mode=ED   energy - reference = 8.9e-16
v=python Sx_j*Sy_i order=False mode=DMRG energy - reference = -2.7e-15
v=python Sx_j*Sy_i order=True  mode=ED   energy - reference = 8.9e-16
     ValueError: conserved-sector mode (Sz=0): the term S+(1)*S+(2) changes the conserved quantum numbers by Sz=4 -- every operator built on a chain with a sector set
v=python Sx_j*Sy_i order=True  mode=DMRG energy - reference = RAISED
conserved_qn_names, Sx_j*Sy_i order=False: ('Sz',)
conserved_qn_names, Sx_j*Sy_i order=True: ()
with sorted factors, python: energy - reference = -2.2e-15
v=3      Sx_j*Sy_i order=False mode=ED   energy - reference = 8.9e-16
v=3      Sx_j*Sy_i order=False mode=DMRG energy - reference = -8.9e-16
v=3      Sx_j*Sy_i order=True  mode=ED   energy - reference = 8.9e-16
     ValueError: Conserved-sector mode (Sz=0): the term S+(1)*S+(2) changes the conserved quantum numbers by Sz=4 -- every operator built on a chain with a sector set
v=3      Sx_j*Sy_i order=True  mode=DMRG energy - reference = RAISED
VERDICT: BUG (bound: every spelling answers within 1e-6 of the reference)
````
**Reader**: the test with fermions passed on the old code. It was rewritten so
that it fails there.

### 92. The first sweep of the "python" MPO builder uses an SVD where a QR is enough: 4.4 s for 2.3 s at 80 sites with long-range terms

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `operators`

**Status**: FIXED in 22a373f8 (`::test_mpo_build_with_the_qr_sweep`).

**Where**: `src/dmrgpy/pyitensor/mpobuilder.py` `to_mpo`.

This sweep truncates nothing and reads no singular value. The gain is 1.54,
1.78 and 1.92 at 30, 60 and 80 sites. In a ground state the MPO is built once,
so the gain there is small.

Repro, `operators/c3.py`:

````python
"""c3 (optimization): the exact first sweep of mpobuilder.to_mpo on "python"
takes a complex SVD (after a Gram eigendecomposition that is thrown away) at
every bond of the finite-state machine, although no singular value is used.
For a long-range H the machine has bond 3(i+1)+2 at site i. Proposed: the
same sweep with qr_split, then the present truncating return sweep.
Times the build, the public toMPO, and the share in a gs_energy call;
compares the operators in the Hilbert-Schmidt norm, and densely at L=8."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import spinchain
from dmrgpy.pyitensor import chain as pch, mpobuilder as mb
from dmrgpy.pyitensor.autompo import AutoMPO, HTerm
from dmrgpy.pyitensor.mpscontainer import _link_at
from dmrgpy.pyitensor.svd import qr_split

OLD = mb.to_mpo
SPENT = {"build": 0.0, "first": 0.0}


def to_mpo_qr(ampo, cutoff=0.0, maxdim=None):
    """mpobuilder.to_mpo with the exact sweep by QR"""
    if not ampo.terms: return mb._zero_mpo(ampo.sites)
    up = mb._unit_scale_up(max(abs(t.coef) for t in ampo.terms))
    if up != 1.0:
        scaled = AutoMPO(ampo.sites)
        for t in ampo.terms:
            u = HTerm(t.coef*up)
            u.ops = list(t.ops)
            scaled.terms.append(u)
        result = to_mpo_qr(scaled, cutoff=cutoff, maxdim=maxdim)
        c = result.center or 1
        result.set_A(c, result.A(c)*(1.0/up))
        return result
    result = mb._automaton_mpo(ampo)
    n = result.length()
    if n > 1:
        f = mb._bond_cutoff_factor(ampo)
        if f < 1.0 and cutoff > 0.0:
            cutoff = min(cutoff, max(cutoff*f, mb.MPO_CUTOFF_FLOOR))
        for i in range(result.center, n):
            T, nxt = result.A(i), result.A(i+1)
            right = _link_at(result, i, i+1)
            Q, R, _ = qr_split(T, [k for k in T.inds if k != right],
                               orthonormal="left")
            result.set_A(i, Q)
            result.set_A(i+1, R*nxt)
        result.center = n
        result.position(1, cutoff=cutoff, maxdim=maxdim)
    return result


def arrays(M, sites):
    """The tensors as (left, s, s', right)"""
    n, out = M.length(), []
    for i in range(1, n+1):
        s = sites.si(i)
        l, r = _link_at(M, i, i-1), _link_at(M, i, i+1)
        order = [x for x in (l, s, s.prime(1), r) if x is not None]
        a = np.asarray(M.A(i).transpose_to(order))
        out.append(a.reshape(l.dim if l is not None else 1, s.dim, s.dim,
                             r.dim if r is not None else 1))
    return out


def hs(A, B):
    """Tr(A^dag B)"""
    env = np.ones((1, 1), dtype=complex)
    for a, b in zip(A, B):
        t = np.tensordot(env, b, (1, 0))              # la s s' rb
        env = np.tensordot(a.conj(), t, ((0, 1, 2), (0, 1, 2)))
    return env[0, 0]


def full(A):
    out = A[0]
    for a in A[1:]:
        t = np.tensordot(out, a, (3, 0))              # 1 S S' s s' r
        t = t.transpose(0, 1, 3, 2, 4, 5)
        out = t.reshape(1, t.shape[1]*t.shape[2], t.shape[3]*t.shape[4], -1)
    return out[0, :, :, 0]


def long_range(L):
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version="python")
    rng = np.random.RandomState(L)
    h = 0
    for i in range(L):
        for j in range(i+1, L):
            h = h + (1.0/(j-i)**2)*sc.SS(i, j)
        h = h + 0.1*rng.rand()*sc.Sz[i]
    return sc, h


def best(f, k=3):
    ts = []
    for _ in range(k):
        t0 = time.time(); out = f(); ts.append(time.time()-t0)
    return min(ts), out


ok, speed = True, []
sc, h = long_range(8)
ampo = AutoMPO.from_terms(sc._session.sites, h.to_terms())
a = full(arrays(OLD(ampo, cutoff=1e-14), sc._session.sites))
b = full(arrays(to_mpo_qr(ampo, cutoff=1e-14), sc._session.sites))
d = np.abs(a-b).max()/np.abs(a).max()
print("L=8 dense, relative max difference %.1e" % d)
ok = ok and d < 1e-6
for L in (30, 60, 80):
    sc, h = long_range(L)
    sites = sc._session.sites
    ampo = AutoMPO.from_terms(sites, h.to_terms())
    k = 3 if L < 80 else 2
    tm, m = best(lambda: mb._automaton_mpo(ampo), k)
    t0, A = best(lambda: OLD(ampo, cutoff=1e-14, maxdim=5000), k)
    t1, B = best(lambda: to_mpo_qr(ampo, cutoff=1e-14, maxdim=5000), k)
    A, B = arrays(A, sites), arrays(B, sites)
    aa, bb, ab = hs(A, A).real, hs(B, B).real, hs(A, B).real
    diff = np.sqrt(abs(aa+bb-2*ab)/aa)
    pch.to_mpo = OLD; p0, _ = best(lambda: sc.toMPO(h), k)
    pch.to_mpo = to_mpo_qr; p1, _ = best(lambda: sc.toMPO(h), k)
    pch.to_mpo = OLD
    print("L=%d terms=%d final bonds %d %d | machine %.3f s | to_mpo %.3f -> "
          "%.3f s (x%.2f) | sc.toMPO %.3f -> %.3f s (x%.2f) | rel. diff %.1e "
          "(floor 1e-8)" % (L, len(ampo.terms), max(x.shape[3] for x in A),
          max(x.shape[3] for x in B), tm, t0, t1, t0/t1, p0, p1, p0/p1, diff))
    speed.append(min(p0/p1, t0/t1))
    ok = ok and diff < 1e-6


def timed(f):
    def g(*args, **kw):
        t0 = time.time(); out = f(*args, **kw)
        SPENT["build"] += time.time()-t0
        return out
    return g


es = []
for name, f in (("present", OLD), ("QR", to_mpo_qr)):
    sc, h = long_range(24)
    sc.maxm, sc.nsweeps = 20, 6
    SPENT["build"] = 0.0
    pch.to_mpo = timed(f)
    t0 = time.time(); sc.set_hamiltonian(h); es.append(sc.gs_energy())
    t = time.time()-t0
    print("gs_energy L=24 maxm=20 %-8s E=%.8f total %.2f s, of it to_mpo %.2f s"
          " (%.0f per cent)" % (name, es[-1], t, SPENT["build"],
                                100*SPENT["build"]/t))
pch.to_mpo = OLD
print("VERDICT:", "BUG (faster, same operator)" if ok and speed[-1] >= 1.3
      else "OK", "(bounds: to_mpo and sc.toMPO both at least 1.3x faster at L=80, relative "
      "difference below 1e-6)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
L=8 dense, relative max difference 2.4e-14
L=30 terms=1335 final bonds 21 21 | machine 0.033 s | to_mpo 0.166 -> 0.107 s (x1.54) | sc.toMPO 0.174 -> 0.117 s (x1.49) | rel. diff 1.0e-07 (floor 1e-8)
L=60 terms=5370 final bonds 23 23 | machine 0.233 s | to_mpo 1.612 -> 0.905 s (x1.78) | sc.toMPO 1.591 -> 0.929 s (x1.71) | rel. diff 8.1e-08 (floor 1e-8)
L=80 terms=9560 final bonds 25 25 | machine 0.624 s | to_mpo 4.432 -> 2.309 s (x1.92) | sc.toMPO 4.389 -> 2.302 s (x1.91) | rel. diff 9.6e-08 (floor 1e-8)
gs_energy L=24 maxm=20 present  E=-9.76217572 total 0.75 s, of it to_mpo 0.09 s (12 per cent)
gs_energy L=24 maxm=20 QR       E=-9.76217572 total 0.79 s, of it to_mpo 0.14 s (18 per cent)
VERDICT: BUG (faster, same operator) (bounds: to_mpo and sc.toMPO both at least 1.3x faster at L=80, relative difference below 1e-6)
````
### 93. The fit of effective couplings applies each operator n^2 times for n states: 5.2 times the time of the whole call on ED with 3 sites

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `operators`

**Status**: FIXED in cb7f5dde
(`tests/test_audit_2026_12_23_smallmods.py::test_representation_is_the_matrix_of_the_operator`).

**Where**: `src/dmrgpy/effectivehamiltonian.py` `get_representation`.

The product of the operator and a state was computed again for every bra. With
`method="full"` the whole call gains 2.84 and 5.24 on ED at 2 and 3 sites,
2.07 on "python" and 1.20 on v3.

Repro, `operators/c4.py`:

````python
"""c4 (optimization): effectivehamiltonian.get_representation applies the
operator to |w_j> again for every i, n^2 applications (each one builds the
operator) where n are enough. Every fitted operator goes through it: 9 N^2
of them in get_effective_hamiltonian_couplings(method="full"). Hubbard
cluster at large U with the single-occupancy projector."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
from dmrgpy import fermionchain, cppext
from dmrgpy import effectivehamiltonian as eh

OLD = eh.get_representation
GET = eh.get_manifold


def new(ws, op):
    ne = len(ws)
    h = np.zeros((ne, ne), dtype=np.complex128)
    for j in range(ne):
        v = op*ws[j]
        for i in range(ne): h[i, j] = ws[i].overlap(v)
    return h


def hubbard(n, v):
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=v)
    fc.maxm, fc.nsweeps = 60, 30
    h = 0
    for i in range(n-1):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h + h.get_dagger()
    for i in range(n): h = h + 20.0*(fc.Nup[i]-.5)*(fc.Ndn[i]-.5)
    fc.set_hamiltonian(h)
    return fc


gains, ok = [], True
cases = [(2, "python", "ED"), (3, "python", "ED"), (2, "python", "DMRG")]
if cppext.available(3): cases.append((2, 3, "DMRG"))
for n, v, mode in cases:
    fc = hubbard(n, v)
    Q = eh.single_occupancy_projector(fc)
    t0 = time.time(); man = GET(fc, 2**n, mode=mode); ts = time.time()-t0
    eh.get_manifold = lambda self, n, mode="DMRG": man   # same states for both
    for method in ("single", "full"):
        if n == 3 and method == "single": continue
        res, tt = [], []
        for f in (OLD, new):
            eh.get_representation = f
            best = 1e9
            for _ in range(2 if n == 2 else 1):
                t0 = time.time()
                c = eh.get_effective_hamiltonian_couplings(fc, n=2**n,
                        mode=mode, method=method, projector=Q)
                best = min(best, time.time()-t0)
            res.append(c); tt.append(best)
        keys = set(res[0]) | set(res[1])
        d = max(abs(res[0].get(k, 0)-res[1].get(k, 0)) for k in keys)
        whole = (ts+tt[0])/(ts+tt[1])
        print("sites=%d v=%s mode=%s method=%-6s eigenstates %.2f s, fit %.2f ->"
              " %.2f s (x%.1f), whole call x%.2f, J_zz=%.8f, max difference "
              "%.1e" % (n, v, mode, method, ts, tt[0], tt[1], tt[0]/tt[1],
              whole, np.real(res[1].get(("S^z_1", "S^z_2"), 0)), d))
        ok = ok and d < 1e-8
        if method == "full": gains.append(whole)
    eh.get_manifold, eh.get_representation = GET, OLD
print("reference: exact J of the dimer at U=20: %.8f"
      % ((np.sqrt(20.0**2+16)-20.0)/2))
print("VERDICT:", "BUG (faster, same couplings)" if ok and max(gains) >= 1.3
      else "OK", "(bounds: a whole call with method='full' at least 1.3x "
      "faster, couplings equal to 1e-8)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
sites=2 v=python mode=ED method=single eigenstates 0.02 s, fit 0.04 -> 0.01 s (x4.9), whole call x2.07, J_zz=0.19803903, max difference 0.0e+00
sites=2 v=python mode=ED method=full   eigenstates 0.02 s, fit 0.12 -> 0.03 s (x4.3), whole call x2.84, J_zz=0.19803903, max difference 0.0e+00
sites=3 v=python mode=ED method=full   eigenstates 0.01 s, fit 0.54 -> 0.10 s (x5.7), whole call x5.24, J_zz=0.19803436, max difference 0.0e+00
sites=2 v=python mode=DMRG method=single eigenstates 0.43 s, fit 0.32 -> 0.12 s (x2.6), whole call x1.36, J_zz=0.19803903, max difference 0.0e+00
sites=2 v=python mode=DMRG method=full   eigenstates 0.43 s, fit 1.59 -> 0.55 s (x2.9), whole call x2.07, J_zz=0.19803903, max difference 0.0e+00
sites=2 v=3 mode=DMRG method=single eigenstates 0.96 s, fit 0.07 -> 0.04 s (x2.0), whole call x1.04, J_zz=0.19803903, max difference 0.0e+00
sites=2 v=3 mode=DMRG method=full   eigenstates 0.96 s, fit 0.39 -> 0.17 s (x2.3), whole call x1.20, J_zz=0.19803903, max difference 0.0e+00
reference: exact J of the dimer at U=20: 0.19803903
VERDICT: BUG (faster, same couplings) (bounds: a whole call with method='full' at least 1.3x faster, couplings equal to 1e-8)
````
### 94. `submode="TDZ"` at its default angle loses the lines at high energy when delta is small: 0.10 of the peak off at delta=0.025, with no warning

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `spectral2`

**Status**: FIXED in 9431689f. With `alpha0=None` the angle follows the total
time and the energy reach of the operators, with 0.1 as its largest value. A
curve that the last order still moves by more than `LAST_ORDER_TOL=3e-2` of
the peak is warned. NUMBERS CHANGE: the error at delta 0.1, 0.05 and 0.025
goes from 2.9e-3, 1.4e-2 and 1.0e-1 to 2.7e-3, 2.6e-3 and 2.2e-3 of the peak
(`tests/test_audit_2026_12_23_spectral2.py::test_tdz_keeps_the_high_lines_at_its_default_angle`).

**Where**: `src/dmrgpy/tdz.py` `_reconstruct_real_axis`,
`dynamical_correlator_tdz`.

TDZ evolves on a contour in complex time and comes back to real time with a
Taylor series. The parameter of this series is the angle times the energy of
the line times the total time over 2 pi, and not the angle alone. A smaller
delta needs a longer time, so at a fixed angle the series fails first for the
highest lines. The total weight is still right, so a sum rule does not find
it. The control `submode="TD"` is 2.2e-3 to 2.4e-3 off.

Repro, `spectral2/c1.py`:

````python
"""c1: submode="TDZ" at its defaults (alpha0=0.1, n_max=4) loses the weight of
every line whose energy D is not small against delta/alpha0.

The complex contour damps a line by e^{-x}, x(t) = alpha0 D (1-e^{-w0 t})/w0,
w0 = 2 pi/T, T = damping_periods/delta, so x(T) ~ 0.95 alpha0 D/delta. The
real axis is rebuilt with the Taylor series cut at n_max=4, so the line comes
back multiplied by P(x) = e^{-x} sum_{n<=4} x^n/n! (to leading order in
alpha0), which is far from 1 once x > 2.

6-site Heisenberg chain, <Sz_0 Sz_0>. References: a dense Lehmann sum built
here, and submode="TD" with predict=False, which shares the frequency stage
and the time window with TDZ (the control)."""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext, tdz
print("dmrgpy from", dmrgpy.__file__)

n = 6
backend = 3 if cppext.available(3) else "python"
deltas = [0.1, 0.05, 0.025] if backend == 3 else [0.1, 0.05]
print("backend", backend)

# dense reference
sx = np.array([[0, .5], [.5, 0]]); sz = np.diag([.5, -.5])
sy = np.array([[0, -.5j], [.5j, 0]])
def at(o, i):
    out = np.eye(1)
    for j in range(n):
        out = np.kron(out, o if j == i else np.eye(2))
    return out
H = sum(at(s, i) @ at(s, i+1) for s in (sx, sy, sz) for i in range(n-1))
E, V = np.linalg.eigh(H)
M = np.abs(V.conj().T @ at(sz, 0) @ V[:, 0])**2
D = E - E[0]
keep = M > 1e-10
M, D = M[keep], D[keep]
print("lines D:", np.round(D[M > 1e-3], 3), "weights:", np.round(M[M > 1e-3], 4))
es = np.linspace(0.0, 4.0, 401)
def lehmann(delta):
    return sum(m*delta/np.pi/((es-d)**2+delta**2) for m, d in zip(M, D))

def toy(delta, alpha0, dt=0.1, n_max=4):
    """TDZ's own contour and reconstruction with the exact exponentials"""
    nt = int(6/delta/dt)
    ts = dt*np.arange(nt+1); w0 = 2*np.pi/(nt*dt)
    f = np.exp(-ts*w0); dz = np.exp(-1j*alpha0*f)
    z = tdz._cumtrapz0(dz, dt)
    J = {k: tdz._cumtrapz0(-1j*(-1j*f)**k*dz, dt) for k in range(1, n_max+1)}
    phi = {k: sum(m*d**k*np.exp(-1j*z*d) for m, d in zip(M, D))
           for k in range(n_max+1)}
    c = tdz._reconstruct_real_axis(alpha0, n_max, J, phi)[:nt]
    _, y = tdz._fourier_transform_correlator(ts[:nt], np.conj(c), dt, es=es,
                                             delta=delta)
    return np.real(y)

sc = spinchain.Spin_Chain(["S=1/2"]*n)
sc.setup_python() if backend == "python" else sc.setup_cpp(version=3)
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
sc.maxm, sc.nsweeps = 20, 12      # 20 is above the full bond dimension 8
sc.gs_energy()
name = (sc.Sz[0], sc.Sz[0])
worst, control = 0., 0.
seen = []
W = es[1]-es[0]
for delta in deltas:
    ref = lehmann(delta); pk = ref.max()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t0 = time.time()
        _, y = sc.get_dynamical_correlator(submode="TDZ", name=name, es=es,
                                           delta=delta)
        t1 = time.time()
    seen += [str(q.message)[:120] for q in w]
    _, ytd = sc.get_dynamical_correlator(submode="TD", name=name, es=es,
                                         delta=delta, predict=False)
    y, ytd = np.real(y), np.real(ytd)
    a, b = np.max(abs(y-ref))/pk, np.max(abs(ytd-ref))/pk
    worst, control = max(worst, a), max(control, b)
    i2 = np.argmax(np.where(es > 1.2, ref, 0))
    print("delta %.2f: max|y-exact|/peak  TDZ %.3e  TD %.3e  | highest line at "
          "w=%.2f: exact %.4f TDZ %.4f TD %.4f | weight on es: exact %.4f TDZ "
          "%.4f TD %.4f | toy (exact exponentials) off exact %.3e, off TDZ %.1e"
          " | %.1f s" % (delta, a, b, es[i2], ref[i2], y[i2], ytd[i2],
          ref.sum()*W, y.sum()*W, ytd.sum()*W, np.max(abs(toy(delta, .1)-ref))/pk,
          np.max(abs(toy(delta, .1)-y))/pk, t1-t0))
# the remedy: alpha0 no larger than w0/D
delta = deltas[-1]; ref = lehmann(delta)
a0 = (2*np.pi*delta/6)/D[M > 1e-3].max()
_, y = sc.get_dynamical_correlator(submode="TDZ", name=name, es=es,
                                   delta=delta, alpha0=a0)
print("delta %.2f with alpha0 = w0/Dmax = %.4f: max|y-exact|/peak %.3e"
      % (delta, a0, np.max(abs(np.real(y)-ref))/ref.max()))
print("warnings of the TDZ calls:", seen)
bad = worst > 0.05 and control < 0.02 and not any("alpha0" in s for s in seen)
print("bound: TDZ off by more than 0.05 of the peak, silently, with the TD "
      "control below 0.02: worst %.3e control %.3e" % (worst, control))
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backend 3
lines D: [0.492 1.072 1.072 1.479 1.621 2.008] weights: [0.1104 0.0916 0.0066 0.0334 0.0044 0.0015]
delta 0.10: max|y-exact|/peak  TDZ 2.902e-03  TD 2.422e-03  | highest line at w=1.48: exact 0.1329 TDZ 0.1322 TD 0.1325 | weight on es: exact 0.2367 TDZ 0.2367 TD 0.2367 | toy (exact exponentials) off exact 2.902e-03, off TDZ 2.7e-09 | 4.2 
delta 0.05: max|y-exact|/peak  TDZ 1.370e-02  TD 2.332e-03  | highest line at w=1.48: exact 0.2272 TDZ 0.2183 TD 0.2264 | weight on es: exact 0.2433 TDZ 0.2433 TD 0.2433 | toy (exact exponentials) off exact 1.370e-02, off TDZ 3.4e-09 | 8.7 
delta 0.03: max|y-exact|/peak  TDZ 1.023e-01  TD 2.215e-03  | highest line at w=1.48: exact 0.4328 TDZ 0.3323 TD 0.4316 | weight on es: exact 0.2466 TDZ 0.2466 TD 0.2466 | toy (exact exponentials) off exact 1.023e-01, off TDZ 2.0e-06 | 14.5
delta 0.03 with alpha0 = w0/Dmax = 0.0130: max|y-exact|/peak 2.214e-03
warnings of the TDZ calls: []
bound: TDZ off by more than 0.05 of the peak, silently, with the TD control below 0.02: worst 1.023e-01 control 2.422e-03
VERDICT: BUG
````
### 95. `submode="TD"` and `"TDZ"` step with an absolute dt=0.1: on a Heisenberg chain with J=30 the spectrum is 0.92 of the peak off, on DMRG and on ED

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `spectral2`

**Status**: FIXED in 9431689f. With `dt=None` the step is the largest 0.1/2^m
for which dt times the energy reach of the operators is at most 1
(`timedependent.excitation_reach`). A given `dt` that folds the lines is
warned. NUMBERS CHANGE: 4.9e-3 to 4.9e-4 at J=10, and 0.92 to 1.2e-3 at J=30
(`::test_td_at_its_default_step_does_not_depend_on_the_units`,
`::test_a_given_step_that_folds_the_lines_is_warned`,
`::test_the_reach_is_the_moment_of_the_lines_and_not_extensive`).

**Where**: `src/dmrgpy/timedependent.py` `dynamical_correlator`;
`src/dmrgpy/tdz.py` `dynamical_correlator_tdz`.

A line at an energy above pi/dt is folded back. The integrated weight at J=30
is 0.143 for 0.236. The reach is read from the norm of (H - E0)^3 B|GS>, the
sixth moment of the lines, so it does not grow with the length of the chain.
On a truncated chain of 12 sites at `maxm=12` the error is 5.2e-2 with every
step, so the shorter step costs no accuracy there.

Repro, `spectral2/c3.py`:

````python
"""c3: submode="TD" keeps dt=0.1 whatever the units of H. With couplings of
order 30 (meV, K), the lines lie beyond pi/dt = 31.4 and the step is
coarse: the curve is folded and cut, with no warning. The same problem in
units of J is right. H = J * Heisenberg, everything scaled with J."""
import os, sys, time, warnings, re
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import spinchain, cppext
print("dmrgpy from", dmrgpy.__file__)
n = 6
backend = 3 if cppext.available(3) else "python"

def run(J, mode, submode, **kw):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    sc.setup_python() if backend == "python" else sc.setup_cpp(version=3)
    h = 0
    for i in range(n-1):
        h = h + J*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                   + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 20, 12
    es = J*np.linspace(0., 3.5, 351)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t0 = time.time()
        _, y = sc.get_dynamical_correlator(mode=mode, submode=submode,
                 name=(sc.Sz[0], sc.Sz[0]), es=es, delta=0.1*J, **kw)
    # J*y(w/J) does not depend on J
    return J*np.real(y), [str(q.message)[:150] for q in w], time.time()-t0

ref, _, _ = run(1., "ED", "ED")
pk = ref.max()
res, warn = {}, []
for J in (1., 10., 30.):
    r2, _, _ = run(J, "ED", "ED")
    for mode in ("ED", "DMRG"):
        y, w, t = run(J, mode, "TD")
        res[J, mode] = np.max(abs(y-ref))/pk
        warn += w if J > 1 else []
        iw = 0.01*np.sum(y)
        print("J %4.0f %-4s TD, default dt: max|J y - exact|/peak %.3e | "
              "weight on es %.4f (exact %.4f) | exact ED at this J off by %.1e"
              " | %.1f s" % (J, mode, res[J, mode], iw, 0.01*np.sum(ref),
              np.max(abs(r2-ref))/pk, t))
y, _, t = run(30., "DMRG", "TD", dt=0.1/30)
fix = np.max(abs(y-ref))/pk
print("J   30 DMRG TD, dt=0.1/J:    max|J y - exact|/peak %.3e | %.1f s"
      % (fix, t))
print("warnings at J>1:", sorted(set(warn)))
bad = (min(res[30., "ED"], res[30., "DMRG"]) > 0.1 and fix < 0.02
       and res[1., "DMRG"] < 0.02 and not any(re.search(r"\bdt\b", s) for s in warn))
print("bound: above 0.1 of the peak at J=30 on both modes, silently, while "
      "J=1 and dt=0.1/J are below 0.02")
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
J    1 ED   TD, default dt: max|J y - exact|/peak 2.202e-05 | weight on es 0.2362 (exact 0.2361) | exact ED at this J off by 0.0e+00 | 1.2 s
J    1 DMRG TD, default dt: max|J y - exact|/peak 2.202e-05 | weight on es 0.2362 (exact 0.2361) | exact ED at this J off by 0.0e+00 | 2.6 s
J   10 ED   TD, default dt: max|J y - exact|/peak 4.852e-03 | weight on es 0.2378 (exact 0.2361) | exact ED at this J off by 1.7e-14 | 0.1 s
J   10 DMRG TD, default dt: max|J y - exact|/peak 4.852e-03 | weight on es 0.2378 (exact 0.2361) | exact ED at this J off by 1.7e-14 | 0.4 s
J   30 ED   TD, default dt: max|J y - exact|/peak 9.182e-01 | weight on es 0.1428 (exact 0.2361) | exact ED at this J off by 2.2e-14 | 0.1 s
J   30 DMRG TD, default dt: max|J y - exact|/peak 9.182e-01 | weight on es 0.1428 (exact 0.2361) | exact ED at this J off by 2.2e-14 | 0.3 s
J   30 DMRG TD, dt=0.1/J:    max|J y - exact|/peak 2.202e-05 | 4.5 s
warnings at J>1: []
bound: above 0.1 of the peak at J=30 on both modes, silently, while J=1 and dt=0.1/J are below 0.02
VERDICT: BUG
````
**Reader**: a line exactly on a threshold could give ED and DMRG two different
time grids. A part of 1e-3 (`REACH_SLACK`) now keeps the longer step.

### 96. The matrix of an operator between Krylov levels applies the operator to pairs of snapshots one by one: 7.85 s for 0.069 s

`optimization` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `spectral2`

**Status**: FIXED in 9431689f
(`::test_the_matrix_of_an_observable_is_the_one_of_single_overlaps`,
`::test_obs_reads_the_levels_of_the_chain`).

**Where**: `src/dmrgpy/pyitensor/clik.py` and `src/dmrgpy/cliksession.py`
`KrylovSpectrum.expectation`.

The case is `get_krylov_spectrum(...).obs` for 2 operators on 3 levels. All
overlaps in one batch are 113 times faster, and the numbers agree to 7.2e-13.

Repro, `spectral2/c2.py`:

````python
"""c2 (optimization): obs(O,k) of get_krylov_spectrum computes all (2 nk)^2
matrix elements <rho_i|O|rho_j> one inner() at a time, and again for every
level k. Proposed: the matrix by the batched sweeps that KrylovMatrices.add
already uses (BatchedBras.sandwiches, one per ket), kept for the last O."""
import os, sys, time
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import spinchain
from dmrgpy.krylovspectrum import krylov_spectrum_dmrg, operator_handle
from dmrgpy.pyitensor.mpsalgebra import BatchedBras, mpo_arrays_device
print("dmrgpy from", dmrgpy.__file__)

n = 8
sc = spinchain.Spin_Chain(["S=1/2"]*n)
sc.setup_python()
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
sc.maxm = 16
t0 = time.time()
ks = krylov_spectrum_dmrg(sc, -1*h)          # what get_krylov_spectrum runs
t_spec = time.time()-t0
print("levels -ev:", np.round(-ks.eigenvalues[:4].real, 6), "states",
      len(ks.states))

ops = [sc.Sz[0]*sc.Sz[j] for j in (1, 2)]
levels = range(3)

def old():
    return np.array([[ks.expectation(operator_handle(sc, O), k)
                      for k in levels] for O in ops])

CHUNK = 2**23        # KrylovMatrices._CHUNK_ENTRIES
def matrix(A, states):
    """<rho_i|A|rho_j>, a chunk of bras prepared once, one sweep per ket"""
    W = mpo_arrays_device(A)
    chi = max(max(t.array.shape) for s in states
              for t in [s.A(i) for i in range(1, s.length()+1)])
    w = max(a.shape[0]*a.shape[1]*a.shape[2] for a in W)
    size = max(1, CHUNK//(chi*chi*w))
    rows = []
    for i in range(0, len(states), size):
        bb = BatchedBras(states[i:i+size])
        rows.append(np.stack([bb.sandwiches(W, s) for s in states], axis=1))
    return np.concatenate(rows)

def new():
    out = []
    for O in ops:
        Am = matrix(operator_handle(sc, O), ks.states)   # once per operator
        row = []
        for k in levels:
            c = ks.coefficients[:, k]
            row.append(np.vdot(c, Am @ c)/np.vdot(c, ks.M @ c))
        out.append(row)
    return np.array(out)

new()
tn = []
for _ in range(3):
    t0 = time.time(); b = new(); tn.append(time.time()-t0)
to = []
for _ in range(3):
    t0 = time.time(); a = old(); to.append(time.time()-t0)
    if sum(to) > 40: break
t0 = time.time(); ks.expectation(operator_handle(sc, ops[0]), 0)
one_old = time.time()-t0
t0 = time.time(); matrix(operator_handle(sc, ops[0]), ks.states)
one_new = time.time()-t0
diff = np.max(abs(a-b))
# physics check of both: ED of the lowest level
_, _, oed = sc.get_krylov_spectrum(mode="ED")
print("ground state <SzSz>: old %s new %s ED %s" % (np.round(a[:, 0].real, 7),
      np.round(b[:, 0].real, 7), [round(oed(O, 0).real, 7) for O in ops]))
print("get_krylov_spectrum itself: %.2f s" % t_spec)
print("one obs(O,k): old %.3f s, new %.3f s" % (one_old, one_new))
print("%d operators, %d levels: old %.3f s, new %.3f s, ratio %.1f" %
      (len(ops), len(levels), min(to), min(tn), min(to)/min(tn)))
print("share of the old obs calls in spectrum + obs: %.2f" %
      (min(to)/(min(to)+t_spec)))
print("max difference of the values: %.2e" % diff)
ok = diff < 1e-9 and min(to)/min(tn) > 1.3 and min(to) > 0.1*t_spec
print("bound: equal to 1e-9, faster than 1.3x, and the calls above 10% of "
      "the spectrum")
print("VERDICT:", "BUG" if ok else "OK", "(BUG = the optimization holds)")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
levels -ev: [-3.374933 -2.98224  -2.98224  -2.503701] states 40
ground state <SzSz>: old [-0.220413   0.0654684] new [-0.220413   0.0654684] ED [np.float64(-0.2204127), np.float64(0.0654684)]
get_krylov_spectrum itself: 1.16 s
one obs(O,k): old 1.300 s, new 0.035 s
2 operators, 3 levels: old 7.850 s, new 0.069 s, ratio 113.2
share of the old obs calls in spectrum + obs: 0.87
max difference of the values: 7.22e-13
bound: equal to 1e-9, faster than 1.3x, and the calls above 10% of the spectrum
VERDICT: BUG (BUG = the optimization holds)
````
### 97. `factor>1` in TD shifts every line by an amount that grows with its energy: -0.046 at w=10 for `factor=10`

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `spectral2`

**Status**: FIXED in 9431689f. The finer grid has `(nt-1)*factor` intervals,
and the points between are taken from a cubic spline. NUMBERS CHANGE: 5.6e-2 of
the peak at `factor=10` goes to 2.4e-3 at every factor
(`::test_oversampling_keeps_the_line_in_place`).

**Where**: `src/dmrgpy/timedependent.py` `_fourier_transform_correlator`.

The new grid had `nt*factor` points between the same ends, and the transform
used a spacing of dt/factor. The two do not agree, so the time axis is
stretched. The record of 2026-09-24 has this as a lead without a size.

Repro, `spectral2/c4.py`:

````python
"""c4: factor= of submode="TD"/"TDZ" (oversampling of C(t)) resamples on
linspace(0, T, nt*factor), whose spacing is T/(nt*factor-1), and then takes
the spacing as dt/factor. The two are equal at factor=1 only, so the time
axis is stretched by 1 + (factor-1)/(factor(nt-1)): every line moves down by
that fraction of its energy. Tested on the shared transform with an exact
one-line series, where the shift is read off the maximum, and on the public
ED route."""
import os, sys
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ.get("DMRGPY_SRC",
    "<src>"))
import numpy as np
import dmrgpy
from dmrgpy import spinchain, timedependent as td
print("dmrgpy from", dmrgpy.__file__)

delta, dt = 0.3, 0.1
nt = int(6/delta/dt)
def curve(D, es, factor, fixed=False):
    ts = dt*np.arange(nt)
    cs = np.exp(1j*D*ts)
    if not fixed:
        return np.real(td._fourier_transform_correlator(ts, cs, dt, es=es,
                       delta=delta, factor=factor)[1])
    # the same stage on the right grid, (nt-1)*factor+1 points
    cs = cs*np.exp(-delta*ts)
    tn = np.linspace(ts[0], ts[-1], (nt-1)*factor+1)
    c = np.interp(tn, ts, cs.real) + 1j*np.interp(tn, ts, cs.imag)
    c[0] *= .5; c[-1] *= .5
    return np.real(np.exp(-1j*np.outer(es, tn)) @ c)*(dt/factor)/np.pi

big = 0.
for D in (2., 6., 10.):
    es = np.linspace(D-0.5, D+0.5, 20001)
    p = [es[np.argmax(curve(D, es, f))]-D for f in (1, 10)]
    q = es[np.argmax(curve(D, es, 10, True))]-D
    pred = -D*0.9/(nt-1+0.9)
    big = max(big, abs(p[1]-pred)/abs(pred)) if D > 2 else big
    print("line at %4.1f: shift factor=1 %+.4f, factor=10 %+.4f (predicted "
          "%+.4f), right grid %+.4f" % (D, p[0], p[1], pred, q))
    last = (abs(p[0]), abs(p[1]), abs(q))

n = 6
sc = spinchain.Spin_Chain(["S=1/2"]*n)
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
h = h + 5.*sum(sc.Sz)          # polarized: magnons at 3 to 5
sc.set_hamiltonian(h)
es = np.linspace(0, 7, 701)
kw = dict(mode="ED", name=(sc.Sx[0], sc.Sx[0]), es=es, delta=delta)
ref = np.real(sc.get_dynamical_correlator(submode="ED", **kw)[1])
err = []
for f in (1, 2, 10):
    y = np.real(sc.get_dynamical_correlator(submode="TD", predict=False,
                                            factor=f, **kw)[1])
    err.append(np.max(abs(y-ref))/ref.max())
    print("public ED TD factor %2d: max|y-exact|/peak %.3e" % (f, err[-1]))
bad = (last[1] > 0.02 and last[0] < 0.005 and last[2] < 0.005 and big < 0.2
       and err[2] > 3*err[0])
print("bound: the line at 10 moves by more than 0.02 at factor=10, as "
      "predicted within 20%, and by less than 0.005 at factor=1 and on the "
      "right grid; the public error grows by 3")
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
line at  2.0: shift factor=1 +0.0000, factor=10 -0.0091 (predicted -0.0090), right grid -0.0002
line at  6.0: shift factor=1 +0.0000, factor=10 -0.0275 (predicted -0.0270), right grid -0.0004
line at 10.0: shift factor=1 +0.0000, factor=10 -0.0458 (predicted -0.0450), right grid -0.0008
public ED TD factor  1: max|y-exact|/peak 1.332e-03
public ED TD factor  2: max|y-exact|/peak 3.575e-02
public ED TD factor 10: max|y-exact|/peak 5.579e-02
bound: the line at 10 moves by more than 0.02 at factor=10, as predicted within 20%, and by less than 0.005 at factor=1 and on the right grid; the public error grows by 3
VERDICT: BUG
````
### 98. `submode="CVM"` on `julia_live` with `cvm_maxm` different from `maxm` has the wrong sign in 4 of 8 calls

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `julia`

**Status**: FIXED in f7f260ac. The ground state is taken once and handed to
the solver of the correction vector. NUMBERS CHANGE on `julia_live`
(`tests/test_audit_2026_12_23_julia.py::test_cvm_at_its_own_bond_dimension_has_the_right_sign`).

**Where**: `src/dmrgpy/cvm.py` `cvm_correction_vector`,
`dynamical_correlator`.

The bond dimension is changed inside the call. This backend then sees another
setting and solves the ground state again. The right side of the equation is
built from the first state and the final overlap takes the second one. The two
are equal up to a phase, and a random start gives either sign. The ground
state was replaced in 8 of 8 calls. In the other 4 the two signs agree by
chance.

Repro, `julia/c1.py`:

````python
"""julia-1: submode="CVM" on julia_live with cvm_maxm different from maxm
solves the ground state AGAIN (random start) inside the correction vector,
after b = -eta B|GS> was built from the first one. C = -<GS_new|A|xc>/pi
then carries the arbitrary relative sign <GS_new|GS_old> = +-1.
6 sites, maxm=20 and cvm_maxm=30 both above the full bond (8), so nothing
is truncated and the ground state is unique: the answer is ED's."""
import contextlib, io, os, sys, time
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import spinchain

N, DELTA, NCALLS = 6, 0.3, 8
ES = np.linspace(0.2, 2.6, 5)


def chain(version):
    sc = spinchain.Spin_Chain([2]*N, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(N-1))
    sc.set_hamiltonian(h + 0.1*sc.Sz[0])
    sc.maxm, sc.nsweeps = 20, 10
    return sc


def cvm(sc):
    with contextlib.redirect_stdout(io.StringIO()):
        _, y = sc.get_dynamical_correlator(mode="DMRG", submode="CVM",
                name=(sc.Sz[1], sc.Sz[1]), es=ES, delta=DELTA)
    return np.real(np.asarray(y))


ed = chain("python")
_, ref = ed.get_dynamical_correlator(mode="ED", submode="ED",
        name=(ed.Sz[1], ed.Sz[1]), es=ES, delta=DELTA)
ref = np.real(np.asarray(ref))
peak = np.max(np.abs(ref))
off = lambda y: np.max(np.abs(y - ref))/peak
print("ED                         ", np.round(ref, 5))

sc = chain("python"); sc.cvm_maxm = 30
py = off(cvm(sc))
print("python, cvm_maxm=30         off ED by %.2e of the peak" % py)

t0 = time.time()
sc = chain("julia_live")            # control: cvm_maxm=None follows maxm
ctrl = [off(cvm(sc)) for _ in range(3)]
print("julia, cvm_maxm=None        off ED by", ["%.1e" % x for x in ctrl])

bad, nswap = [], 0
for k in range(NCALLS):
    sc = chain("julia_live"); sc.cvm_maxm = 30
    before = sc.get_gs()
    y = cvm(sc)
    ov = complex(before.dot(sc.wf0))
    nswap += sc.wf0 is not before
    bad.append(off(y))
    print("julia, cvm_maxm=30 call %d   y/ED at the peak %+.5f   "
          "<GS before|GS after> %+.5f   off %.2e"
          % (k, y[np.argmax(abs(ref))]/ref[np.argmax(abs(ref))], ov.real,
             bad[-1]))
print("ground state replaced by the call: %d of %d" % (nswap, NCALLS))
print("wrong spectra: %d of %d   (julia part %.0f s)"
      % (sum(b > 1e-2 for b in bad), NCALLS, time.time() - t0))
isbug = max(bad) > 1e-2 and max(ctrl) < 1e-2 and py < 1e-2
print("VERDICT: BUG" if isbug else "VERDICT: OK")
````
Observed:

````
   Resolving package versions...
   Installed EllipsisNotation ─ v1.12.1
   Installed Strided ────────── v2.7.3
   Installed JSON ───────────── v1.14.0
  [0d1a4710] + ITensorMPS v0.4.4
  [9136182c] + ITensors v0.9.34
  [0b1a1467] + KrylovKit v0.10.4
  [6099a3de] + PythonCall v0.9.37
⌅ [409d34a3] + VectorInterface v0.6.1
  [458c3c95] ~ OpenSSL_jll ⇒ v3.5.10+0
  [7d9f7c33] + Accessors v0.1.46
  [79e6a3ab] + Adapt v4.8.1
[... 140 lines left out ...]
           | using Libdl
           | print(abspath(Libdl.dlpath("libjulia")), '\0', Sys.BINDIR)
[juliapkg] Writing Project.toml:
           | [deps]
           | ITensors = "9136182c-28ba-11e9-034c-db9fb085ebd5"
           | ITensorMPS = "0d1a4710-d33b-49a5-8f18-73bdf49b47e2"
           | KrylovKit = "0b1a1467-8014-51b9-945f-bf0ae24f4b77"
           | VectorInterface = "409d34a3-91d5-4945-b6ec-7529ddf182d8"
           | PythonCall = "6099a3de-0909-46bc-b1f4-468b9a2dfc0d"
           | OpenSSL_jll = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
           |
           | [compat]
           | ITensors = "^0.9.33"
           | ITensorMPS = "^0.4.3"
           | KrylovKit = "^0.10.4"
           | VectorInterface = "^0.6"
           | PythonCall = "=0.9.37"
           | OpenSSL_jll = "3.0.0 - 3.5"
           |
           | [preferences]
[juliapkg] Installing packages:
           | import Pkg
           | Pkg.Registry.update()
           | Pkg.add([
           |   Pkg.PackageSpec(name="ITensors", uuid="9136182c-28ba-11e9-034c-db9fb085ebd5"),
           |   Pkg.PackageSpec(name="ITensorMPS", uuid="0d1a4710-d33b-49a5-8f18-73bdf49b47e2"),
           |   Pkg.PackageSpec(name="KrylovKit", uuid="0b1a1467-8014-51b9-945f-bf0ae24f4b77"),
           |   Pkg.PackageSpec(name="VectorInterface", uuid="409d34a3-91d5-4945-b6ec-7529ddf182d8"),
           |   Pkg.PackageSpec(name="PythonCall", uuid="6099a3de-0909-46bc-b1f4-468b9a2dfc0d"),
           |   Pkg.PackageSpec(name="OpenSSL_jll", uuid="458c3c95-2e84-50aa-8efc-19380b2a3a95"),
           | ])
           | Pkg.resolve()
           | Pkg.precompile()
julia, cvm_maxm=None        off ED by ['4.0e-08', '4.0e-08', '4.0e-08']
julia, cvm_maxm=30 call 0   y/ED at the peak +1.00000   <GS before|GS after> +1.00000   off 4.57e-08
julia, cvm_maxm=30 call 1   y/ED at the peak +1.00000   <GS before|GS after> +1.00000   off 7.20e-08
julia, cvm_maxm=30 call 2   y/ED at the peak -1.00000   <GS before|GS after> -1.00000   off 2.00e+00
julia, cvm_maxm=30 call 3   y/ED at the peak +1.00000   <GS before|GS after> +1.00000   off 3.52e-08
julia, cvm_maxm=30 call 4   y/ED at the peak -1.00000   <GS before|GS after> -1.00000   off 2.00e+00
julia, cvm_maxm=30 call 5   y/ED at the peak -1.00000   <GS before|GS after> -1.00000   off 2.00e+00
julia, cvm_maxm=30 call 6   y/ED at the peak -1.00000   <GS before|GS after> -1.00000   off 2.00e+00
julia, cvm_maxm=30 call 7   y/ED at the peak +1.00000   <GS before|GS after> +1.00000   off 8.38e-09
ground state replaced by the call: 8 of 8
wrong spectra: 4 of 8   (julia part 241 s)
VERDICT: BUG
````
### 99. Two-site TDVP on `julia_live` does not move the end orbital of an interleaved Hubbard chain: the occupation is off by 0.376, the TD spectrum by 0.54 of the peak

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `julia`

**Status**: FIXED in f7f260ac. The start is expanded (`start_expand` in
`tdvp.jl`), as v3 and "python" do. TD, TDZ, the sweeps of `applyinverse` and
METTS use it. NUMBERS CHANGE on `julia_live`
(`::test_end_occupation_moves_as_in_ed`,
`::test_end_orbital_spectrum_matches_ed`,
`::test_resolvent_of_the_end_orbital_matches_ed`,
`::test_metts_average_does_not_see_a_constant`).

**Where**: `src/dmrgpy/mpsjulialive/tdvp.jl`,
`src/dmrgpy/mpsjulialive/timedependent.py`,
`src/dmrgpy/timedependent.py` `evolve_and_measure_dmrg`.

On an interleaved chain the hopping of one spin skips a site. Two-site TDVP
opens a bond only with the local terms, and here they do not connect the first
bond to the rest. The state stays where it is and no warning is given. The
2026-12-18b record has the same defect on v3 and "python", and it says that
`julia_live` was not checked.

Repro, `julia/c2.py`:

````python
"""julia-2: two-site TDVP on julia_live from b = Cdag_0|GS> on an interleaved
Hubbard chain, where every hopping skips a site. v3 and "python" expand the
start (docs/audit_2026_12_18b, finding 2); the julia_live loops do not, so
<n_0(t)> would stay 1 and submode="TD" keep the spurious line.
4 orbitals, half filling, t=1, U=2, maxm=64 (above the full bond, 16)."""
import contextlib, io, os, sys, time, warnings
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import fermionchain, timedependent

L, K, DELTA = 4, 0, 0.3
ES = np.linspace(-1.0, 4.0, 21)
NT, DT = 40, 0.1


def hubbard(version):
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    h = 0
    for i in range(L-1):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i])
        h = h - (fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i])
    for i in range(L):
        h = h + 2.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 20
    return fc


def occupation(fc, mode):
    _, v = timedependent.evolution_ABA(fc, A=fc.Cdag[K], B=fc.N[K],
                                       nt=NT, dt=DT, mode=mode)
    return np.real(np.asarray(v))


def td(fc, mode):
    with contextlib.redirect_stdout(io.StringIO()):
        _, y = fc.get_dynamical_correlator(mode=mode, submode="TD",
                name=(fc.C[K], fc.Cdag[K]), es=ES, delta=DELTA)
    return np.real(np.asarray(y))


ref_n, ref_y = occupation(hubbard("python"), "ED"), td(hubbard("python"), "ED")
bad = {}
t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    for version in ("python", "julia_live"):
        fc = hubbard(version)
        n = occupation(fc, "DMRG")
        y = td(fc, "DMRG")
        en = np.max(np.abs(n - ref_n))/ref_n[0]
        ey = np.max(np.abs(y - ref_y))/np.max(np.abs(ref_y))
        bad[version] = max(en, ey)
        print("%-10s <n_0(t)>/<n_0(0)>: ptp %.4f (ED %.4f)  max error %.2e"
              % (version, np.ptp(n)/n[0], np.ptp(ref_n)/ref_n[0], en))
        print("%-10s submode='TD' off ED TD by %.2e of the peak"
              % (version, ey))
print("warnings that name the start:",
      sum("skips a site" in str(x.message) for x in w))
print("time %.0f s" % (time.time() - t0))
isbug = bad["julia_live"] > 1e-2 and bad["python"] < 1e-2
print("VERDICT: BUG" if isbug else "VERDICT: OK")
````
Observed:

````
python     <n_0(t)>/<n_0(0)>: ptp 0.3759 (ED 0.3759)  max error 3.38e-10
python     submode='TD' off ED TD by 6.31e-10 of the peak
julia_live <n_0(t)>/<n_0(0)>: ptp 0.0000 (ED 0.3759)  max error 3.76e-01
julia_live submode='TD' off ED TD by 5.38e-01 of the peak
warnings that name the start: 0
time 182 s
VERDICT: BUG
````
**Reader**: the test of one METTS sample under a constant was rewritten.

### 100. The difference of two close MPOs on `julia_live` is wrong by 26 percent when they differ by 1e-6

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `julia`

**Status**: FIXED in f7f260ac. The direct sum of the two MPOs is compressed by
SVD (`::test_difference_of_two_close_mpos`).

**Where**: `src/dmrgpy/mpsjulialive/mpo_ops.jl` `sum_mpo`.

The sum was compressed through a density matrix, where a cutoff relative to
the large parts removes the small rest. The result is 0.2994 for 0.4070. On
"python" the same difference has a relative error of 2.8e-9.

Repro, `julia/c3.py`:

````python
"""julia-3: the sum of two MPOs on julia_live (mpo_ops.jl sum_mpo, ITensorMPS
add(alg="densitymatrix")) truncates relative to the weight of the two terms,
not of their sum. D = toMPO(H + eps V) - toMPO(H) = eps V: <D>/eps against
<V> and against "python", whose sum is cut relative to the sum. The MPS sum
of this backend was changed for this reason on 2026-12-15."""
import os, sys, time
for v in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[v] = "1"
sys.path.insert(0, "<src>")
import numpy as np
from dmrgpy import spinchain

N = 8


def run(version, epss):
    sc = spinchain.Spin_Chain([2]*N, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(N-1))
    h = h + 0.5*sum((-1)**i*sc.Sz[i] for i in range(N))
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 40, 10
    wf = sc.get_gs()
    V = sc.Sz[3]
    exact = complex(sc.vev(V)).real
    m0 = sc.toMPO(h)
    out = []
    for eps in epss:
        d = sc.toMPO(h + eps*V) - m0
        out.append(complex(sc.aMb(wf, d, wf)).real/eps)
    return exact, out


t0 = time.time()
EPS = [1e-2, 1e-4, 1e-6]
res = {}
for version in ("python", "julia_live"):
    exact, out = run(version, EPS)
    res[version] = [abs(x - exact)/abs(exact) for x in out]
    print("%-10s <V> = %+.8f" % (version, exact))
    for e, x, r in zip(EPS, out, res[version]):
        print("%-10s eps=%.0e  <D>/eps = %+.8f   relative error %.1e"
              % (version, e, x, r))
print("time %.0f s" % (time.time() - t0))
isbug = max(res["julia_live"]) > 1e-2 and max(res["python"]) < 1e-2
print("VERDICT: BUG" if isbug else "VERDICT: OK")
````
Observed:

````
python     <V> = +0.40695257
python     eps=1e-02  <D>/eps = +0.40695257   relative error 4.1e-13
python     eps=1e-04  <D>/eps = +0.40695257   relative error 1.8e-13
python     eps=1e-06  <D>/eps = +0.40695258   relative error 2.8e-09
julia_live <V> = +0.40695257
julia_live eps=1e-02  <D>/eps = +0.40695257   relative error 7.5e-12
julia_live eps=1e-04  <D>/eps = +0.40695260   relative error 6.6e-08
julia_live eps=1e-06  <D>/eps = +0.29937463   relative error 2.6e-01
time 124 s
VERDICT: BUG
````
### 101. The example `hubbard_gap` states the charge gap and plots the lowest excitation: 0.23 for 5.38 at U=4

`bug` (example) &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `docs`

**Status**: FIXED in f0f54098. The example adds
`get_charge_gap(d=1)` and `get_charge_gap(d=-1)`. An example has no test.

**Where**: `examples/fermion_models/hubbard_gap/main.py`.

At large U the lowest excitation of a Hubbard chain is a spin excitation, and
it goes down with U. The charge gap goes up. At U=10 the numbers are 0.097 and
16.790.

Repro, `docs/c1.py`:

````python
"""c1: examples/fermion_models/hubbard_gap says it plots the Mott gap
E(N+1)+E(N-1)-2E(N) of the Hubbard chain, and plots E1-E0 of the whole Hilbert
space (get_gap), which at large U is the spin gap ~ t^2/U. The function gap(U)
of the example is run unchanged and compared with sector energies of a dense
Hubbard matrix built here."""
import os, sys, time, tempfile
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
EX = os.path.join(SRC, "..", "examples")
import numpy as np
import matplotlib
matplotlib.use("Agg")
os.chdir(tempfile.mkdtemp())


def source(path):
    return open(os.path.join(EX, path)).read()


def swap(src, old, new):
    assert src.count(old) >= 1, "the example no longer contains %r" % old
    return src.replace(old, new)


def run(src):
    g = {"__name__": "example"}
    exec(compile(src, "example", "exec"), g)
    return g


from itertools import combinations
from scipy.linalg import eigvalsh

L = 6


def species(n):  # hopping and occupations of n spinless fermions, open chain
    basis = [tuple(c) for c in combinations(range(L), n)]
    idx = {b: k for k, b in enumerate(basis)}
    T, occ = np.zeros((len(basis),)*2), np.zeros((len(basis), L))
    for k, b in enumerate(basis):
        occ[k, list(b)] = 1.
        for i in b:
            if i+1 < L and i+1 not in b:  # neighbours: no fermionic sign
                m = idx[tuple(sorted(set(b)-{i} | {i+1}))]
                T[m, k] = T[k, m] = 1.
    return T, occ


def levels(U, nu, nd):  # sum_s hop + U sum_i [(n_i-1)^2 - 1], as the example
    Tu, ou = species(nu)
    Td, od = species(nd)
    H = np.kron(Tu, np.eye(len(Td))) + np.kron(np.eye(len(Tu)), Td)
    n = ou[:, None, :] + od[None, :, :]
    H = H + np.diag((U*(n*n-2*n)).sum(axis=2).reshape(-1))
    return eigvalsh(H)


src = source("fermion_models/hubbard_gap/main.py")
defs = src[:src.index("us = np.linspace")]
gap = run(defs)["gap"]
fixed = run(swap(defs, 'fc.get_gap(mode="DMRG")',
                 'fc.get_charge_gap(d=1) + fc.get_charge_gap(d=-1)'))["gap"]
out = []
for U in (0., 4., 10.):
    e = levels(U, 3, 3)
    charge = levels(U, 4, 3)[0] + levels(U, 2, 3)[0] - 2*e[0]
    g = float(np.real(gap(U)))
    out.append((g, charge))
    print("U=%4.1f example %.5f | E(N+1)+E(N-1)-2E(N) %.5f | E1-E0 at N=6 %.5f"
          % (U, g, charge, e[1]-e[0]), flush=True)
print("U= 4.0 with get_charge_gap(1)+get_charge_gap(-1): %.5f"
      % float(np.real(fixed(4.))))
bad = all(abs(g-c) > 0.2*abs(c) for g, c in out[1:])
trend = out[2][0] < out[1][0] and out[2][1] > out[1][1]
print("example falls with U while the stated gap grows:", trend)
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
<src>/dmrgpy/fermionchain.py:158: RuntimeWarning: the DMRG ground state did not converge: the energy changed by 5.44e-06 over the last of 10 sweeps, above 1e-09 of the energy scale of H (20); the energy and state are returned as they are. R
  return Many_Body_Chain.gs_energy(self,**kwargs)
<src>/dmrgpy/excited.py:95: UserWarning: excited_states: state 0 (E=-6.9879) has energy fluctuation <H^2>-<H>^2 = 0.000154, 3.8e-07 of the squared energy scale of H, above the bound 1e-10: this ground state is not converged; raise maxm (now
  warnings.warn(msg)
<src>/dmrgpy/excited.py:95: UserWarning: excited_states: state 1 (E=-6.54287) has energy fluctuation <H^2>-<H>^2 = 5.39e-05, 1.3e-07 of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (n
  warnings.warn(msg)
<src>/dmrgpy/excited.py:95: UserWarning: excited_states: state 2 (E=-6.54287) has energy fluctuation <H^2>-<H>^2 = 1.97e-05, 4.9e-08 of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (n
  warnings.warn(msg)
<src>/dmrgpy/excited.py:95: UserWarning: excited_states: state 3 (E=-6.54287) has energy fluctuation <H^2>-<H>^2 = 2.84e-05, 7.1e-08 of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (n
  warnings.warn(msg)
U= 0.0 example 0.44502 | E(N+1)+E(N-1)-2E(N) 0.89008 | E1-E0 at N=6 0.89008
U= 4.0 example 0.23151 | E(N+1)+E(N-1)-2E(N) 5.37578 | E1-E0 at N=6 0.23151
<src>/dmrgpy/excited.py:95: UserWarning: excited_states: state 3 (E=-60.6441) has energy fluctuation <H^2>-<H>^2 = 6e-05, 2.4e-10 of the squared energy scale of H, above the bound 1e-10: this excited state is not converged; raise maxm (now 
  warnings.warn(msg)
U=10.0 example 0.09733 | E(N+1)+E(N-1)-2E(N) 16.79026 | E1-E0 at N=6 0.09733
U= 4.0 with get_charge_gap(1)+get_charge_gap(-1): 5.37578
example falls with U while the stated gap grows: True
VERDICT: BUG
````
### 102. The example `iterations_GS` plots rounding noise: four errors of 1.2e-14 against a keyword that the call does not read

`bug` (example) &middot; severity **MEDIUM** &middot; CONFIRMED (the reader overturned the line of the script) &middot; lens `docs`

**Status**: FIXED in f0f54098. The example now shows the error of the energy
against the bond dimension.

**Where**: `examples/non_hermitian/iterations_GS/main.py`.

The example scans `maxit`, the number of Arnoldi iterations. The default
route of a non-Hermitian ground state is imaginary time, which does not use
it. The script prints OK because its control counted no Arnoldi call either.
But that control, `get_excited_states(n=1)`, takes the same route, so it does
not test the counter. That `gs_energy(maxit=)` drops the keyword silently is
left open below.

Repro, `docs/c2.py`:

````python
"""c2: examples/non_hermitian/iterations_GS says that the ground state is found
with an Arnoldi iteration and plots the error against the number of iterations,
gs_energy(maxit=ite). The default non-Hermitian route is the imaginary-time one,
which never reads maxit, and no Arnoldi solver runs. The example is run at 8
sites with a counter on both Arnoldi solvers; get_excited_states() on the same
chain is the control that the counter works."""
import os, sys, time, tempfile
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
EX = os.path.join(SRC, "..", "examples")
import numpy as np
import matplotlib
matplotlib.use("Agg")
os.chdir(tempfile.mkdtemp())


def source(path):
    return open(os.path.join(EX, path)).read()


def swap(src, old, new):
    assert src.count(old) >= 1, "the example no longer contains %r" % old
    return src.replace(old, new)


def run(src):
    g = {"__name__": "example"}
    exec(compile(src, "example", "exec"), g)
    return g


from dmrgpy.algebra import arpacktk, arnolditk
count = [0]


def counted(f):
    def g(*a, **k):
        count[0] += 1
        return f(*a, **k)
    return g


arpacktk.mpsiram = counted(arpacktk.mpsiram)
arnolditk.mpsarnoldi_iteration = counted(arnolditk.mpsarnoldi_iteration)
src = swap(source("non_hermitian/iterations_GS/main.py"), "n = 12 ", "n = 8 ")
g = run(src)
des, ncalls = [float(d) for d in g["des"]], count[0]
print("route:", getattr(g["sc"], "nh_gs_method", None))
print("maxit      ", g["ites"])
print("error      ", ["%.2e" % d for d in des])
print("Arnoldi solver calls in the four gs_energy(maxit=):", ncalls)
count[0] = 0
g["sc"].get_excited_states(n=1)
print("control, Arnoldi calls in get_excited_states(n=1):", count[0])
bad = ncalls == 0 and count[0] > 0 and des[0] < 1e-4
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
example:36: UserWarning: FigureCanvasAgg is non-interactive, and thus cannot be shown
iterations = 1 error = 1.1731239449905476e-14
iterations = 4 error = 1.1723949300087131e-14
iterations = 10 error = 1.2142392609656102e-14
iterations = 40 error = 1.271315586135148e-14
route: imaginary_time
maxit       [1, 4, 10, 40]
error       ['1.17e-14', '1.17e-14', '1.21e-14', '1.27e-14']
Arnoldi solver calls in the four gs_energy(maxit=): 0
control, Arnoldi calls in get_excited_states(n=1): 0
VERDICT: OK
````
### 103. The example `density_matrix` plots the one-body matrix, and `mutual_information` one pair of sites: 0.144 for the 0.639 of the two halves

`bug` (example) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `docs`

**Status**: FIXED in f0f54098.

**Where**: `examples/entanglement/density_matrix/main.py`,
`examples/entanglement/mutual_information/main.py`.

The matrix that was called a density matrix has trace 3, the number of
particles.

Repro, `docs/c3.py`:

````python
"""c3: two examples of examples/entanglement plot another quantity than their
text states. density_matrix: "eigenvalues of the reduced density matrix of the
full chain" is the one-body matrix <Cdag_j C_i> (trace N, not 1).
mutual_information: "between sites 1 and 2 and sites 3 and 4", "the two halves",
is the mutual information of the two middle sites alone. Both are run and
compared with a dense 4-spin state and with the trace of a density matrix."""
import os, sys, time, tempfile
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
EX = os.path.join(SRC, "..", "examples")
import numpy as np
import matplotlib
matplotlib.use("Agg")
os.chdir(tempfile.mkdtemp())


def source(path):
    return open(os.path.join(EX, path)).read()


def swap(src, old, new):
    assert src.count(old) >= 1, "the example no longer contains %r" % old
    return src.replace(old, new)


def run(src):
    g = {"__name__": "example"}
    exec(compile(src, "example", "exec"), g)
    return g


src = source("entanglement/density_matrix/main.py")
spectrum = run(src[:src.index("import matplotlib")])["spectrum"]
bad1 = True
for U in (0., 20.):
    w = np.sort(spectrum(U))[::-1]
    print("U=%4.1f 'density matrix' eigenvalues" % U, np.round(w, 4),
          "trace %.4f, number %d" % (w.sum(), len(w)))
    bad1 = bad1 and abs(w.sum()-1.) > 0.5
print("a pure state of 6 modes has a 64x64 density matrix: one 1, trace 1")

src = source("entanglement/mutual_information/main.py")
get = run(src[:src.index("cs = np.linspace")])["get"]
s = [np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
     np.diag([1., -1.])/2]


def site(o, i):
    return np.kron(np.kron(np.eye(2**i), o), np.eye(2**(3-i)))


def entropy(psi, keep):
    rest = [k for k in range(4) if k not in keep]
    m = psi.reshape([2]*4).transpose(keep+rest).reshape(2**len(keep), -1)
    p = np.linalg.svd(m, compute_uv=False)**2
    p = p[p > 1e-14]
    return -np.sum(p*np.log(p))


bad2 = True
for c in (0.5, 1.0):
    H = sum(J*site(o, i)@site(o, i+1) for i, J in enumerate((1., c, 1.))
            for o in s)
    psi = np.linalg.eigh(H)[1][:, 0]
    halves = entropy(psi, [0, 1]) + entropy(psi, [2, 3])  # S_AB = 0
    middle = entropy(psi, [1]) + entropy(psi, [2]) - entropy(psi, [1, 2])
    y = float(np.real(get(c)))
    print("c=%.1f example %.5f | halves {1,2},{3,4} %.5f | sites 2 and 3 %.5f"
          % (c, y, halves, middle))
    bad2 = bad2 and abs(y-halves) > 0.1*halves
print("density_matrix wrong:", bad1, " mutual_information wrong:", bad2)
print("VERDICT:", "BUG" if bad1 and bad2 else "OK")
````
Observed:

````
U= 0.0 'density matrix' eigenvalues [ 1.  1.  1.  0. -0. -0.] trace 3.0000, number 6
U=20.0 'density matrix' eigenvalues [0.5636 0.5583 0.5266 0.4734 0.4417 0.4364] trace 3.0000, number 6
a pure state of 6 modes has a 64x64 density matrix: one 1, trace 1
c=0.5 example 0.03046 | halves {1,2},{3,4} 0.18488 | sites 2 and 3 0.03046
c=1.0 example 0.14384 | halves {1,2},{3,4} 0.63874 | sites 2 and 3 0.14384
density_matrix wrong: True  mutual_information wrong: True
VERDICT: BUG
````
### 104. The example `time_evolution_fermions` states the correlator <A(t) B(0)>, which is zero there, and plots another average

`bug` (example) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `docs`

**Status**: FIXED in f0f54098, and the header of `tevol_auto_fallback` too.

**Where**: `examples/time_evolution/time_evolution_fermions/main.py`.

The curve is <A^dagger B(t) A>, the occupation after a particle is removed.
It agrees with this formula to 6.4e-15 and has a maximum of 0.543. The stated
correlator is 1.8e-17.

Repro, `docs/c4.py`:

````python
"""c4: examples/time_evolution/time_evolution_fermions says it computes
<GS|A(t) B|GS> with A = Cdag_0, B = N_0, which is zero at all times because A
changes the particle number. It calls evolution_ABA, <GS|A^dag B(t) A|GS>.
The ED curve of the example is compared with both, from dense matrices."""
import os, sys, time, tempfile
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
EX = os.path.join(SRC, "..", "examples")
import numpy as np
import matplotlib
matplotlib.use("Agg")
os.chdir(tempfile.mkdtemp())


def source(path):
    return open(os.path.join(EX, path)).read()


def swap(src, old, new):
    assert src.count(old) >= 1, "the example no longer contains %r" % old
    return src.replace(old, new)


def run(src):
    g = {"__name__": "example"}
    exec(compile(src, "example", "exec"), g)
    return g


src = swap(source("time_evolution/time_evolution_fermions/main.py"),
           "nt, dt = 300, 0.01", "nt, dt = 100, 0.01")
g = run(src)
t, y = np.real(np.array(g["t2"])), np.array(g["y2"])
n, V = g["n"], g["V"]
a, Z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])


def ann(i):
    out = np.eye(1)
    for k in range(n):
        out = np.kron(out, Z if k < i else (a if k == i else np.eye(2)))
    return out


C = [ann(i) for i in range(n)]
N = [c.T@c for c in C]
h = sum(C[i].T@C[i+1] + V*N[i]@N[i+1] for i in range(n-1))
h = h + h.T
e, v = np.linalg.eigh(h)
gs = v[:, 0]
print("gap above the ground state %.4f" % (e[1]-e[0]))
A, B = C[0].T, N[0]


def U(s):  # exp(-i h s)
    return (v*np.exp(-1j*e*s))@v.T


stated, aba = [], []
for s in t[::10]:
    u = U(s)
    stated.append(gs@(u.conj().T@(A@(u@(B@gs)))))
    w = u@(A@gs)
    aba.append(np.vdot(w, B@w))
y = y[::10]
print("max |curve of the example|          %.4e" % np.max(np.abs(y)))
print("max |stated <A(t) B(0)>|            %.4e" % np.max(np.abs(stated)))
print("max |curve - <A^dag B(t) A>|        %.4e" % np.max(np.abs(y-aba)))
bad = np.max(np.abs(y-np.array(stated))) > 0.05 and \
    np.max(np.abs(y-np.array(aba))) < 1e-2
print("VERDICT:", "BUG" if bad else "OK")
````
Observed:

````
example:35: UserWarning: FigureCanvasAgg is non-interactive, and thus cannot be shown
Max difference DMRG-ED = 7.650399846959033e-08
gap above the ground state 0.4074
max |curve of the example|          5.4341e-01
max |stated <A(t) B(0)>|            1.7929e-17
max |curve - <A^dag B(t) A>|        6.4393e-15
VERDICT: BUG
````
### 105. Two example headers state a wrong formula, one of a thermal spectrum and one of a distribution

`bug` (example) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `docs`

**Status**: FIXED in f0f54098. The code was right.

**Where**:
`examples/dynamical_correlator/finite_temperature_dynamical_correlator/main.py`,
`examples/magnetization/magnetization_distribution_moments/main.py`.

The thermal spectrum was stated with the weights p_n - p_m. The code gives the
one with p_n, to 3e-12, and the stated one is 0.624 of the peak off. The
distribution P(m) was stated with a factor <M^2>, 0.2055 here, and the
integral of the computed one is 1.

Repro, `docs/c5.py`:

````python
"""c5: the formula in the header of two spectral examples has the wrong weight.
finite_temperature_dynamical_correlator states S(w) with p_n - p_m (that is
chi''), the code gives p_n. magnetization_distribution_moments states
P(m) = sum_n |<n|M|GS>|^2 delta(m-m_n), whose integral is <M^2>, the code gives
|<n|GS>|^2, whose integral is 1. Both are run at a smaller size."""
import os, sys, time, tempfile
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
SRC = os.environ.get("DMRGPY_SRC",
    "<src>")
sys.path.insert(0, SRC)
EX = os.path.join(SRC, "..", "examples")
import numpy as np
import matplotlib
matplotlib.use("Agg")
os.chdir(tempfile.mkdtemp())


def source(path):
    return open(os.path.join(EX, path)).read()


def swap(src, old, new):
    assert src.count(old) >= 1, "the example no longer contains %r" % old
    return src.replace(old, new)


def run(src):
    g = {"__name__": "example"}
    exec(compile(src, "example", "exec"), g)
    return g


g = run(swap(source("dynamical_correlator/"
        "finite_temperature_dynamical_correlator/main.py"), "n = 6 ", "n = 4 "))
n, i, es, y = g["n"], g["i"], g["es"], np.array(g["y2"])
r = np.sqrt(2.)
sp = np.array([[0, r, 0], [0, 0, r], [0, 0, 0]])
s = [(sp+sp.T)/2, (sp-sp.T)/2j, np.diag([1., 0., -1.])]


def site(o, k):
    return np.kron(np.kron(np.eye(3**k), o), np.eye(3**(n-1-k)))


H = sum(site(o, k)@site(o, k+1) for k in range(n-1) for o in s)
e, v = np.linalg.eigh(H)
M2 = np.abs(v.conj().T@site(s[2], i)@v)**2  # [m,n]
p = np.exp(-(e-e[0])/0.3)
p = p/p.sum()
D = e[:, None]-e[None, :]  # E_m - E_n


def curve(w):
    keep = np.abs(w) > 1e-13
    d, w = D[keep], w[keep]
    return np.array([np.sum(w*0.05/np.pi/((x-d)**2+0.05**2)) for x in es])


code, stated = curve(M2*p[None, :]), curve(M2*(p[None, :]-p[:, None]))
top = np.max(np.abs(y))
d1 = np.max(np.abs(np.abs(y)-code))/top
d2 = np.max(np.abs(np.abs(y)-np.abs(stated)))/top
print("finite T: max diff over peak, to the p_n sum %.3e, "
      "to the stated p_n-p_m sum %.3e" % (d1, d2))
bad1 = d1 < 0.02 and d2 > 0.1

g = run(swap(source("magnetization/magnetization_distribution_moments/main.py"),
             "n = 20 ", "n = 8 "))
x, y = np.array(g["x"]), np.array(g["y"]).real
integral = np.sum((y[1:]+y[:-1])*np.diff(x))/2
m2 = float(np.real(g["sc"].vev(g["M"]*g["M"], mode="ED")))
print("P(m): integral of the example %.4f, stated formula <M^2> = %.4f, "
      "<GS|GS> = 1" % (integral, m2))
bad2 = abs(integral-1.) < 0.05 and abs(integral-m2) > 0.2
print("finite T formula wrong:", bad1, " P(m) formula wrong:", bad2)
print("VERDICT:", "BUG" if bad1 and bad2 else "OK")
````
Observed:

````
example:30: UserWarning: FigureCanvasAgg is non-interactive, and thus cannot be shown
example:34: UserWarning: FigureCanvasAgg is non-interactive, and thus cannot be shown
finite T: max diff over peak, to the p_n sum 2.973e-12, to the stated p_n-p_m sum 6.241e-01
P(m): integral of the example 1.0000, stated formula <M^2> = 0.2055, <GS|GS> = 1
finite T formula wrong: True  P(m) formula wrong: True
VERDICT: BUG
````
## Findings of hunt 5

These findings are about the code of the night itself or were met while
reading it. The outputs are of the second frozen copy.

### 106. `get_kondo_spectrum(mode="ED", submode="KRYLOV")` above 1024 states loses a ground state at exactly zero energy: 1.39 of the peak off

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `fixed`

**Status**: FIXED in cb7f5dde. The sparse searches of the lowest states go
through `algebra.hermitian_edge`, which moves the spectrum away from zero
before the search. NUMBERS CHANGE for a level at zero
(`tests/test_audit_2026_12_23_ed.py::test_a_level_at_zero_is_not_lost_by_the_sparse_searches`).

**Where**: `src/dmrgpy/kondospectrumtk/krylovkondo.py` `low_states`.

ARPACK first applies H to its start vector. This removes any state at exactly
zero energy, and the search returns the next levels without a message. An
exact zero is not rare. It is the vacuum of fermions, or a spin next to an
empty bath. The deflated search of the ground state was corrected the same
night in c590604e, but this search and the next two are other calls. With a
constant of 50 meV in H the same spectrum is right to 3.5e-15 at second order
and 4.1e-15 at third order.

Repro, `fixed/c1.py`:

````python
"""c1: get_kondo_spectrum(mode="ED", submode="KRYLOV") loses the ground state
when its energy is exactly zero, and returns the spectrum of excited states.
krylovkondo.low_states calls eigsh on the unshifted H above 1024 states; ARPACK
starts from H applied to its start vector, so an eigenvector with E = 0 whose
row of H is empty never comes out (the _off_zero fix is in algebra.py only).
Model: 7 spins 1, H = sum D_i Sz^2 + B Sz + Jz Sz Sz, ground state |0...0> at
E = 0 (2187 states). Ising coupling to neighbours in |0> does nothing, so the
exact answer is the spectrum of the tip spin alone (one site, full ED).
Control: the same H plus a constant, which cannot change dI/dV."""
import os, sys, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
warnings.simplefilter("ignore")

from dmrgpy import spinchain
from dmrgpy.kondospectrumtk import krylovkondo
meV = 1e-3
N = 7


def chain(n, c=0.):
    sc = spinchain.Spin_Chain(["S=1"]*n)
    h = 0
    for i in range(n):
        D = 4. if i == 0 else 5. + 0.375*i
        h = h + D*meV*sc.Sz[i]*sc.Sz[i] + 0.5*meV*sc.Sz[i]
    for i in range(n-1):
        h = h + 0.25*meV*sc.Sz[i]*sc.Sz[i+1]
    if c != 0.: h = h + c
    sc.set_hamiltonian(h)
    return sc


eV = np.linspace(-8., 8., 33)*meV + 1e-5
print("dimension %d, eigsh route above %d" % (3**N, krylovkondo.DENSE_DIM))
bug = {}
for order in (2, 3):
    kw = dict(site=0, Jrho_s=-0.05, U=0.2, T=1.0, order=order)
    ref = np.real(chain(1).get_kondo_spectrum(eV, **kw)[1])
    err = []
    for lab, c in (("E0 = 0", 0.), ("control, H + 50 meV", 50.*meV)):
        try:
            y = np.real(chain(N, c).get_kondo_spectrum(
                eV, submode="KRYLOV", **kw)[1])
        except Exception as ex:
            err.append(np.inf)
            print("order %d  %-20s %s: %s" % (order, lab, type(ex).__name__,
                                              str(ex)[:200]))
            continue
        err.append(np.max(np.abs(y-ref))/np.max(np.abs(ref)))
        print("order %d  %-20s max diff to one site %.3e of the peak"
              % (order, lab, err[-1]))
        print("    dI/dV at", np.round(eV[::8]/meV, 2), "meV:",
              np.round(y[::8], 5))
    print("    exact                               ", np.round(ref[::8], 5))
    bug[order] = err[0] > 1e-2 and err[1] < 1e-6
print("bound: BUG when E0=0 is off by more than 1e-2 of the peak and the "
      "control agrees to 1e-6")
print("VERDICT:", "BUG" if any(bug.values()) else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
dimension 2187, eigsh route above 1024
order 2  E0 = 0               max diff to one site 1.389e+00 of the peak
    dI/dV at [-7.99 -3.99  0.01  4.01  8.01] meV: [13.57168 13.67238 19.85486 13.65535 13.57168]
order 2  control, H + 50 meV  max diff to one site 3.534e-15 of the peak
    dI/dV at [-7.99 -3.99  0.01  4.01  8.01] meV: [13.57168  7.27147  1.00531  7.30552 13.57168]
    exact                                [13.57168  7.27147  1.00531  7.30552 13.57168]
order 3  E0 = 0               max diff to one site 1.437e+00 of the peak
    dI/dV at [-7.99 -3.99  0.01  4.01  8.01] meV: [15.04591 15.97409 25.49537 16.5731  15.21641]
order 3  control, H + 50 meV  max diff to one site 4.066e-15 of the peak
    dI/dV at [-7.99 -3.99  0.01  4.01  8.01] meV: [15.69884  9.69437  1.00424  8.42221 15.28323]
    exact                                [15.69884  9.69437  1.00424  8.42221 15.28323]
bound: BUG when E0=0 is off by more than 1e-2 of the peak and the control agrees to 1e-6
VERDICT: BUG
````
### 107. `get_esr_spectrum(mode="ED")` above 2000 states returns exactly 0 when the ground state is at zero energy

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `fixed`

**Status**: FIXED in cb7f5dde, by the same function and with the same test.
NUMBERS CHANGE for a level at zero.

**Where**: `src/dmrgpy/esrtk/spectrum.py` `_low_states`.

The lost state is the one that holds all the population. The signal at 30 and
34 GHz is 0 for -1.2246e-2 and 1.0184e-2. With a constant in H it is right to
7.1e-11.

Repro, `fixed/c2.py`:

````python
"""c2: get_esr_spectrum(mode="ED") above 2000 states loses the ground state
when its energy is exactly zero, and with it the ESR lines.
esrtk.spectrum._low_states calls eigsh on the unshifted H, and ARPACK never
returns a level at E = 0 whose row of H is empty.
Model: 7 spins 1 with an easy plane, H = sum D_i Sz^2 + B Sz + Jz Sz Sz, ground
state |0...0> at E = 0 (2187 states). At T = 0 the neighbours stay in |0>, so
the exact lines are those of the tip spin alone, at D_0 -+ B = 30 and 34 GHz.
Control: the same H plus a constant, which cannot change the spectrum."""
import os, sys, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
warnings.simplefilter("ignore")

from dmrgpy import spinchain
from dmrgpy.algebra import algebra
GHz = 4.135667696e-6 # eV
N = 7


def chain(n, c=0.):
    sc = spinchain.Spin_Chain(["S=1"]*n)
    h = 0
    for i in range(n):
        D = 32. if i == 0 else 40. + 3.*i
        h = h + D*GHz*sc.Sz[i]*sc.Sz[i] + 2.*GHz*sc.Sz[i]
    for i in range(n-1):
        h = h + 1.*GHz*sc.Sz[i]*sc.Sz[i+1]
    if c != 0.: h = h + c
    sc.set_hamiltonian(h)
    return sc


f = np.concatenate([np.linspace(29.98, 30.02, 21), np.linspace(33.98, 34.02, 21)])
kw = dict(tip=[0.6, 0., 0.8], site=0, T=0., T1=100., T2=50., f_ref=20.,
          rabi=1e-3, mode="ED")
ref = np.asarray(chain(1).get_esr_spectrum(f, **kw)[1])
print("one site: dI at 30 GHz %.6e, at 34 GHz %.6e" % (ref[10], ref[31]))
print("dimension %d, eigsh route above %d" % (3**N, algebra.maxsize))
err = []
for lab, c in (("E0 = 0", 0.), ("control, H + 50 GHz", 50.*GHz)):
    try:
        y = np.asarray(chain(N, c).get_esr_spectrum(f, **kw)[1])
        err.append(np.max(np.abs(y-ref))/np.max(np.abs(ref)))
        print("%-20s dI at 30 GHz %.6e, at 34 GHz %.6e, max diff %.3e of the "
              "peak" % (lab, y[10], y[31], err[-1]))
    except Exception as ex:
        err.append(np.inf)
        print("%-20s %s: %s" % (lab, type(ex).__name__, str(ex)[:200]))
print("bound: BUG when E0=0 is off by more than 1e-2 of the peak and the "
      "control agrees to 1e-4")
print("VERDICT:", "BUG" if err[0] > 1e-2 and err[1] < 1e-4 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
one site: dI at 30 GHz -1.224630e-02, at 34 GHz 1.018409e-02
dimension 2187, eigsh route above 2000
E0 = 0               dI at 30 GHz 0.000000e+00, at 34 GHz 0.000000e+00, max diff 1.000e+00 of the peak
control, H + 50 GHz  dI at 30 GHz -1.224630e-02, at 34 GHz 1.018409e-02, max diff 7.090e-11 of the peak
bound: BUG when E0=0 is off by more than 1e-2 of the peak and the control agrees to 1e-4
VERDICT: BUG
````
### 108. `get_dos(mode="ED")` above 4096 states misses a band edge at zero energy: the band starts at 0.90 and the integral is -4.8e4 for 1

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixed`

**Status**: FIXED in cb7f5dde (`algebra.hermitian_edge`). NUMBERS CHANGE for a
band edge at zero. The test of 106 checks the function at the upper edge.

**Where**: `src/dmrgpy/manybodydos.py` `_moments_ed`.

With a level outside the window the Chebyshev moments diverge. The result is
visibly wrong, and there is a warning, but it names the statistical error.

Repro, `fixed/c3.py`:

````python
"""c3: get_dos(mode="ED") above 4096 states takes its Chebyshev interval from
eigsh on the unshifted H, so a band edge at exactly E = 0 (the vacuum of
fermions with a positive onsite energy) is replaced by the next level. The
vacuum is then outside [-1,1], where the Chebyshev moments grow exponentially.
Model: 13 free spinless fermions, onsite 1 and hopping 0.05 (8192 states).
Reference: the exact levels, sums of the single-particle ones.
Control: the same H plus 0.5."""
import os, sys, warnings
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import dmrgpy
print("dmrgpy from", dmrgpy.__file__)
warnings.simplefilter("ignore")

from dmrgpy import fermionchain
from dmrgpy import manybodydos
L, t = 13, 0.05


def chain(c):
    fc = fermionchain.Fermionic_Chain(L)
    h = 0
    for i in range(L): h = h + fc.N[i]
    for i in range(L-1):
        h = h - t*(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
    if c != 0.: h = h + c
    fc.set_hamiltonian(h)
    return fc


levels = np.zeros(1)
for e1 in 1. - 2.*t*np.cos(np.pi*np.arange(1, L+1)/(L+1)):
    levels = np.concatenate([levels, levels + e1])
print("exact band [%.6f, %.6f]" % (levels.min(), levels.max()))
half = np.mean(levels < 6.5) # weight below the middle of a gap of clusters
print("dimension %d, eigsh route above %d" % (2**L, manybodydos.ED_FULL_DIM))
errs = []
for lab, c in (("E0 = 0", 0.), ("control, H + 0.5", 0.5)):
    es = np.linspace(-1., 14.5, 3101) + c
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, rho, rep = chain(c).get_dos(es=es, delta=0.2, mode="ED", info=True)
    de = es[1] - es[0]
    tot = np.sum(rho)*de
    low = np.sum(rho[es - c < 6.5])*de
    errs.append(max(abs(tot - 1.), abs(low - half)))
    print("%-17s band - c = [%.6f, %.6f], %d moments" % (lab,
          rep["band"][0] - c, rep["band"][1] - c, rep["nmoments"]))
    print("    integral %.4g (exact 1), weight below 6.5: %.4g (exact %.4f), "
          "largest rho %.4g" % (tot, low, half, np.max(np.abs(rho))))
    print("    warnings:", [str(w.message)[:110] for w in rec])
print("bound: BUG when E0=0 is off by more than 0.1 and the control is within 0.03")
print("VERDICT:", "BUG" if not errs[0] < 0.1 and errs[1] < 0.03 else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
exact band [0.000000, 13.000000]
dimension 8192, eigsh route above 4096
E0 = 0            band - c = [0.902507, 13.000000], 124 moments
    integral -4.757e+04 (exact 1), weight below 6.5: -4.768e+04 (exact 0.5000), largest rho 4.182e+07
    warnings: ["get_dos() is experimental (capability 'spectrum.many_body_dos'): its validation tests (ED on two models and a ", 'get_dos: the standard error of rho at its peak is 37.5% of it over 20 random states (warned above 5%); raise n
control, H + 0.5  band - c = [-0.000000, 13.000000], 134 moments
    integral 1 (exact 1), weight below 6.5: 0.4998 (exact 0.5000), largest rho 0.4046
    warnings: []
bound: BUG when E0=0 is off by more than 0.1 and the control is within 0.03
VERDICT: BUG
````
### 109. `get_krylov_spectrum` steps with an absolute dt=0.5: at a coupling of 100 two of four levels are off by 0.05 to 0.06 of the coupling, and nothing warns

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `units`

**Status**: PENDING

**Where**: `src/dmrgpy/krylovspectrum.py`;
`src/dmrgpy/pyitensor/clik.py` `krylov_spectrum`; `src/dmrgpy/cliksession.py`.

The levels come from the phases of a time step, so they are known modulo
2 pi/dt. At a scale s=100 the levels 3 and 4 of v3 are 5.4e-2 and 6.2e-2 off
in units of s, and the residual of level 3 is 1.3e-5. On "python" levels 2 to
4 are wrong and no warning is given. At s=0.01 all levels are off by 0.2 to
1.4 on both backends, because the snapshots hardly move. At s=1000 "python"
raises ZeroDivisionError. With dt=0.5/s every scale gives the numbers of s=1,
to 6.5e-4 or better.

Repro, `units/c1.py`:

````python
"""get_krylov_spectrum: the default step dt=0.5 is an absolute time, so the
levels of s*H are not s times the levels of H, and res does not say so.

Reference: the dense spectrum of a 6-site Heisenberg chain with a different
field on each site (no degenerate level), built here with numpy.
Control: the same call with dt=0.5/s, which is the same evolution as s=1."""
import os, sys, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import time
import numpy as np
from dmrgpy import spinchain, cppext

n, nlev = 6, 4
fields = [0.31, -0.17, 0.43, 0.11, -0.29, 0.23]


def dense():
    sx = np.array([[0, 1], [1, 0]])/2.
    sy = np.array([[0, -1j], [1j, 0]])/2.
    sz = np.diag([0.5, -0.5])

    def op(m, i):
        return np.kron(np.kron(np.eye(2**i), m), np.eye(2**(n-i-1)))
    h = sum(op(m, i) @ op(m, i+1) for i in range(n-1) for m in (sx, sy, sz))
    return h + sum(fields[i]*op(sz, i) for i in range(n))


exact = np.linalg.eigvalsh(dense())[:nlev]
print("exact levels of H:", np.round(exact, 6))


def run(version, s, dt=None):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1)) + sum(fields[i]*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(s*h)
    kw = {} if dt is None else dict(dt=dt)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        ev, res, _ = sc.get_krylov_spectrum(seed=0, **kw)
    said = [str(x.message)[:90] for x in w
            if "krylov" in str(x.message).lower()]
    e, r = np.real(-ev)/s, np.real(res)/s
    m = min(nlev, len(e))
    err = np.full(nlev, np.inf)
    err[:m] = np.abs(e[:m] - exact[:m])
    moved = np.full(nlev, np.nan)
    moved[:m] = r[:m]
    print("%-8s s=%-7g dt=%-8s levels %3d  E/s %s" % (
        version, s, "default" if dt is None else "%g" % dt, len(e),
        np.round(e[:m], 5)))
    print("      |E/s-exact| %s   res/s %s   %.1f s  warned: %s" % (
        np.array2string(err, precision=1),
        np.array2string(moved, precision=1), time.time()-t0, said))
    return err, moved, said


silent, wrong, sane = [], [], True
for version in ["python"] + ([3] if cppext.available(3) else []):
    err, _, _ = run(version, 1.0)
    sane = sane and bool(np.all(err < 1e-2))
    # an overflow inside ITensor aborts the process, so v3 skips s=1e3
    for s in ((1e2, 1e-2, 1e3) if version == "python" else (1e2, 1e-2)):
        c, _, _ = run(version, s, dt=0.5/s)
        sane = sane and bool(np.all(c < 1e-2))
        try:
            err, moved, said = run(version, s)
        except Exception as ex:
            print("%-8s s=%g raised %s: %s" % (version, s,
                                               type(ex).__name__, ex))
            wrong.append((version, s, "raised"))
            continue
        for k in range(nlev):
            if err[k] > 5e-2:
                wrong.append((version, s, k))
                # five hundred times more wrong than the tracking says
                if not said and (not np.isfinite(err[k]) or
                                 moved[k] < 1e-4):
                    silent.append((version, s, k))
print("s=1 and dt=0.5/s right to 1e-2 on every level:", sane)
print("levels off by more than 5e-2 at the default dt:", wrong)
print("of these with res/s < 1e-4 (or missing) and no warning:", silent)
print("VERDICT: " + ("BUG" if sane and silent else "OK"))
````
Observed:

````
exact levels of H: [-2.606515 -2.417017 -2.032021 -1.767621]
python   s=1       dt=default  levels  18  E/s [-2.60652 -2.41702 -2.03202 -1.76697]
      |E/s-exact| [8.7e-12 7.7e-10 5.2e-07 6.5e-04]   res/s [4.5e-12 3.0e-10 1.2e-07 8.0e-05]   0.8 s  warned: []
python   s=100     dt=0.005    levels  18  E/s [-2.60652 -2.41702 -2.03202 -1.76697]
      |E/s-exact| [8.7e-12 7.7e-10 5.2e-07 6.5e-04]   res/s [4.5e-12 3.0e-10 1.2e-07 8.0e-05]   0.7 s  warned: []
python   s=100     dt=default  levels   3  E/s [-2.60652  0.04524  0.21681]
      |E/s-exact| [6.2e-15 2.5e+00 2.2e+00     inf]   res/s [3.4e-15 1.1e-16 1.8e-15     nan]   0.5 s  warned: []
python   s=0.01    dt=50       levels  18  E/s [-2.60652 -2.41702 -2.03202 -1.76697]
      |E/s-exact| [8.7e-12 7.7e-10 5.2e-07 6.5e-04]   res/s [4.5e-12 3.0e-10 1.2e-07 8.0e-05]   0.8 s  warned: []
python   s=0.01    dt=default  levels   8  E/s [-2.4503  -2.16915 -1.08213 -0.89606]
      |E/s-exact| [0.2 0.2 0.9 0.9]   res/s [0. 0. 0. 0.]   0.6 s  warned: []
python   s=1000    dt=0.0005   levels  18  E/s [-2.60652 -2.41702 -2.03202 -1.76697]
      |E/s-exact| [8.7e-12 7.7e-10 5.2e-07 6.5e-04]   res/s [4.5e-12 3.0e-10 1.2e-07 8.0e-05]   0.7 s  warned: []
python   s=1000 raised ZeroDivisionError: division by zero
3        s=1       dt=default  levels  19  E/s [-2.60652 -2.41702 -2.03188 -1.76732]
      |E/s-exact| [1.7e-10 5.3e-07 1.4e-04 3.0e-04]   res/s [7.0e-11 1.4e-07 3.4e-05 5.7e-05]   0.9 s  warned: []
3        s=100     dt=0.005    levels  19  E/s [-2.60652 -2.41702 -2.03188 -1.76732]
      |E/s-exact| [1.7e-10 5.3e-07 1.4e-04 3.0e-04]   res/s [7.0e-11 1.4e-07 3.4e-05 5.7e-05]   0.8 s  warned: []
3        s=100     dt=default  levels  26  E/s [-2.60652 -2.41702 -1.9784  -1.70586]
      |E/s-exact| [1.4e-13 1.7e-08 5.4e-02 6.2e-02]   res/s [2.0e-13 3.4e-09 1.3e-05 2.6e-02]   15.4 s  warned: []
3        s=0.01    dt=50       levels  19  E/s [-2.60652 -2.41702 -2.03188 -1.76732]
      |E/s-exact| [1.7e-10 5.3e-07 1.4e-04 3.0e-04]   res/s [7.0e-11 1.4e-07 3.4e-05 5.7e-05]   0.8 s  warned: []
3        s=0.01    dt=default  levels   8  E/s [-2.1974  -1.48967 -0.65474 -0.45776]
      |E/s-exact| [0.4 0.9 1.4 1.3]   res/s [0. 0. 0. 0.]   0.6 s  warned: []
s=1 and dt=0.5/s right to 1e-2 on every level: True
levels off by more than 5e-2 at the default dt: [('python', 100.0, 1), ('python', 100.0, 2), ('python', 100.0, 3), ('python', 0.01, 0), ('python', 0.01, 1), ('python', 0.01, 2), ('python', 0.01, 3), ('python', 1000.0, 'raised'), (3, 100.0, 
of these with res/s < 1e-4 (or missing) and no warning: [('python', 100.0, 1), ('python', 100.0, 2), ('python', 100.0, 3), (3, 100.0, 2)]
VERDICT: BUG
````
### 110. The ED of an interleaved spinful chain in a sector gives an exactly zero spectrum for a charge-changing pair, where the peak is 0.85

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `combos`

**Status**: PENDING

**Where**: `src/dmrgpy/kpmsector.py` `channels`, `_target`;
`src/dmrgpy/multioperatortk/charge.py`.

The sector is Nf=3 and 2Sz=1, the pair is (Cup, Cdagup), and the submode is
KPM. The sites of this chain are single modes, and they do not carry a spin
charge. The code reads the change of Sz as zero, so it looks for a target
sector that is empty in its tables, and the curve is zero. Its integral should
be 0.575. In the sector 2Sz=0 the same call raises, and the pair (Sx, Sx) is
refused. The native chain gives the right curve in all three cases.

Repro, `combos/c1.py`:

````python
"""KPM of a pair that changes the charge, mode="ED", in a sector that
fixes Sz of a Spinful_Fermionic_Chain (interleaved sites).

The charge of Cdag_up is (Nf,2Sz) = (+1,+1). kpmsector reads it from the
site tables, and a spinless site has no Sz, so it takes (+1,0). At
Nf=3, 2Sz=1 the target it looks for, Nf=4 with 2Sz=1, has no states, and
the correlator comes back as an exact zero with no warning.
References: the native spinful chain, the same model with the same modes,
in the same sector (tests/test_kpm_sector_charged.py checks that route),
and the static sum rule, the integral of the curve = <A B>.
"""
import os, sys
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import fermionchain

N = 4
ES = np.linspace(-6., 14., 801)
KW = dict(mode="ED", submode="KPM", es=ES, delta=0.15)


def model(cls, **sector):
    fc = cls(N, itensor_version="python")
    h = 0
    for i in range(N-1):
        for s in ("up", "dn"):
            C, Cd = getattr(fc, "C"+s), getattr(fc, "Cdag"+s)
            h = h - (Cd[i]*C[i+1] + Cd[i+1]*C[i])
    h = h + sum(2.0*fc.Nup[i]*fc.Ndn[i] for i in range(N)) + 0.2*fc.Nup[0]
    fc.set_hamiltonian(h)
    fc.mode = "ED"  # an Sz sector of the interleaved chain is ED only
    fc.set_conserved_sector(**sector)
    return fc


INTER = fermionchain.Spinful_Fermionic_Chain
NATIVE = fermionchain.Spinful_Fermionic_Chain_Native
bad = False

print("== A. Nf=3, 2Sz=1, pair (Cup_2, Cdagup_2)")
f, g = model(INTER, Nf=3, Sz=1), model(NATIVE, Nf=3, Sz=1)
print("  E0 interleaved, native       ",
      f.gs_energy(mode="ED"), g.gs_energy(mode="ED"))
y = np.asarray(f.get_dynamical_correlator(name=(f.Cup[2], f.Cdagup[2]), **KW)[1])
z = np.asarray(g.get_dynamical_correlator(name=(g.Cup[2], g.Cdagup[2]), **KW)[1])
rule = 1.0 - f.vev(f.Nup[2], mode="ED").real
iy, iz = np.trapezoid(y.real, ES), np.trapezoid(z.real, ES)
print("  peak of the curve            ", np.max(np.abs(y)), np.max(np.abs(z)))
print("  integral, exact 1-<n_up,2>   ", iy, iz, rule)
if abs(iz-rule) > 0.03*rule:
    print("  the reference misses its own sum rule: this script is wrong")
elif np.max(np.abs(y-z)) > 1e-3*np.max(np.abs(z)):
    bad = True


def attempt(label, sector, pair):
    """The call on both chains, and the largest difference."""
    out = []
    for cls in (INTER, NATIVE):
        c = model(cls, **sector)
        try:
            out.append(np.asarray(c.get_dynamical_correlator(name=pair(c),
                                                             **KW)[1]))
            print("  %-26s peak %.6g" % (cls.__name__[:26],
                                         np.max(np.abs(out[-1]))))
        except Exception as e:
            out.append(None)
            print("  %-26s raised %s: %s" % (cls.__name__[:26],
                                             type(e).__name__, str(e)[:110]))
    if out[1] is None: return False   # not a supported call at all
    if out[0] is None: return True
    return np.max(np.abs(out[0]-out[1])) > 1e-3*np.max(np.abs(out[1]))


print("== B. Nf=2, 2Sz=0, pair (Cup_2, Cdagup_2)")
bad |= attempt("B", dict(Nf=2, Sz=0), lambda c: (c.Cup[2], c.Cdagup[2]))
print("== C. Nf=3, 2Sz=1, pair (Sx_1, Sx_2)")
bad |= attempt("C", dict(Nf=3, Sz=1), lambda c: (c.Sx[1], c.Sx[2]))
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
== A. Nf=3, 2Sz=1, pair (Cup_2, Cdagup_2)
  E0 interleaved, native        -2.9616762874480704 -2.9616762874480704
  peak of the curve             0.0 0.8537409014012333
  integral, exact 1-<n_up,2>    0.0 0.5751747346043775 0.5751947674425171
== B. Nf=2, 2Sz=0, pair (Cup_2, Cdagup_2)
  Spinful_Fermionic_Chain    raised ValueError: empty sector {'Nf': 3, 'Sz': 0}: no basis state of this chain carries those quantum numbers
  Spinful_Fermionic_Chain_Na peak 0.875308
== C. Nf=3, 2Sz=1, pair (Sx_1, Sx_2)
  Spinful_Fermionic_Chain    raised ValueError: this operator (Cdag[2]*C[3] + Cdag[3]*C[2]) does not conserve ['Sz'], which the conserved sector {'Nf': 3, 'Sz
  Spinful_Fermionic_Chain_Na peak 0.18178
VERDICT: BUG
````
### 111. `get_magnetization(mode="ED")` with `T=` or `wf=` raises a TypeError on the interleaved spinful chain

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `combos`

**Status**: PENDING

**Where**: `src/dmrgpy/pyfermion/mbfermion.py` `get_correlator`;
`src/dmrgpy/fermionchaintk/staticcorrelator.py`.

The transverse components go through a correlator that took neither keyword.
The native chain takes both. The second frozen copy is older than 22a373f8,
and in that commit `MBFermion.get_correlator` takes the keywords of `vev()`
(`tests/test_audit_2026_12_23_models.py::test_magnetization_of_a_thermal_and_of_an_excited_state_on_ed`).

Repro, `combos/c2.py`:

````python
"""get_magnetization(mode="ED", T=...) and (mode="ED", wf=...) on the
interleaved Spinful_Fermionic_Chain: the transverse components go through
MBFermion.get_correlator(name, pairs), which takes neither keyword.
Reference: one vev(S^a_i, mode="ED", ...) per component on the same chain,
and the native spinful chain, which takes both keywords.
"""
import os, sys
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import fermionchain

N = 3


def model(cls):
    fc = cls(N, itensor_version="python")
    h = 0
    for i in range(N-1):
        for s in ("up", "dn"):
            C, Cd = getattr(fc, "C"+s), getattr(fc, "Cdag"+s)
            h = h - (Cd[i]*C[i+1] + Cd[i+1]*C[i])
    h = h + sum(3.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5) for i in range(N))
    h = h + 0.4*fc.Sx[0] + 0.2*fc.Sy[1] + 0.3*fc.Sz[2]
    fc.set_hamiltonian(h)
    return fc


bad = False
for cls in (fermionchain.Spinful_Fermionic_Chain,
            fermionchain.Spinful_Fermionic_Chain_Native):
    c = model(cls)
    x = c.Sz[0]*c.get_gs(mode="ED")
    for label, kw in (("no keyword", {}), ("T=0.5", dict(T=0.5)),
                      ("wf=Sz_0|GS>", dict(wf=x))):
        ref = np.array([[c.vev(S[i], mode="ED", **kw).real
                         for S in (c.Sx, c.Sy, c.Sz)] for i in range(N)])
        try:
            m = np.asarray(c.get_magnetization(mode="ED", **kw))
            d = np.max(np.abs(m-ref))
            print("%-32s %-12s off by %.2e" % (cls.__name__, label, d))
            bad |= bool(d > 1e-8)
        except TypeError as e:
            print("%-32s %-12s TypeError: %s" % (cls.__name__, label, e))
            bad = True
print("VERDICT: BUG" if bad else "VERDICT: OK")
````
Observed:

````
Spinful_Fermionic_Chain          no keyword   off by 4.16e-17
Spinful_Fermionic_Chain          T=0.5        TypeError: MBFermion.get_correlator() got an unexpected keyword argument 'T'
Spinful_Fermionic_Chain          wf=Sz_0|GS>  TypeError: MBFermion.get_correlator() got an unexpected keyword argument 'wf'
Spinful_Fermionic_Chain_Native   no keyword   off by 0.00e+00
Spinful_Fermionic_Chain_Native   T=0.5        off by 0.00e+00
Spinful_Fermionic_Chain_Native   wf=Sz_0|GS>  off by 0.00e+00
VERDICT: BUG
````
### 112. `kpm_extrapolate` on a charge-changing pair in a sector works on moments without a scale: the same pair is refused at size 1 and is 0.10 of the peak off at size 1e-3

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `combos`

**Status**: PENDING

**Where**: `src/dmrgpy/kpmsector.py` `charged_moments`.

Complex moments cannot be extrapolated and are refused. The test for this is
absolute here, while the other routes divide by the norms of the two vectors.
For small operators the imaginary part passes the test and is then dropped.
Without the extrapolation the two curves agree to 9.3e-16.

Repro, `combos/c3.py`:

````python
"""kpm_extrapolate in a conserved sector, for a pair that changes the
charge: kpmsector.charged_moments calls extrapolate_moments on the raw
moments, while every other KPM route divides them by ||A^dag|0>|| ||B|0>||
first (extrapolate_bounded). The extrapolation is for real moments only
and refuses complex ones by a threshold in units of that bound, so here
the refusal depends on the norm of the operators.
Model: 6 spinless fermion sites with a complex hopping, Nf=3, pair
(C_0, Cdag_2), whose moments are complex. The correlator is bilinear, so
the call with eps*A, eps*B must do what the call with A, B does.
"""
import os, sys
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import fermionchain
try:
    import statsmodels # noqa: F401
except ImportError:
    print("statsmodels is not installed: nothing was tested")
    sys.exit(1)

N, EPS = 6, 1e-3
ES = np.linspace(-4., 6., 401)


def run(eps, extrapolate):
    fc = fermionchain.Fermionic_Chain(N, itensor_version="python")
    t = np.exp(0.6j)
    h = sum(t*fc.Cdag[i]*fc.C[i+1] + np.conj(t)*fc.Cdag[i+1]*fc.C[i]
            for i in range(N-1))
    h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(N-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3)
    fc.kpm_extrapolate = extrapolate
    try:
        y = fc.get_dynamical_correlator(mode="ED", submode="KPM",
                name=(eps*fc.C[0], eps*fc.Cdag[2]), es=ES, delta=0.1)[1]
        return np.asarray(y)/eps**2
    except NotImplementedError as e:
        print("  refused:", e)
        return None


print("no extrapolation, eps=1 and eps=%g" % EPS)
a, b = run(1.0, False), run(EPS, False)
print("  difference of the two scaled curves", np.max(np.abs(a-b)),
      " largest imaginary part", np.max(np.abs(a.imag)))
print("extrapolation, eps=1")
c = run(1.0, True)
print("extrapolation, eps=%g" % EPS)
d = run(EPS, True)
if d is not None:
    print("  returned a curve, off the converged one by",
          np.max(np.abs(d-a))/np.max(np.abs(a)), "of the peak")
same = (c is None) == (d is None) and (
    c is None or np.max(np.abs(c-d)) < 1e-6*np.max(np.abs(c)))
print("VERDICT: OK" if same else "VERDICT: BUG")
````
Observed:

````
no extrapolation, eps=1 and eps=0.001
  difference of the two scaled curves 9.305364597889227e-16  largest imaginary part 1.37559684753686
extrapolation, eps=1
  refused: Moment extrapolation is not implemented for complex moments, max imaginary part 0.36295
extrapolation, eps=0.001
  returned a curve, off the converged one by 0.10122420942299741 of the peak
VERDICT: BUG
````
### 113. The sector KPM of "python" runs a real recursion in complex arithmetic: 1.6 times slower

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixreal`

**Status**: PENDING

**Where**: `src/dmrgpy/pyitensor/chain.py` `kpm_dynamical_correlator`,
`general_kpm`, `_maximum_energy`; `src/dmrgpy/pyitensor/grading.py`.

The gain is 1.60 for (Sz, Sz) and 1.67 for (S-, S+) at 16 sites and `maxm=40`,
where the recursion is 97 percent of the call. The curves differ by 1.4e-11
of the peak.

Repro, `fixreal/c1.py`:

````python
"""fixreal c1 (optimization): KPM in a conserved sector on
itensor_version="python" runs the whole Chebyshev recursion in complex128 for
a real H, real operators and a real state. Chain.kpm_dynamical_correlator asks
`REAL_ARITHMETIC and not self.sector`, Chain.general_kpm (the pairs that change
the charge, kpmsector.py) never asks, and the projection of every vector
(grading.py) casts to complex. Since tonight the ground state, the penalty and
the excited states of a sector are float64, so the reason of development.md
("its start has complex coefficients") is gone.

The proposed version is built from the present source by textual patches.
Both are timed on one solved ground state, against ED for the values."""
import os, sys, time, inspect, textwrap
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import spinchain
from dmrgpy.pyitensor import chain as C, grading as G, backend as bk
from dmrgpy.pyitensor.mpsalgebra import real_copy


def patched(module, func, *subs):
    """func of module with the replacements made in its source"""
    src = textwrap.dedent(inspect.getsource(func))
    for a, b, count in subs:
        assert src.count(a) == count, (func.__name__, a, src.count(a))
        src = src.replace(a, b)
    ns = {}
    exec(compile(src, "<patched %s>" % func.__name__, "exec"),
         module.__dict__, ns)
    return ns[func.__name__]


KDC, GKPM = C.Chain.kpm_dynamical_correlator, C.Chain.general_kpm
RESH, BSVD, MOM = G.Grading._reshape, G.block_svd, C.Chain._kpm_moments

KDC2 = patched(C, KDC, ("if REAL_ARITHMETIC and not self.sector:",
                        "if REAL_ARITHMETIC:", 1))
RESH2 = patched(G, RESH, (", dtype=complex)", ")", 2))
BSVD2 = patched(G, BSVD,
    ("U = bk.zeros((m, keep))",
     "U = bk.zeros_for((m, keep), [b[2] for b in blocks])", 1),
    ("Vh = bk.zeros((keep, n))",
     "Vh = bk.zeros_for((keep, n), [b[3] for b in blocks])", 1))


def GKPM2(self, terms_x, wfa, wfb, kpmmaxm, kpm_accelerate, num_polynomials,
          kpm_cutoff, sector=None):
    m = self._mpo(terms_x)
    with bk.real_arithmetic():
        mr, a = C._real_mpo(m), real_copy(wfa)
        b = a if wfb is wfa else real_copy(wfb)
    real = all(x is not None for x in (mr, a, b))
    if not real:
        mr, a, b = m, wfa, wfb
    with bk.real_arithmetic(real):
        return self._kpm_moments(mr, a, b, num_polynomials, kpmmaxm,
                                 kpm_cutoff, kpm_accelerate, sector=sector)


SPENT, KINDS = [0.0], set()


def MOM2(self, m, vi, vj, *args, **kwargs):
    """_kpm_moments with a clock"""
    t0 = time.perf_counter()
    out = MOM(self, m, vi, vj, *args, **kwargs)
    SPENT[0] += time.perf_counter() - t0
    return out


PROJ = C.Chain._kpm_project


def PROJ2(self, a, grading):
    """_kpm_project, recording the type of the vector it leaves"""
    out = PROJ(self, a, grading)
    KINDS.add(str(out.A(2).array.dtype))
    return out


C.Chain._kpm_moments = MOM2
C.Chain._kpm_project = PROJ2


def use(new):
    C.Chain.kpm_dynamical_correlator = KDC2 if new else KDC
    C.Chain.general_kpm = GKPM2 if new else GKPM
    G.Grading._reshape = RESH2 if new else RESH
    G.block_svd = BSVD2 if new else BSVD


def chain(n, maxm):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.8*sc.Sz[i]*sc.Sz[i+1]
    for i in range(n):
        h = h + 0.1*np.cos(1.7*i)*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = maxm, 8
    sc.set_conserved_sector(Sz=0)
    return sc


def pairs(sc, i):
    up = sc.Sx[i] + 1j*sc.Sy[i]
    dn = sc.Sx[i] - 1j*sc.Sy[i]
    return {"SzSz": (sc.Sz[i], sc.Sz[i]), "S-S+": (dn, up)}


es, delta = np.linspace(-1., 5., 241), 0.3

# the values: 10 sites, where maxm=32 is exact, against ED in the sector
np.random.seed(1)
sc = chain(10, 32)
err = {}
for key, name in pairs(sc, 4).items():
    ye = np.asarray(sc.get_dynamical_correlator(mode="ED", submode="KPM",
                    name=name, es=es, delta=delta)[1])
    for new in (False, True):
        use(new)
        y = np.asarray(sc.get_dynamical_correlator(submode="KPM", name=name,
                       es=es, delta=delta)[1])
        err[key, new] = np.max(np.abs(y - ye))/np.max(np.abs(ye))
    print("10 sites %s: error against ED of the peak, present %.2e, "
          "proposed %.2e" % (key, err[key, False], err[key, True]))

# the times
n = 16
np.random.seed(2)
use(False)
sc = chain(n, 40)
t0 = time.perf_counter()
sc.gs_energy()
t_gs = time.perf_counter() - t0
print("%d sites, maxm 40: ground state %.2f s" % (n, t_gs))
ratios, moved = [], []
for key, name in pairs(sc, n//2).items():
    res = {}
    for new in (False, True):
        use(new)
        KINDS.clear()
        best, share = np.inf, 0.0
        for k in range(4): # the first is the warm up (band edges, windows)
            SPENT[0] = 0.0
            t0 = time.perf_counter()
            y = sc.get_dynamical_correlator(submode="KPM", name=name, es=es,
                                            delta=delta)[1]
            t = time.perf_counter() - t0
            if k > 0 and t < best:
                best, share = t, SPENT[0]/t
        res[new] = best, np.asarray(y)
        print("%s %s: %.3f s, recursion %.0f%% of it, dtype after the projection %s"
              % (key, "proposed" if new else "present ", best, 100*share,
                 sorted(KINDS)))
    d = np.max(np.abs(res[True][1]-res[False][1]))/np.max(np.abs(res[False][1]))
    ratios.append(res[False][0]/res[True][0])
    moved.append(d)
    print("%s: gain x%.2f, max difference %.2e of the peak; share of one "
          "correlator call in ground state + call %.0f%%"
          % (key, ratios[-1], d, 100*res[False][0]/(res[False][0] + t_gs)))
ok = all(err[k, True] < 1e-2 and err[k, True] < 2*err[k, False] + 1e-6
         for k in ("SzSz", "S-S+"))
# the bound: a gain of 1.3 on both pairs, the values as near ED as before
print("VERDICT: BUG (a real recursion in complex arithmetic)"
      if min(ratios) >= 1.3 and ok else "VERDICT: OK")
````
Observed:

````
10 sites SzSz: error against ED of the peak, present 5.24e-04, proposed 5.24e-04
10 sites S-S+: error against ED of the peak, present 1.61e-10, proposed 1.61e-10
16 sites, maxm 40: ground state 0.94 s
SzSz present : 2.425 s, recursion 97% of it, dtype after the projection ['complex128']
SzSz proposed: 1.515 s, recursion 96% of it, dtype after the projection ['float64']
SzSz: gain x1.60, max difference 1.36e-11 of the peak; share of one correlator call in ground state + call 72%
S-S+ present : 2.429 s, recursion 97% of it, dtype after the projection ['complex128']
S-S+ proposed: 1.458 s, recursion 94% of it, dtype after the projection ['float64']
S-S+: gain x1.67, max difference 1.13e-12 of the peak; share of one correlator call in ground state + call 72%
VERDICT: BUG (a real recursion in complex arithmetic)
````
### 114. ROOTN on ED builds a new Krylov basis for every frequency: one shared basis is 2.7 times faster at 12 spins

`optimization` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixresolvent`

**Status**: PENDING

**Where**: `src/dmrgpy/algebra/rootn.py` `lanczos_basis`,
`apply_fractional_resolvent`, `rootn_correlator`.

For 41 frequencies the time goes from 8.16 to 3.01 s at 12 spins. At 8 spins
the shared basis is slower for (Sz, Sz), 1.66 for 1.10 s, and 2.0 times faster
for a general pair. The gain therefore needs a large enough space.

Repro, `fixresolvent/c1.py`:

````python
"""c1 (optimization): mode="ED", submode="ROOTN" builds N Lanczos bases in the
full many-body space for every frequency and every Krylov dimension. Every
seed of the recursion is p(H) B|GS>, p a polynomial, so all of it lives in the
one Krylov space of b = B|GS> with M = N(nkry-1)+1 vectors (or the invariant
subspace), which no frequency changes. Proposed: build that basis Q once,
extend it when nkry grows, and run the same recursion on the coordinates, with
the tridiagonal T = Q^dag H Q in place of H.

Times the public call with the present function and with the proposed one
(patched into the same entry), and checks both against submode="INV".
Run:  DMRGPY_SRC=/path/to/src python3 c1.py
"""
import os, sys, time, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import spinchain
from dmrgpy.algebra import rootn

print("dmrgpy from", os.path.dirname(rootn.__file__))


class SeedSpace:
    """Lanczos basis of H from b, extended on demand, Q[:, :size]"""
    def __init__(self, H, b):
        self.H, self.norm = H, np.linalg.norm(b)
        self.dim = b.shape[0]
        self.Q = np.zeros((self.dim, 1), dtype=complex, order="F")
        self.Q[:, 0] = b/self.norm
        self.al, self.be = [], []  # T[j,j], T[j,j+1]
        self.size, self.closed, self.href = 1, False, None
        self.products, self.seconds = 0, 0.

    def extend(self, M):
        t = time.perf_counter()
        m = self._extend(M)
        self.seconds += time.perf_counter() - t
        return m

    def _extend(self, M):
        M = min(M, self.dim)
        if M > self.Q.shape[1] and not self.closed:
            Q = np.zeros((self.dim, M), dtype=complex, order="F")
            Q[:, :self.size] = self.Q[:, :self.size]
            self.Q = Q
        # T needs alpha of each vector, so vector j is applied when needed
        while len(self.al) < M and not self.closed:
            j = len(self.al)
            if j == self.size: self.push()  # vector j, from the last step
            w = self.H@self.Q[:, j]
            self.products += 1
            if self.href is None: self.href = np.linalg.norm(w)
            self.al.append(np.vdot(self.Q[:, j], w).real)
            V = self.Q[:, :j + 1]
            for _ in range(2):  # classical Gram-Schmidt, twice
                w = w - V@np.conj(np.conj(w)@V)  # no copy of V
            beta = np.linalg.norm(w)
            if (j + 1 == self.dim
                    or rootn.is_breakdown(beta, self.href, rootn.BREAKDOWN_RTOL_ED)):
                self.closed = True
                break
            self.next = (beta, w/beta)
        return min(M, self.size)

    def push(self):
        beta, q = self.next
        self.be.append(beta)
        self.Q[:, self.size] = q
        self.size += 1


def small_lanczos(al, be, c0, k):
    """rootn.lanczos_basis with the tridiagonal (al, be) as H"""
    m = len(al)
    Q = np.zeros((m, min(k, m)), dtype=complex, order="F")
    Q[:, 0] = c0/np.linalg.norm(c0)
    a, b, href, nb = [], [], None, 1
    for j in range(k):
        q = Q[:, j]
        w = al*q
        w[1:] += be*q[:-1]
        w[:-1] += be*q[1:]
        if href is None: href = np.linalg.norm(w)
        a.append(np.vdot(q, w).real)
        V = Q[:, :j + 1]
        for _ in range(2):
            w = w - V@np.conj(np.conj(w)@V)  # no copy of V
        beta = np.linalg.norm(w)
        if j == k - 1 or j + 1 == m: break
        if rootn.is_breakdown(beta, href, rootn.BREAKDOWN_RTOL_ED): break
        b.append(beta)
        Q[:, j + 1] = w/beta
        nb += 1
    return Q[:, :nb], np.diag(a) + np.diag(b, 1) + np.diag(b, -1)


SPACES = []


def proposed(H, wf0, e0, A, B, es, eta, N=8, nkry=None):
    s = rootn.mirror_factor(H, wf0, A, B)
    b = B@wf0
    if not np.linalg.norm(b) > 0.: return np.zeros(len(es), dtype=complex)
    space = SeedSpace(H, b)
    SPACES.append(space)

    def solve(omega, eta, k):
        M = N*(k - 1) + 1
        space_M = space.extend(M)
        # the M x M corner of T: the recursion never leaves it
        al = np.array(space.al[:space_M])
        be = np.array(space.be[:space_M - 1])
        c = np.zeros(space_M, dtype=complex)
        c[0] = space.norm
        exact = True
        for p in range(N):
            Q, T = small_lanczos(al, be, c, k)
            e, V = np.linalg.eigh(T)
            f = 1./((omega - e + e0 + 1j*eta)**(1./N))
            c = Q@(V@(f*(V[0]*np.linalg.norm(c))))
            exact = exact and Q.shape[1] < k
        w = A@(space.Q[:, :space_M]@c)
        return np.vdot(wf0, w), float(np.linalg.norm(w)), exact

    out, ks, changes = [], [], []
    for omega in es:
        gp, k, change = rootn.converged_resolvent(
            lambda k: solve(omega, eta, k), nkry, rootn.KRYLOV_CAP,
            rootn.KRYLOV_GROWTH)
        gm = s*np.conj(gp) if s is not None else solve(omega, -eta, k)[0]
        out.append(1j*(gp - gm)/(2.*np.pi))
        ks.append(k); changes.append(change)
    rootn.warn_unconverged(es, ks, changes, nkry, rootn.KRYLOV_CAP,
                           "submode='INV'", stacklevel=4)
    return np.array(out)


original = rootn.rootn_correlator
inside = [0.]


def timed(f):
    def g(*a, **k):
        t = time.perf_counter()
        r = f(*a, **k)
        inside[0] = time.perf_counter() - t
        return r
    return g


def chain(n):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.1*sc.Sz[0])  # a unique ground state
    return sc


def call(sc, pair, es, delta, f, submode="ROOTN"):
    rootn.rootn_correlator = timed(f)
    try:
        t = time.perf_counter()
        y = sc.get_dynamical_correlator(mode="ED", submode=submode, name=pair,
                                        es=es, delta=delta)[1]
        return time.perf_counter() - t, inside[0], np.asarray(y)
    finally:
        rootn.rootn_correlator = original


ratios, worst = {}, 0.
delta = 0.2
for n, ne in ((8, 41), (12, 41)):
    sc = chain(n)
    es = np.linspace(0., 3., ne)
    # an adjoint pair (one pass) and, at n=8, a general complex pair (two)
    pairs = {"SzSz": (sc.Sz[n//2], sc.Sz[n//2])}
    if n == 8:
        pairs["general"] = (sc.Sx[2] + 1j*sc.Sz[2]*sc.Sx[3], sc.Sx[3] + sc.Sy[4]*sc.Sz[5])
    for label, pair in pairs.items():
        call(sc, pair, es[:1], delta, original)  # warm up: H and |GS>
        call(sc, pair, es[:1], delta, proposed)
        best = {}
        for name, f in (("present", original), ("proposed", proposed)):
            runs = [call(sc, pair, es, delta, f) for _ in range(3)]
            best[name] = min(runs, key=lambda r: r[0])
        to, io, yo = best["present"]
        tn, _, yn = best["proposed"]
        diff = np.max(np.abs(yo - yn))/np.max(np.abs(yo))
        worst = max(worst, diff)
        ratios[(n, label)] = to/tn
        sp = SPACES[-1]
        print("n=%2d %-8s %2d frequencies: present %.3f s, proposed %.3f s, "
              "ratio %.2f, share of ROOTN in the call %.3f, max difference "
              "/ peak %.2e, shared basis %d vectors, %d products, %.3f s" % (n, label, ne, to, tn, to/tn,
              io/to, diff, sp.size, sp.products, sp.seconds))
        if n == 8:
            yi = call(sc, pair, es, delta, original, submode="INV")[2]
            peak = np.max(np.abs(yi))
            print("      against INV: present %.2e, proposed %.2e of the peak"
                  % (np.max(np.abs(yo - yi))/peak, np.max(np.abs(yn - yi))/peak))
# the optimization stands if the curve is the same (1e-8 of the peak, six
# orders below KRYLOV_TOL) and the call is 1.3 times faster on 12 sites. The
# basis is paid once, so the gain grows with the number of frequencies
gain = ratios[(12, "SzSz")]
print("ratio at n = 12: %.2f, largest difference: %.2e" % (gain, worst))
print("VERDICT: BUG" if gain >= 1.3 and worst < 1e-8 else "VERDICT: OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/algebra
n= 8 SzSz     41 frequencies: present 1.097 s, proposed 1.658 s, ratio 0.66, share of ROOTN in the call 0.998, max difference / peak 6.22e-15, shared basis 233 vectors, 233 products, 0.059 s
      against INV: present 1.42e-06, proposed 1.42e-06 of the peak
n= 8 general  41 frequencies: present 2.416 s, proposed 1.208 s, ratio 2.00, share of ROOTN in the call 0.999, max difference / peak 3.67e-09, shared basis 256 vectors, 256 products, 0.071 s
      against INV: present 5.60e-04, proposed 5.60e-04 of the peak
n=12 SzSz     41 frequencies: present 8.164 s, proposed 3.012 s, ratio 2.71, share of ROOTN in the call 1.000, max difference / peak 2.17e-11, shared basis 353 vectors, 353 products, 1.687 s
ratio at n = 12: 2.71, largest difference: 3.67e-09
VERDICT: BUG
````
### 115. After `gs_energy_generalized`, `submode="SECTOR"` returns the spectrum of the plain ground state: 0.96 of the peak off, silently

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `fixground`

**Status**: PENDING

**Where**: `src/dmrgpy/groundstate.py` `gs_energy_generalized`;
`src/dmrgpy/sectordc.py` `_supplied_state_energy`, `_poles_for_pair`.

The generalized state stays on the chain, and the docstring says that the
correlators then measure it. CVM does. SECTOR solves the ground state of the
sector itself, and refuses when the state of the chain is another one. This
test reads a flag that is set for a state given by `set_gs`, and the
generalized solve does not set it. The same state handed over by `set_gs` is
refused.

Repro, `fixground/c1.py`:

````python
"""c1: submode="SECTOR" after gs_energy_generalized(A). The docstring says
every correlator then measures the generalized state wg, as after set_gs(wg).
SECTOR measures the plain ground state of wg's charge sector instead, and says
nothing, while it refuses the same state when it is set with set_gs(wg).
A = 1+0.8*Sz_0 commutes with Sz_tot and not with H, so wg has a sharp charge
and is no eigenstate of H. Reference: dense eigh(H,A) and the Lehmann sums of
wg and of the ground state of its sector. Control: submode="CVM"."""
import os, sys, warnings, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)


def dense(ch, op):
    M = ch.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


n, delta, BOUND = 4, 0.15, 0.1
es = np.linspace(-1.5, 3.5, 251)


def lehmann(H, B, x):
    """sum_n |<n|B|x>|^2 delta(w-(E_n-<x|H|x>)), Lorentzians"""
    en, U = np.linalg.eigh(H)
    x = x/np.linalg.norm(x)
    ex = np.real(np.vdot(x, H@x))
    w = np.abs(U.conj().T@(B@x))**2
    return sum(wi*delta/np.pi/((es-(ei-ex))**2+delta**2)
               for ei, wi in zip(en, w))


bug = False
for v in BACKENDS:
    sc = spinchain.Spin_Chain([2]*n, itensor_version=v)
    sc.maxm, sc.nsweeps, sc.cutoff = 40, 14, 1e-12
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)) + 0.3*sum(sc.Sz))
    A = 1 + 0.8*sc.Sz[0]
    ed = spinchain.Spin_Chain([2]*n)       # only for the dense matrices
    ed.set_hamiltonian(sum(ed.SS(i, i+1) for i in range(n-1)) + 0.3*sum(ed.Sz))
    H, B = dense(ed, ed.hamiltonian), dense(ed, ed.Sz[0])
    Ad = np.eye(len(H)) + 0.8*B
    q = np.real(np.diag(sum(dense(ed, ed.Sz[i]) for i in range(n))))
    lams, V = sla.eigh(H, Ad)
    wg = V[:, 0]/np.linalg.norm(V[:, 0])
    c = np.real(np.vdot(wg, q*wg))
    s = np.where(np.abs(q-c) < 1e-6)[0]
    eh, Uh = np.linalg.eigh(H[np.ix_(s, s)])
    g = np.zeros(len(H), complex); g[s] = Uh[:, 0]
    ywg, yg = lehmann(H, B, wg), lehmann(H, B, g)
    peak = ywg.max()
    lam = sc.gs_energy_generalized(A)
    print("%s: lambda err %.1e, gap of lambda %.3f, <Sz_tot> %.3f, "
          "|<g|wg>|^2 %.4f, max|exact(wg)-exact(g)|/peak %.3f"
          % (v, lam-lams[0], lams[1]-lams[0], c, abs(np.vdot(g, wg))**2,
             np.max(np.abs(ywg-yg))/peak), flush=True)
    err = {}
    for sub in ("CVM", "SECTOR"):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, y = sc.get_dynamical_correlator(submode=sub, delta=delta,
                    name=(sc.Sz[0], sc.Sz[0]), es=es)
        y = np.real(y)
        err[sub] = np.max(np.abs(y-ywg))/peak
        print("  %-6s against exact(wg) %.3f of the peak, against "
              "exact(plain ground state) %.3f, warnings %s"
              % (sub, err[sub], np.max(np.abs(y-yg))/peak,
                 sorted({str(x.message)[:60] for x in w})), flush=True)
    bug = bug or (err["SECTOR"] > BOUND and err["CVM"] < BOUND)
    try:   # the same state, handed over by the caller
        sc.set_gs(sc.get_gs().copy())
        sc.get_dynamical_correlator(submode="SECTOR", delta=delta,
                name=(sc.Sz[0], sc.Sz[0]), es=es)
        print("  after set_gs(wg): SECTOR answers")
    except NotImplementedError as e:
        print("  after set_gs(wg): SECTOR refuses,", str(e)[:120])
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
python: lambda err -1.3e-15, gap of lambda 0.151, <Sz_tot> -0.000, |<g|wg>|^2 0.7001, max|exact(wg)-exact(g)|/peak 0.963
  CVM    against exact(wg) 0.000 of the peak, against exact(plain ground state) 0.963, warnings []
  SECTOR against exact(wg) 0.963 of the peak, against exact(plain ground state) 0.000, warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduc']
<src>/dmrgpy/sectordc.py:284: UserWarning: get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 6, the dimension of the target sector Sz=0 -- that is every state it holds, so the Lehmann sum is complete rather than truncated.
  warnings.warn(
  after set_gs(wg): SECTOR refuses, get_dynamical_correlator(submode="SECTOR"): the state set on this chain (set_gs()/set_initial_wf()) has energy -1.385985
3: lambda err -4.4e-16, gap of lambda 0.151, <Sz_tot> -0.000, |<g|wg>|^2 0.7001, max|exact(wg)-exact(g)|/peak 0.963
  CVM    against exact(wg) 0.000 of the peak, against exact(plain ground state) 0.963, warnings []
  SECTOR against exact(wg) 0.963 of the peak, against exact(plain ground state) 0.000, warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduc']
<src>/dmrgpy/sectordc.py:284: UserWarning: get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 6, the dimension of the target sector Sz=0 -- that is every state it holds, so the Lehmann sum is complete rather than truncated.
  warnings.warn(
  after set_gs(wg): SECTOR refuses, get_dynamical_correlator(submode="SECTOR"): the state set on this chain (set_gs()/set_initial_wf()) has energy -1.385985
VERDICT: BUG
````
### 116. `get_gs(best=True)` on a non-Hermitian chain raises a TypeError after its first solve

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixground`

**Status**: PENDING

**Where**: `src/dmrgpy/groundstate.py` `best_gs`.

The energies are complex and they are compared with `<`. This happens on v3
and on "python".

Repro, `fixground/c2.py`:

````python
"""c2: get_gs(best=True) on a non-Hermitian chain. best_gs compares e0<emin,
and gs_energy() of a non-Hermitian H returns a Python complex, so it raises
TypeError after the first of its n solves. Reference: get_gs() on the same
chain against the dense spectrum."""
import os, sys, warnings, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)


def dense(ch, op):
    M = ch.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


n, bug = 6, False
for v in BACKENDS:
    fc = fermionchain.Fermionic_Chain(n, itensor_version=v)
    fc.maxm, fc.nsweeps = 30, 10
    h = sum(-1.0*fc.Cdag[i]*fc.C[i+1] - 0.7*fc.Cdag[i+1]*fc.C[i]
            + 0.5*fc.N[i]*fc.N[i+1] for i in range(n-1))
    h = h + sum((0.1*i + 0.05j*(-1)**i)*fc.N[i] for i in range(n))
    fc.set_hamiltonian(h)
    ev = np.linalg.eigvals(dense(fc, h))
    ref = ev[np.argmin(ev.real)]
    fc.get_gs()
    print("%s: get_gs() e0 %r (%s), dense %r, error %.1e"
          % (v, fc.e0, type(fc.e0).__name__, complex(ref), abs(fc.e0-ref)),
          flush=True)
    try:
        fc.get_gs(best=True, n=2)
        e = fc.gs_energy()
        print("  get_gs(best=True, n=2): e0 %r, error %.1e" % (e, abs(e-ref)))
        try:   # the pair must survive for the biorthogonal readers
            fc.get_dynamical_correlator(submode="KPM", E_max=12., delta=0.3,
                    n=40, name=(fc.C[0], fc.Cdag[0]), es=np.linspace(0, 1, 3))
            print("  NH-KPM afterwards: answers")
        except Exception as x:
            print("  NH-KPM afterwards: %s: %s"
                  % (type(x).__name__, str(x)[:120]))
    except TypeError as x:
        bug = True
        print("  get_gs(best=True, n=2): TypeError:", x)
        traceback.print_exc(limit=-1)
print("VERDICT:", "BUG" if bug else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
python: get_gs() e0 (-2.0210637569622834+0.0014616785357979727j) (complex), dense (-2.021063756962289+0.0014616785357980944j), error 5.8e-15
Traceback (most recent call last):
  File "<src>/dmrgpy/groundstate.py", line 42, in best_gs
    if e0<emin: # only keep this one if it actually improves on the best
       ^^^^^^^
TypeError: '<' not supported between instances of 'complex' and 'float'
  get_gs(best=True, n=2): TypeError: '<' not supported between instances of 'complex' and 'float'
3: get_gs() e0 (-2.0210637569622825+0.0014616785357979849j) (complex), dense (-2.021063756962289+0.0014616785357980944j), error 6.7e-15
Traceback (most recent call last):
  File "<src>/dmrgpy/groundstate.py", line 42, in best_gs
    if e0<emin: # only keep this one if it actually improves on the best
       ^^^^^^^
TypeError: '<' not supported between instances of 'complex' and 'float'
  get_gs(best=True, n=2): TypeError: '<' not supported between instances of 'complex' and 'float'
VERDICT: BUG
````
### 117. `gs_energy()` after `gs_energy_generalized` can return the lowest energy of another charge sector: -2.0020 for -2.4936 in 2 of 20 calls on v3, with `converged` True

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixground`

**Status**: PENDING

**Where**: `src/dmrgpy/groundstate.py` `gs_energy_generalized`,
`gs_energy_single`.

The metric is 1 + 0.3 Sz_tot, so the generalized state has Sz=-1. The next
`gs_energy()` starts from it. The two wrong calls ended in the lowest level of
Sz=-1, and the others went back to Sz=0. On "python" 0 of 8 calls failed.
After `restart()` all calls are right.

Repro, `fixground/c4.py`:

````python
"""c4: after gs_energy_generalized(A) the session holds the generalized state
wg with no energy. The next plain solve that the store does not answer (maxm
raised, or maxde= given) sweeps H from wg. wg is in the charge sector of the
smallest lambda, not in that of E0, and a two-site sweep of a state with a
sharp charge stays there: gs_energy() returns the lowest energy of the wrong
sector, with a zero energy fluctuation. Reference: dense H.
Several draws, since a random start leaves a small weight in other sectors
that may let a sweep escape."""
import os, sys, warnings, traceback
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(k, "1")
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
import scipy.linalg as sla
import dmrgpy
from dmrgpy import spinchain, fermionchain, cppext
print("dmrgpy from", dmrgpy.__file__)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
print("backends", BACKENDS, flush=True)


def dense(ch, op):
    M = ch.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


n, a, BOUND = 6, 0.3, 1e-5
wrong = 0
for v in BACKENDS:
    for draw in range(4 if v == "python" else 10):
        for how in ("maxm raised", "maxde=1e-6"):
            sc = spinchain.Spin_Chain([2]*n, itensor_version=v)
            sc.maxm, sc.nsweeps, sc.cutoff = 40, 12, 1e-12
            sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
            Q = sum(sc.Sz)
            if draw == 0 and how == "maxm raised":
                ed = spinchain.Spin_Chain([2]*n)   # only for the dense matrices
                ed.set_hamiltonian(sum(ed.SS(i, i+1) for i in range(n-1)))
                H = dense(ed, ed.hamiltonian)
                q = np.round(np.real(np.diag(sum(dense(ed, ed.Sz[i])
                                                 for i in range(n)))), 6)
                E0 = np.linalg.eigvalsh(H)[0]
                low = {float(c): np.linalg.eigvalsh(H[np.ix_(q == c, q == c)])[0]
                       for c in (-1., 0., 1.)}
                lamx = sla.eigh(H, np.eye(len(H)) + a*np.diag(q),
                                eigvals_only=True)[0]
                print("dense: E0 %.8f, lowest per Sz %s, smallest lambda %.8f"
                      % (E0, low, lamx))
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                lam = sc.gs_energy_generalized(1 + a*Q)
                q0 = float(np.real(sc.vev(Q)))
                rest = sc.generalized_certificate["restarts"]
                if how == "maxm raised":
                    sc.maxm = 60
                    e = sc.gs_energy()
                else:
                    e = sc.gs_energy(maxde=1e-6)
                cert = sc.gs_certificate
                q1 = float(np.real(sc.vev(Q)))
                sc.restart()
                ref = sc.gs_energy()       # the documented way, the control
            bad = abs(e-E0) > BOUND
            wrong += bad
            print("%-6s draw %d %-11s lambda err %.1e (<Sz> %+.3f, restarts "
                  "%d) | gs_energy %.8f err %.1e <Sz> %+.3f %s | after "
                  "restart() err %.1e | converged %s, warnings %s"
                  % (v, draw, how, lam-lamx, q0, rest, e, e-E0, q1,
                     "WRONG" if bad else "ok", ref-E0,
                     None if cert is None else cert.get("converged"),
                     sorted({str(x.message)[:60] for x in w})), flush=True)
print("wrong by more than %g: %d calls" % (BOUND, wrong))
print("VERDICT:", "BUG" if wrong else "OK")
````
Observed:

````
dmrgpy from <src>/dmrgpy/__init__.py
backends ['python', 3]
dense: E0 -2.49357713, lowest per Sz {-1.0: np.float64(-2.001995356898533), 0.0: np.float64(-2.493577133887927), 1.0: np.float64(-2.0019953568985316)}, smallest lambda -2.85999337
python draw 0 maxm raised lambda err -5.3e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 1.8e-15 <Sz> -0.000 ok | after restart() err 2.7e-15 | converged True, warnings []
python draw 0 maxde=1e-6  lambda err -5.3e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 1.3e-15 <Sz> -0.000 ok | after restart() err 2.2e-15 | converged True, warnings []
python draw 1 maxm raised lambda err -6.7e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 2.2e-15 <Sz> -0.000 ok | after restart() err 0.0e+00 | converged True, warnings []
python draw 1 maxde=1e-6  lambda err -6.2e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 0.0e+00 <Sz> -0.000 ok | after restart() err 2.7e-15 | converged True, warnings []
python draw 2 maxm raised lambda err -6.2e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 8.9e-16 <Sz> -0.000 ok | after restart() err 4.4e-16 | converged True, warnings []
python draw 2 maxde=1e-6  lambda err -7.1e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 0.0e+00 <Sz> -0.000 ok | after restart() err 0.0e+00 | converged True, warnings []
python draw 3 maxm raised lambda err -6.2e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 4.4e-16 <Sz> -0.000 ok | after restart() err -4.4e-16 | converged True, warnings []
python draw 3 maxde=1e-6  lambda err -5.8e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 1.3e-15 <Sz> -0.000 ok | after restart() err -4.4e-16 | converged True, warnings []
dense: E0 -2.49357713, lowest per Sz {-1.0: np.float64(-2.001995356898533), 0.0: np.float64(-2.493577133887927), 1.0: np.float64(-2.0019953568985316)}, smallest lambda -2.85999337
3      draw 0 maxm raised lambda err -3.1e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err -8.9e-16 <Sz> +0.000 ok | after restart() err 8.9e-16 | converged True, warnings []
3      draw 0 maxde=1e-6  lambda err -4.4e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.00199536 err 4.9e-01 <Sz> -1.000 WRONG | after restart() err 8.9e-16 | converged True, warnings []
3      draw 1 maxm raised lambda err -3.1e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357707 err 6.7e-08 <Sz> -0.000 ok | after restart() err 1.3e-15 | converged False, warnings ['reusing the stored ground state: the DMRG ground state di
3      draw 1 maxde=1e-6  lambda err -4.4e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err -2.2e-15 <Sz> +0.000 ok | after restart() err -1.8e-15 | converged True, warnings []
3      draw 2 maxm raised lambda err -3.1e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 8.9e-16 <Sz> -0.000 ok | after restart() err -1.3e-15 | converged True, warnings []
3      draw 2 maxde=1e-6  lambda err -3.6e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 4.4e-16 <Sz> +0.000 ok | after restart() err -8.9e-16 | converged True, warnings []
3      draw 3 maxm raised lambda err -3.6e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357694 err 1.9e-07 <Sz> -0.000 ok | after restart() err 0.0e+00 | converged False, warnings ['reusing the stored ground state: the DMRG ground state di
3      draw 3 maxde=1e-6  lambda err -4.0e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err -2.7e-15 <Sz> -0.000 ok | after restart() err 3.1e-15 | converged True, warnings []
3      draw 4 maxm raised lambda err -4.4e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 1.3e-15 <Sz> +0.000 ok | after restart() err -8.9e-16 | converged True, warnings []
3      draw 4 maxde=1e-6  lambda err -2.7e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 4.4e-16 <Sz> +0.000 ok | after restart() err -1.8e-15 | converged True, warnings []
3      draw 5 maxm raised lambda err -4.4e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 4.4e-16 <Sz> +0.000 ok | after restart() err 4.4e-16 | converged True, warnings []
3      draw 5 maxde=1e-6  lambda err -2.7e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err -4.4e-16 <Sz> -0.000 ok | after restart() err 1.8e-15 | converged True, warnings []
3      draw 6 maxm raised lambda err -4.9e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 1.3e-15 <Sz> +0.000 ok | after restart() err -2.2e-15 | converged True, warnings []
3      draw 6 maxde=1e-6  lambda err -4.4e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 8.9e-16 <Sz> -0.000 ok | after restart() err 4.4e-16 | converged True, warnings []
3      draw 7 maxm raised lambda err -4.4e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.00199536 err 4.9e-01 <Sz> -1.000 WRONG | after restart() err 0.0e+00 | converged True, warnings []
3      draw 7 maxde=1e-6  lambda err -3.1e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err 2.2e-15 <Sz> -0.000 ok | after restart() err -4.4e-16 | converged True, warnings []
3      draw 8 maxm raised lambda err -3.6e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err 0.0e+00 <Sz> +0.000 ok | after restart() err 0.0e+00 | converged True, warnings []
3      draw 8 maxde=1e-6  lambda err -3.6e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err -3.6e-15 <Sz> +0.000 ok | after restart() err 4.4e-16 | converged True, warnings []
3      draw 9 maxm raised lambda err -3.6e-15 (<Sz> -1.000, restarts 0) | gs_energy -2.49357713 err -3.1e-15 <Sz> +0.000 ok | after restart() err -4.4e-16 | converged True, warnings []
3      draw 9 maxde=1e-6  lambda err -2.7e-15 (<Sz> -1.000, restarts 1) | gs_energy -2.49357713 err -4.4e-16 <Sz> +0.000 ok | after restart() err -8.9e-16 | converged True, warnings []
wrong by more than 1e-05: 2 calls
VERDICT: BUG
````
### 118. The multiplet route of the NRG, now the default of `chain_poles` and `stm_spectrum`, has no fallback for an eigensolver that does not converge

`bug` (crash) &middot; severity **LOW** &middot; CONFIRMED with an injected failure &middot; lens `fixnrg`

**Status**: PENDING

**Where**: `src/dmrgpy/nrgsu2.py` `iterate`; compare `_eigh` of
`src/dmrgpy/nrgspectral.py`.

The abelian route repeats a failed block with another LAPACK driver. The
multiplet route calls `eigh` directly. The script makes one block fail on
purpose. `su2=False` survives it with an error of 1.4e-14, and the default
call raises LinAlgError. No failure was seen in a normal run.

Repro, `fixnrg/c2.py`:

````python
"""chain_poles and stm_spectrum moved to the spin multiplets by default. The
abelian pass diagonalizes with nrgspectral._eigh, which falls back to the MRRR
driver when the divide and conquer driver of LAPACK fails (its docstring: the
OpenBLAS of one workstation failed on a 79 x 79 block of a free chain).
nrgsu2.iterate calls np.linalg.eigh itself, so the default call has no such
fallback. The failure depends on the LAPACK build, so here it is injected:
np.linalg.eigh raises LinAlgError on blocks of one size, once per call."""
import os, sys, warnings
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import nrgspectral as ns
warnings.simplefilter("ignore")
print("module", ns.__file__)

real = np.linalg.eigh
state = dict(left=0, hit=None)


def failing(H, *a, **k):
    if state["left"] > 0 and H.ndim == 2 and H.shape[0] >= 30:
        state["left"] -= 1
        state["hit"] = H.shape
        raise np.linalg.LinAlgError("Eigenvalues did not converge")
    return real(H, *a, **k)


ZS = np.array([0.3+0.05j, -0.2+0.03j, 0.02+0.02j, 0.8+0.1j])


def resolvent(r):
    return np.array([np.sum(r.weight/(z - r.omega)) for z in ZS])


kw = dict(ns=1, n=10, JK=0.3, Lambda=4.0, keep=200, T=0.0)
ref = resolvent(ns.chain_poles(su2=False, **kw))
out = {}
for name, extra in (("su2=False", dict(su2=False)), ("default", {}),
                    ("su2=True", dict(su2=True))):
    state.update(left=1, hit=None)
    np.linalg.eigh = failing
    try:
        r = ns.chain_poles(**kw, **extra)
        d = float(np.max(np.abs(resolvent(r) - ref))/np.max(np.abs(ref)))
        out[name] = "error %.1e, su2 route %s" % (d, r.su2) 
        ok = d < 1e-8
    except np.linalg.LinAlgError as e:
        out[name], ok = "LinAlgError: %s" % e, False
    finally:
        np.linalg.eigh = real
    out[name] = (ok, out[name])
    print("%-10s one failed block %s: %s" % (name, state["hit"], out[name][1]))
clean = resolvent(ns.chain_poles(**kw))
print("default without a failure, distance to su2=False: %.1e"
      % (np.max(np.abs(clean - ref))/np.max(np.abs(ref))))
print("bound: BUG if su2=False survives the failed block and the default "
      "call does not")
print("VERDICT:", "BUG" if out["su2=False"][0] and not out["default"][0]
      else "OK")
````
Observed:

````
module <src>/dmrgpy/nrgspectral.py
su2=False  one failed block (48, 48): error 1.4e-14, su2 route False
default    one failed block (35, 35): LinAlgError: Eigenvalues did not converge
su2=True   one failed block (35, 35): LinAlgError: Eigenvalues did not converge
default without a failure, distance to su2=False: 2.2e-15
bound: BUG if su2=False survives the failed block and the default call does not
VERDICT: BUG
````
### 119. `evolve_imaginary_time(shift="ground")` leaves the sector of its start: the energy ends at -3.1 for 0.9, silently, on both backends

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `fixevolve`

**Status**: PENDING

**Where**: `src/dmrgpy/imaginarytime.py` `_GroundShift`.

The start has no overlap with the global ground state, so the exact evolution
goes to the lowest state it contains, at 0.9. While the energy stands still at
1.1, the steps damp everything below. When the state then relaxes to the level
at 0.9, this damping is switched off, and the next steps amplify the rounding
part on the ground state. On v3 the energy is right to 3e-3 at tau=57.6, and
at tau=72 it is -3.1. On "python" it is already 0.58 at tau=57.6.

Repro, `fixevolve/c1.py`:

````python
"""evolve_imaginary_time(shift="ground") on DMRG: a start with no weight on
the ground state, which passes late from one level of its sector to a lower
one. When <H> falls again, _GroundShift.measured drops empty and gain, and
the next grid step is u = dtau (l-E0) = 30 to 60 trapezoid substeps with E0
at z = -1, each of which multiplies the ground state by 3. The rounding on
the ground state (1e-16) then takes the state over, with no warning.

Model, 3 spins 1/2: a dimer J S1.S2 (J=4) with both spins along the same
tilted direction, a pure triplet (energy J/4 at every tau, conserved total
spin), and one free spin with field b, up with an amplitude a down. Exact:
  E(tau) = J/4 + (b/2) (A-B)/(A+B), A = (1-a^2) e^{-b tau}, B = a^2 e^{b tau}
E0 = -3J/4 - b/2 is a singlet, which the start does not hold."""
import os, sys, time, warnings
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import spinchain, cppext
from dmrgpy.mps import MPS

J = 4.


def start(sc, a):
    v = np.array([np.cos(0.4), np.sin(0.4)*np.exp(0.7j)])
    vecs = [np.array([np.sqrt(1.-a*a), a], dtype=complex), v, v]
    arrays = [x.reshape(1, 2, 1).astype(complex) for x in vecs]
    return MPS(sc, cpp_handle=sc._session.mps_from_site_arrays(arrays)).copy()


def exact(tau, a, b):
    r = np.log(a*a/(1.-a*a)) + 2.*b*np.asarray(tau)
    return J/4. - 0.5*b*np.tanh(0.5*r)


worst, nwarn = 0., 0
backends = ([3] if cppext.available(3) else []) + ["python"]
for iv in backends:
    for a, b, tau in [(1e-4, 0.2, 115.2), (1e-4, 0.2, 100.),
                      (1e-4, 0.18, 128.), (1e-3, 0.2, 115.2)]:
        sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=iv)
        sc.maxm = 10
        h = J*(sc.Sx[1]*sc.Sx[2]+sc.Sy[1]*sc.Sy[2]+sc.Sz[1]*sc.Sz[2]) \
            + b*sc.Sz[0]
        sc.set_hamiltonian(h)
        wf = start(sc, a)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            taus, e = sc.evolve_imaginary_time_and_measure(h, wf, tau)
        nw = sum(issubclass(w.category, RuntimeWarning) for w in rec)
        e = np.real(e)
        ref = exact(taus, a, b)
        # while the free spin is turning the time step is coarse, so compare
        # at the end, where the exact state sits on the lower level
        print("backend %s a=%g b=%g tau=%g: E(tau)=%.6f exact=%.6f "
              "E0=%.6f warnings=%d time=%.1fs"
              % (iv, a, b, tau, e[-1], ref[-1], -0.75*J-0.5*b, nw,
                 time.time()-t0))
        for k in range(len(taus)-9, len(taus)):
            print("    tau=%8.3f  E=%.6f  exact=%.6f" % (taus[k], e[k], ref[k]))
        if ref[-1] < J/4.-0.49*b and nw == 0:  # turned, and no warning
            worst = max(worst, abs(e[-1]-ref[-1]))
print("largest silent error of the final energy: %.3e (bound 0.3, above b, "
      "so that a late turn of the free spin does not count)" % worst)
print("VERDICT: BUG" if worst > 0.3 else "VERDICT: OK")
````
Observed:

````
backend 3 a=0.0001 b=0.2 tau=115.2: E(tau)=-3.100000 exact=0.900000 E0=-3.100000 warnings=0 time=0.4s
    tau=  28.800  E=1.099832  exact=1.099799
    tau=  36.000  E=1.098014  exact=1.096475
    tau=  43.200  E=1.077392  exact=1.051561
    tau=  50.400  E=0.964259  exact=0.929880
    tau=  57.600  E=0.904932  exact=0.901953
    tau=  72.000  E=-3.099997  exact=0.900006
    tau=  86.400  E=-3.100000  exact=0.900000
    tau= 100.800  E=-3.100000  exact=0.900000
    tau= 115.200  E=-3.100000  exact=0.900000
backend 3 a=0.0001 b=0.2 tau=100: E(tau)=-3.100000 exact=0.900000 E0=-3.100000 warnings=0 time=0.3s
    tau=  25.000  E=1.099961  exact=1.099956
[... 25 lines left out ...]
    tau=  86.400  E=-3.082099  exact=0.900000
    tau= 100.800  E=-3.084408  exact=0.900000
    tau= 115.200  E=-3.086420  exact=0.900000
backend python a=0.0001 b=0.2 tau=115.2: E(tau)=-3.100000 exact=0.900000 E0=-3.100000 warnings=0 time=1.3s
    tau=  28.800  E=1.099832  exact=1.099799
    tau=  36.000  E=1.098014  exact=1.096475
    tau=  43.200  E=1.077392  exact=1.051561
    tau=  50.400  E=0.964259  exact=0.929880
    tau=  57.600  E=0.581689  exact=0.901953
    tau=  72.000  E=-3.099996  exact=0.900006
    tau=  86.400  E=-3.100000  exact=0.900000
    tau= 100.800  E=-3.100000  exact=0.900000
    tau= 115.200  E=-3.100000  exact=0.900000
backend python a=0.0001 b=0.2 tau=100: E(tau)=-3.100000 exact=0.900000 E0=-3.100000 warnings=0 time=0.9s
    tau=  25.000  E=1.099961  exact=1.099956
    tau=  31.250  E=1.099629  exact=1.099465
    tau=  37.500  E=1.096515  exact=1.093669
    tau=  43.750  E=1.069197  exact=1.043036
    tau=  50.000  E=0.968108  exact=0.934178
    tau=  62.500  E=-3.099682  exact=0.900277
    tau=  75.000  E=-3.099996  exact=0.900002
    tau=  87.500  E=-3.100000  exact=0.900000
    tau= 100.000  E=-3.100000  exact=0.900000
backend python a=0.0001 b=0.18 tau=128: E(tau)=-3.083236 exact=0.910000 E0=-3.090000 warnings=0 time=0.7s
    tau=  32.000  E=1.089849  exact=1.089819
    tau=  40.000  E=1.088215  exact=1.086828
    tau=  48.000  E=1.069679  exact=1.046405
    tau=  56.000  E=0.967884  exact=0.936892
    tau=  64.000  E=-2.859901  exact=0.911757
    tau=  80.000  E=-2.884681  exact=0.910006
    tau=  96.000  E=-3.081320  exact=0.910000
    tau= 112.000  E=-3.082338  exact=0.910000
    tau= 128.000  E=-3.083236  exact=0.910000
backend python a=0.001 b=0.2 tau=115.2: E(tau)=-3.100000 exact=0.900000 E0=-3.100000 warnings=0 time=0.7s
    tau=  28.800  E=1.084217  exact=1.081701
    tau=  36.000  E=0.982056  exact=0.971580
    tau=  43.200  E=0.907387  exact=0.906068
    tau=  50.400  E=-3.099823  exact=0.900351
    tau=  57.600  E=-3.099995  exact=0.900020
    tau=  72.000  E=-3.100000  exact=0.900000
    tau=  86.400  E=-3.100000  exact=0.900000
    tau= 100.800  E=-3.100000  exact=0.900000
    tau= 115.200  E=-3.100000  exact=0.900000
largest silent error of the final energy: 4.000e+00 (bound 0.3, above b, so that a late turn of the free spin does not count)
VERDICT: BUG
````
### 120. `exponential(nt0=3)` on a spin-5/2 chain returns a state of norm squared 1.9e9, silently

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixevolve`

**Status**: PENDING

**Where**: `src/dmrgpy/mpsalgebra.py` `exponential_dmrg`.

The number of steps given by the caller is taken as it is, also when each
step is too long for the polynomial. The test for a too small `nt0` uses the
sum of the coefficients, which for spins above 1/2 is much smaller than the
band of H. With 6 steps the norm squared is 0.77 and with 12 it is 0.996, both
without a warning. The default `nt0=None` has an error of 1.8e-7.

Repro, `fixevolve/c2.py`:

````python
"""exponential(h, wf, nt0=N): the band solve and the warning on too few
steps are skipped when |dt| * sum|coefficients| <= N. That sum bounds h only
for local operators of norm <= 1. For S=5/2 (Sz Sz up to 6.25) or bosons the
argument of the order-8 polynomial can be several units, and the state comes
back with a wrong norm and phase and no warning.
Reference: a product eigenstate of an Ising or onsite h, phase e^{-iE}."""
import os, sys, warnings
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import spinchain, cppext

worst = 0.
backends = ([3] if cppext.available(3) else []) + ["python"]
for iv in backends:
    n = 4
    sc = spinchain.Spin_Chain(["S=5/2"]*n, itensor_version=iv)
    sc.maxm = 20
    sc.set_hamiltonian(-1.*sum(sc.Sz))
    wf = sc.get_gs()  # all spins up
    wf = wf.normalize()
    models = [("Ising Sz Sz", sum(sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)),
               6.25*(n-1), n-1.),
              ("Heisenberg", sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]
                                 + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)),
               6.25*(n-1), 3.*(n-1))]
    for name, h, E, scale in models:
        print("backend %s %s: E of the start %.6f (exact %.6f)"
              % (iv, name, sc.aMb(wf, h, wf).real, E))
        for nt0 in (int(np.ceil(scale)), int(2*scale), int(4*scale), None):
            kw = {} if nt0 is None else dict(nt0=nt0)
            with warnings.catch_warnings(record=True) as rec:
                warnings.simplefilter("always")
                out = sc.exponential(-1j*h, wf, **kw)
            nw = sum(issubclass(w.category, RuntimeWarning) for w in rec)
            o = complex(sc.overlap(wf, out))
            err = abs(o-np.exp(-1j*E))
            print("   nt0=%s: |out|^2=%.6e  |<wf|out>-e^{-iE}|=%.3e  "
                  "warnings=%d" % (nt0, sc.overlap(out, out).real, err, nw))
            if nw == 0 and nt0 is not None: worst = max(worst, err)
print("largest silent error with nt0= : %.3e (bound 1e-2)" % worst)
print("VERDICT: BUG" if worst > 1e-2 else "VERDICT: OK")
````
Observed:

````
backend 3 Ising Sz Sz: E of the start 18.750000 (exact 18.750000)
   nt0=3: |out|^2=1.881342e+09  |<wf|out>-e^{-iE}|=4.338e+04  warnings=0
   nt0=6: |out|^2=7.719521e-01  |<wf|out>-e^{-iE}|=4.251e-01  warnings=0
   nt0=12: |out|^2=9.964198e-01  |<wf|out>-e^{-iE}|=1.816e-03  warnings=0
   nt0=None: |out|^2=9.999998e-01  |<wf|out>-e^{-iE}|=1.814e-07  warnings=0
backend 3 Heisenberg: E of the start 18.750000 (exact 18.750000)
   nt0=9: |out|^2=9.661954e-01  |<wf|out>-e^{-iE}|=1.788e-02  warnings=0
   nt0=18: |out|^2=9.998850e-01  |<wf|out>-e^{-iE}|=7.131e-05  warnings=0
   nt0=36: |out|^2=9.999997e-01  |<wf|out>-e^{-iE}|=2.795e-07  warnings=0
   nt0=None: |out|^2=9.999998e-01  |<wf|out>-e^{-iE}|=2.032e-07  warnings=0
backend python Ising Sz Sz: E of the start 18.750000 (exact 18.750000)
   nt0=3: |out|^2=1.881342e+09  |<wf|out>-e^{-iE}|=4.338e+04  warnings=0
   nt0=6: |out|^2=7.719521e-01  |<wf|out>-e^{-iE}|=4.251e-01  warnings=0
   nt0=12: |out|^2=9.964198e-01  |<wf|out>-e^{-iE}|=1.816e-03  warnings=0
   nt0=None: |out|^2=9.999998e-01  |<wf|out>-e^{-iE}|=1.814e-07  warnings=0
backend python Heisenberg: E of the start 18.750000 (exact 18.750000)
   nt0=9: |out|^2=9.661954e-01  |<wf|out>-e^{-iE}|=1.788e-02  warnings=0
   nt0=18: |out|^2=9.998850e-01  |<wf|out>-e^{-iE}|=7.131e-05  warnings=0
   nt0=36: |out|^2=9.999997e-01  |<wf|out>-e^{-iE}|=2.795e-07  warnings=0
   nt0=None: |out|^2=9.999998e-01  |<wf|out>-e^{-iE}|=2.033e-07  warnings=1
largest silent error with nt0= : 4.338e+04 (bound 1e-2)
VERDICT: BUG
````
### 121. `evolve_imaginary_time(mode="ED")` leaves an exact excited eigenstate: -2.4936 for 1.25

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `fixevolve`

**Status**: PENDING

**Where**: `src/dmrgpy/imaginarytime.py` `_ed`.

The start is an eigenstate to 1.6e-31 in the variance, with an overlap of
5.0e-17 with the ground state. In imaginary time this rounding part grows as
an exponential of the energy difference. It dominates from tau=12.5 on. DMRG
stays at 1.25 up to tau=100 on both backends.

Repro, `fixevolve/c3.py`:

````python
"""evolve_imaginary_time(mode="ED") from a state whose sector is protected by
the total spin and not by zeros of the vector: a ferromagnet along a tilted
axis under the antiferromagnetic Heisenberg chain. It is an exact eigenstate,
E = (n-1)/4 at every tau. The reference route multiplies the rounding on the
ground state by e^{(E-E0) tau} and ends in the ground state, with no
warning, while the DMRG route now stays."""
import os, sys, warnings
sys.path.insert(0, os.environ["DMRGPY_SRC"])
import numpy as np
from dmrgpy import spinchain, cppext
from dmrgpy.mps import MPS

n, tau = 6, 100.
t, f = 0.8, 0.7
axis = (np.sin(t)*np.cos(f), np.sin(t)*np.sin(f), np.cos(t))
v = np.array([np.cos(t/2), np.sin(t/2)*np.exp(1j*f)])
E = (n-1)/4.


def chain(iv):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=iv)
    sc.maxm = 20
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    return sc, h


def run(sc, h, wf, **kw):
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        taus, e = sc.evolve_imaginary_time_and_measure(h, wf, tau, **kw)
    nw = sum(issubclass(w.category, RuntimeWarning) for w in rec)
    return taus, np.real(e), nw


sc, h = chain("python")
sc.set_hamiltonian(-1.*sum(axis[0]*sc.Sx[i]+axis[1]*sc.Sy[i]+axis[2]*sc.Sz[i]
                           for i in range(n)))
wf = sc.get_gs(mode="ED")  # the ferromagnet along the axis
x = np.array(wf.v).reshape(-1)
sc.set_hamiltonian(h)
taus, e, nw = run(sc, h, wf, mode="ED")
M = sc.get_ED_obj().MO2matrix(h)
M = np.array(M.todense() if hasattr(M, "todense") else M)
w, U = np.linalg.eigh(M)
print("start: energy variance %.1e, |<GS|start>| = %.1e, E0 = %.6f"
      % (np.linalg.norm(M@x-E*x)**2, abs(np.vdot(U[:, 0], x)), w[0]))
first = next((t for t, y in zip(taus, e) if abs(y-E) > 0.1), None)
print("mode=ED: E(tau=%g) = %.6f, exact %.6f, warnings %d, leaves at tau=%s"
      % (tau, e[-1], E, nw, first))
bad = abs(e[-1]-E) if nw == 0 else 0.
for iv in ([3] if cppext.available(3) else []) + ["python"]:
    sc, h = chain(iv)
    sc.set_hamiltonian(h)
    arrays = [v.reshape(1, 2, 1).astype(complex)]*n
    wf = MPS(sc, cpp_handle=sc._session.mps_from_site_arrays(arrays)).copy()
    taus, e, nw = run(sc, h, wf)
    print("DMRG %s: E(tau=%g) = %.6f, exact %.6f, warnings %d"
          % (iv, tau, e[-1], E, nw))
print("silent error of mode=ED: %.3e (bound 1e-3)" % bad)
print("VERDICT: BUG" if bad > 1e-3 else "VERDICT: OK")
````
Observed:

````
start: energy variance 1.6e-31, |<GS|start>| = 5.0e-17, E0 = -2.493577
mode=ED: E(tau=100) = -2.493577, exact 1.250000, warnings 0, leaves at tau=12.5
DMRG 3: E(tau=100) = 1.250000, exact 1.250000, warnings 0
DMRG python: E(tau=100) = 1.250000, exact 1.250000, warnings 0
silent error of mode=ED: 3.744e+00 (bound 1e-3)
VERDICT: BUG
````
## Refuted by the run

These claims of hunts 3 to 5 did not hold when their script was run, or the
gain did not pass the bound of the script in every case that it asks for.

- The elastic peak that `spin_spectral_function(connected=True)` leaves on a
  truncated state (`esr`). It is removed in 4 of 4 cases, and the two energies
  agree to 2.3e-14.
- A missing conjugation in the noisy split of the v3 iDMRG (`cppinfinite`).
  The median error at a complex phase of the hopping, 4.5e-5, is ten times the
  one of the real case, but far below the bound 6e-4 of the script. The algebra
  was corrected anyway in b66a3b05, on both backends
  (`tests/test_audit_2026_12_23_infperf.py::test_noise_split_keeps_the_leading_states_of_both_density_matrices`,
  which tests "python").
- One sweep for the Kondo screening and the Kondo cloud in a Gaussian basis
  (`gaussian`). The v3 cloud takes 0.26 s for 0.34 s. In the site basis the
  gain is real, 0.365 to 0.016 s on "python" and 0.096 to 0.010 s on v3 at 15
  sites, and this part was taken in a4eec895
  (`test_audit_2026_12_23_kondotk.py::test_screening_by_one_sweep`).
- Real arithmetic in the circuit of a Gaussian state (`gaussian`). The gain is
  1.48 for a Slater determinant and 1.16 for a BdG state.
- Fewer pairs in the perturbative dI/dV on a superconductor (`ysrrest`). The
  gain is 1.2 to 1.5. The memory goes from 1132 to 268 MB, which is left open.
- Repeated checks inside a TDZ step (`spectral2`). The gain is 1.17 at 12
  sites.
- The DMRG noise that does not follow the units of H (`units`). The median
  errors are the same in both units, 2.858e-6 and 3.478e-4 on the two models.
- Shared tip vertices in the multiplet NRG (`fixnrg`). The median gain is
  1.29, between 0.91 and 1.74.

## Picks made in the night

These choices were made without the author, who can change each of them.

- `cvm_solver="direct"` is the default of `submode="CVM"` (d010a38b). On the
  test case the exact value is 0.6389294136, the direct solve gives 0.63892941
  and the conjugate gradient 0.61918812.
- `chain_poles` and `stm_spectrum` take `su2="auto"`, the multiplet route where
  the model allows it (9dd9de56).
- The non-Hermitian KPM returns a density per area of the complex plane
  (67d3fca5).
- The Krylov basis of ROOTN grows by itself until the result is stable.
- `get_correlation_entropy_density` has one entry per physical site (72).
- The excitations of a v3 infinite chain run through the Python kernels on the
  ground state of v3 (54).
- `spectral_weights` returns the branches of the parity sector of its operator
  (54).
- The step of TD and TDZ and the angle of TDZ follow the energy reach of the
  operators (94, 95). `LAST_ORDER_TOL` is 3e-2, since at `n_max=1` a smaller
  value warns about the default angle itself.
- The interval of `submode="maxent"` comes from the moments (82).
- `berry_phase_matrix` keeps its sign, and its docstring states the convention
  (83).
- New refusals, where the code returned a wrong number or failed later: METTS
  of a non-Hermitian H, thermal averages of a non-Hermitian H above the dense
  size, effective couplings that the manifold does not determine (84),
  `kpm_finite` with a window below 3 sites on v3 (60), a Wilson chain with
  more sites than the star has levels, and an NRG head whose Hamiltonian was
  changed after it was built.

## Left open, and new leads

Nothing in this list was fixed. An item without a number was not measured.

Time evolution and spectra:

- `REACH_PHASE`, the constant of the default step, was measured on one
  truncated chain only. With a large reach the cost grows silently, and with
  `nt` alone given the total time becomes shorter silently.
- For `factor>1` the cubic spline of 97 still acts as a filter. By a formula of
  the reader it lowers the highest lines by up to 1 percent.
- `evolve_imaginary_time` with `nsteps=16` at tau=100 leaks 1e-4 without
  a warning.
- `kondospectrumtk/dmrgtwotime.py` does not expand its start, so the trap of
  99 is possible there for a Hamiltonian that skips a site.
- `KrylovSpectrum.matrix_elements` of `pyitensor/clik.py` could use the batch
  of 96.
- The test of the growing ROOTN basis is weak.

Infinite chains:

- The sign of the fermionic window on v3 is tested only through the spectrum.
  The window refuses the topological phase, and the vacuum branch doubles its
  cost.
- The C++ routines `vumps_excitation_*` still have no string and still build
  rank-4 tensors. They are off the public route. `vx_canonicalize_n1` and
  `vumps_complete_mixed_gauge` build rank-4 tensors too.
- The string of 54 is used only when H has an operator with a fermionic name
  (`C`, `Cdag`). By reading, a chain on fermionic sites written with `A` and
  `Adag` keeps the old label of the momentum.
- The iDMRG growth of "python" in real arithmetic for a real H (`infidmrg`).
  The first script stopped with an error of its own, and no output of the
  second one was kept, so there is no number.

NRG, Kondo and superconductors:

- TASK for a thermal mixture of heads, needed next to a Coulomb step (73).
  `JOINED_WEIGHT_TOL` is not calibrated, and the joined weight is a field of the
  result but not in `info`.
- `handover_change` depends on the density of the grid (74).
- The exact head of `nrgmps.get_stm_spectrum` on multiplets, the rotated pass
  of `junction_poles`, and an easy axis in `charge_scan`.
- The memory of `ysrtk/bcsperturbative.py`, see above.
- The partner poles of 67 are warned up to the energy spread of the state,
  not up to the broadening.

Ground states, operators and speed:

- `VARIANCE_ROUND_TOL` should be checked on converged states at 60 to 100
  sites (78).
- `gs_energy(maxit=)` on a non-Hermitian chain drops the keyword silently
  (102).
- `rediagonalize` has n^2 overlaps that could be one batch.
- The two-sided MPO builder still uses an SVD, METTS runs in complex
  arithmetic for a real H, and the steady state of a Lindbladian on ED comes
  from a dense diagonalization.
- The batched four-point engine can pass its budget of 2 GB at large sizes,
  by an estimate. This now concerns v3 too (66).
- The random starts of v3 come from `std::random_device`, so no seed repeats a
  v3 run. The default ground state in `test_audit_2026_11_21_nh` fails on v3
  in about 1 of 16 draws, at a level that is nearly degenerate. It does so on
  `675ea457` too.

Julia:

- `clik.jl` cuts the state with `truncate!` after its expansion, and an
  exception inside `start_expand` stops the call.
- Density matrices and entropies could use the exported site tensors, as the
  other backends do. The gain was not timed.

For the author:

- For a non-Hermitian H the average at T=0 is not the limit of the averages at
  small T. Which one should `T=0` give?
- The example `charge_gap` prints E(N+2) - E(N) under the name of the charge
  gap.

## Ruled out

The hunters and readers compared these parts with a derivation by hand and
found them correct. Only the first bullet was run.

- Measured in the reviews: the ED time series by Chebyshev moments and the
  matrices built from site digits differ from the direct ones by 2e-15 or
  less.
- NRG engine (`nrgspectral`, `nrgsu2`): block Hamiltonian, carries and signs,
  truncation, discarded weights, density matrices, Lehmann weights of the
  three blocks and of the last shell, Wigner-Eckart coefficients, multiplet
  search.
- NRG spectra, thermodynamics and Josephson junctions: spin, orbital and pair
  spectra, Kubo and Curie parts, `structure_factor`, entropy, the current as
  dF/dphi, strings and pairing of the leads, the charge rotation, parity
  labels.
- Wilson chains (`wilsonchain`, `sharedbath`): flat and general band, zp
  levels, one-sided band, twists, open chains, `anderson_chain`, the even and
  odd channels of a shared bath.
- Head and tail (`nrgmps`, `nrgclustermps`): slices of the chain, join shares,
  flip images of the basis, `charge_scan`, the cache key of TASK.
- Impurity on a superconductor (`ysr`, `ysrtk`): tunneling vertices,
  shared-metal orbitals, surrogate bath, parity penalties, subgap scan,
  current formulas, coherence factors of the perturbative route.
- TASK: gauges, expansion, block Lanczos, residuals, variances, sum rule.
- Time evolution (`timedependent`, `tdz`, `pyitensor/tdvp`, `cbe`, `gse`,
  `tebd` and their C++ versions): signs, environments, split series and its
  phases, the density from a one-sided series, norm restoration, linear
  prediction, the orders of TDZ.
- KPM: recursion and doubling, window, kernels, bounded extrapolation, the
  prefactor of the non-Hermitian density, moments between sectors, axis of
  `get_dos`.
- Resolvents (`CVM`, `CVM_explicit`, ROOTN, EX, DDMRG): the three cases of the
  density, the mirror of ROOTN, warm starts, residual tests, the biorthogonal
  sum of EX.
- Ground and excited states: Lanczos and Davidson, environments, noise,
  penalties, state average, block-sparse sector sweeps, the send cache, warm
  starts, NH-DMRG and the biorthogonal pairs.
- MPS, MPO and operators: compression by density matrix and by sketch, batched
  overlaps, traces, Hadamard product, `mpssum`, exchange of states between
  backends, the canonical form, Jordan-Wigner strings, daggers, the site
  matrices of every model except those of 86 to 91.
- Infinite chains: transfer directions, bond fixed points, mixed gauge,
  environments, energy per site and per cell, strings of the two-point
  functions, subspace expansion, spectral source of an operator of even
  parity, Fourier transform of S(x,t).
- Kondo and ESR: second and third order kernels, thermal convolution, the
  leading-log flow, the two-time route, the driven rate from the golden rule,
  the homodyne signal, detailed balance, units, the Floquet blocks.
- Gaussian states and entanglement: Givens circuits, BdG signs, rotated
  Hamiltonians, reduced density matrices and their fermionic signs, entropies,
  central charge fit, two-particle matrix.
- Thermal states, METTS and small modules: Boltzmann weights from the lowest
  level, the anneal, collapse probabilities, mean field, fidelity, effective
  Hamiltonian, atomic d orbitals, IETS, Lindblad vectorization, penalties of
  the charge gap.
- Julia backend: density matrices, correlations, four-point functions, site
  sets, TEBD, KPM, NH-DMRG, DDMRG and VUMPS.
- Units: apart from finding 109 the thresholds read in the solvers are
  relative to the scale of H.
