# Audit, 2026-12-18b: three-lens hole hunt of the random sketch

This hunt ran on 2026-12-18 on commit `95492a59`, a clean tree, after
the plan `docs/sketch_plan.md` named three questions about the random
sketch (successive randomized compression, development document section
4.17): residuals formed with truncated arithmetic, the fixed seed of
every sketched call, and the dispatch of `compress_method="auto"`.
Three Opus hunters, one per lens, wrote and ran their repro scripts on a
frozen copy of `95492a59` with its compiled v3 extension on the
workstation d22, through its job queue. Every candidate was handed to a
reviewer briefed to refute it, and a candidate a reviewer turned up had
a second reviewer of its own. Refuted candidates are not reproduced
here; what they left is under "New leads".

This file is the evidence, not a task list. Each finding keeps its repro
and gains a **Status** line. The outputs below are the outputs that ran,
with the job lines of the queue left out.

## The three lenses

| Lens | Brief |
|---|---|
| `truncated-residuals` | residuals and certificates formed with MPS algebra truncated at `maxm`: the NH-DMRG certificate, measured 5 to 15 times low in the plan, and the same shape elsewhere |
| `sketch-seed` | seed 0 at every sketched call, recursions made of separate calls, the spread of a result over seeds, the KPM window edge |
| `auto-dispatch` | `compress_method="auto"`: the crossover of time and error at small size, the callers of `multiply_operators`, fermions and complex states, whether the setting reaches every session |

## Scope

Out of scope by construction: the vendored ITensor and TDVP folders, the
legacy quirks of `.claude/rules/cpp-backend.md`, the open
`docs/known_issue_*.md` items, everything recorded in an earlier
`docs/audit_*.md` record, `julia_live` and v2 (frozen, and not built in
the frozen copy). Every repro ran as

```bash
d22run --mem 3G --cpus 1 -- env MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH=<frozen 95492a59>/src python <script> [args]
```

with at most three such processes at once across the agents, and 6 GB
for the longer ones.

## Findings

### 1. The sweeps that solve a linear system on an MPS start from b = B|GS> and never open its bonds: on `Spinful_Fermionic_Chain` the end orbitals of `CVM_explicit`, `CVMimag` and `get_gr()` come back 0.8 of the peak off ED, with a converged certificate and no warning

`bug` &middot; severity **HIGH** &middot; CONFIRMED, NARROWED (two reviewers) &middot; lens `auto-dispatch` (a lead of its hunter)

**Status**: FIXED in 3d996ca0 on "python" and v3. A two-site start
takes a global subspace expansion of Krylov order 3 at cutoff 1e-8 when
a term of H reaches beyond its neighbour (max(site) - min(site) > 1) and
a bond of the start is below the full one: `resolvent_solve(expand=)`
after the truncating canonicalization of the start, v3
`resolvent_solve(..., skips)` from `resolvent_correlator`,
`linear_solve(expand=)` and v3 `apply_inverse_sweep`. NUMBERS CHANGE,
Hubbard chain at U = 2, `maxm=64`, end orbital k = 0, error relative to
the ED peak: `CVM_explicit` 0.54 (4 sites) and 0.785 (6 sites) to
1e-11 and 5e-10; `get_gr` 0.59 (4 sites) to 1e-11; `applyinverse` by
the sweep 0.76 and 1.24 to 4e-11; `CVMimag` 0.78 and silent to 0.10,
now with its own warning that the continuation is ill conditioned. On
a chain whose H skips a site the gate is open for the middle orbitals
too (the bond next to the fixed orbital is halved), which move at the
truncation level, toward ED (6 sites, k = 4, `CVM_explicit` 1.8e-10 to
1.3e-10). First-neighbour chains are bit for bit on "python" and within
the run-to-run spread on v3. A `get_gr` of a chain with next-nearest
hopping (5 sites, t2 = 0.3i) that missed its certificate next to a pole
now recovers, so the test that expected the warning reads the error
instead (270c0291). The cost at 8 sites is 1.7 times for
`CVM_explicit`, one expansion per cold solve
(`tests/test_audit_2026_12_18b_start.py`).

**Where**: `src/dmrgpy/pyitensor/resolvent.py::resolvent_solve` (the
truncating `y.position(1, cutoff=cutoff, maxdim=maxdim)` of the start)
and its v3 port in `Chain::resolvent_correlator`
(`src/dmrgpy/mpscpp3/chain_session.h:3983`), used by
`submode="CVM_explicit"`, `"CVMimag"` and `get_gr()` on DMRG;
`src/dmrgpy/pyitensor/implicit.py::linear_solve` and v3
`Chain::apply_inverse_sweep`, used by `applyinverse` with
`inverse_solver="sweep"`, the "python" default for an operator not proven
Hermitian.

These two-site sweeps start from the right-hand side b = B|GS> and add
no noise, no enrichment and no expansion of its bonds. A two-site update
sees a term of H only through the two sites it updates. When B puts a
particle in an orbital at an end of the chain, b has that orbital
occupied with certainty and its end bond has dimension 1. If every term
of H that moves this particle skips a site, no update ever opens that
bond. The sweeps stop after two sweeps at a fixed point in which the end
orbital stays occupied: <n_0> = 1.000000 in the solution, against 0.713
in the exact correction vector, with the bond dimensions of b. The
change between sweeps is about 1e-15 and nothing is truncated, so the
certificate reads converged and nothing warns.

On `Spinful_Fermionic_Chain` this holds for every H whose hopping
conserves spin, since up and down sit on interleaved spinless sites and
every hop skips the site of the other spin. The four end orbitals are
affected (k = 0, 1, 2L-2, 2L-1); the middle ones are right to 1e-10.
The cause is a term that skips a site together with a charge it
conserves, not spin and not quantum-number blocks (the default storage
has none): a spinless chain with only next-nearest-neighbour hopping is
0.18 of the peak off, and a spin chain with XY on (i, i+2) is 0.23 off.
A move to the neighbour removes the trap (a transverse field,
first-neighbour hopping, `Spinful_Fermionic_Chain_Native`). This is the
mechanism of finding 12 of the 2026-12-10 record (METTS) and of the
2026-12-13 fix of TDVP from a product start; the global subspace
expansion of that fix never reached these sweeps.

The numbers, against an independent Jordan-Wigner ED of the 6-site
Hubbard chain (t = 1, U = 2, half filling, unique ground state, gap
0.58) at `maxm=64`, which holds the whole space, delta = 0.3:

- `CVM_explicit` of (C0, Cdag0) is 0.83 of the peak off on
  `es=linspace(-1, 4, 11)`, on "python" and on v3, with a spurious peak
  of 0.355 at w = 1 where the exact value is 0.165. On a 4-point grid
  it is 0.37 off. It is 0.70 off at 4 sites, 0.44 at 8 sites
  (`maxm=128`), 0.16 at N = 7 and 3.3e-2 at N = 8.
- `CVMimag` is 0.85 off and `get_gr(i=0, j=0)` on DMRG 0.80 off, both
  silent. The docstring of `get_gr` promises a warning when a solve
  misses its certificate; here the certificate passes.
- `applyinverse` of z - H on b = Cdag_0|GS> is 1.24 off in <b|x> on the
  "python" default and on v3 with `inverse_solver="sweep"`; there it
  warns, with a residual of 1.6.
- Clean on the same chain: KPM against ED KPM (3.5e-4), `submode="CVM"`
  (5.9e-10), TASK (4e-12), the v3 default of `applyinverse` (BiCGSTAB,
  3.7e-11).

The tests pass because no test of `CVM_explicit`, `CVMimag`, the
resolvent or `inverse_solver="sweep"` uses `Spinful_Fermionic_Chain`
or a term that skips a site.

**Expected**: the correction vector of the anchor, or a warning naming
the trap.

Repro (the second reviewer's), the anchor and the reproduction:

```python
"""Review C5, probe 1: an independent anchor and the reproduction.
6-site Hubbard chain on Spinful_Fermionic_Chain (mode 2i up, 2i+1 down),
t=1, U=2 with U(n-1/2)(n-1/2), open ends, maxm 64 (the whole space).
Anchor: my own scipy.sparse Jordan-Wigner H on 12 modes, full Fock space,
its lowest levels with N and Sz, and -Im<b|(z-H)^-1|b>/pi, b = c_k^dag|gs>,
z = E0 + w + i delta, by a sparse solve. Then CVM_explicit (info=True) on
"python" and v3 for k = 0, 1, 4, 10, 11, and dmrgpy's own ED CVM as a cross
check of the convention."""
import sys, time, warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import fermionchain

L, U, DELTA = 6, 2.0, 0.3
NM = 2*L
ES = np.linspace(-1.0, 4.0, 11)

# --- my own Jordan-Wigner operators, mode 0 leftmost
a = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))   # lowers |1> -> |0>, basis (|0>,|1>)
Z = sp.csr_matrix(np.diag([1., -1.]))
I2 = sp.identity(2, format="csr")
def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kron(out, m, format="csr")
    return out
c = [kron_list([Z]*k + [a] + [I2]*(NM-k-1)) for k in range(NM)]
cd = [x.T.tocsr() for x in c]
n = [cd[k] @ c[k] for k in range(NM)]
Id = sp.identity(2**NM, format="csr")
H = sp.csr_matrix((2**NM, 2**NM))
for i in range(L-1):
    for s in (0, 1):
        p, q = 2*i+s, 2*(i+1)+s
        H = H - (cd[p] @ c[q] + cd[q] @ c[p])
for i in range(L):
    H = H + U*(n[2*i] - 0.5*Id) @ (n[2*i+1] - 0.5*Id)
vals, vecs = sla.eigsh(H, k=6, which="SA")
o = np.argsort(vals); vals, vecs = vals[o], vecs[:, o]
Ntot = sum(n); Szop = 0.5*sum(n[2*i] - n[2*i+1] for i in range(L))
print("my ED, lowest levels (E, <N>, <Sz>):")
for e, v in zip(vals, vecs.T):
    print("   %.10f  N=%.4f  Sz=%+.4f" % (e, v @ (Ntot @ v), v @ (Szop @ v)))
E0, gs = vals[0], vecs[:, 0]
print("gap to the next level %.4f" % (vals[1]-vals[0]))

def anchor(k, es=ES, delta=DELTA):
    b = cd[k] @ gs
    out = []
    for w in es:
        z = E0 + w + 1j*delta
        y = sla.spsolve((z*Id - H).tocsc(), b.astype(complex))
        out.append(-np.imag(np.vdot(b, y))/np.pi)
    return np.array(out)

def exact_y_n0(k, w, delta=DELTA):
    """<n_k> and <n_{k+2}> in the normalized exact correction vector"""
    b = cd[k] @ gs
    y = sla.spsolve(((E0 + w + 1j*delta)*Id - H).tocsc(), b.astype(complex))
    y = y/np.linalg.norm(y)
    return [np.real(np.vdot(y, n[m] @ y)) for m in (k, min(k+2, NM-1))]

ref = {k: anchor(k) for k in (0, 1, 4, 10, 11)}
for k in ref:
    print("anchor k=%2d: %s" % (k, np.round(ref[k], 5)))
print("exact y at w=1: <n_0>, <n_2> = %s (b has <n_0> = 1)" % np.round(exact_y_n0(0, 1.0), 4))
sys.stdout.flush()


def chain(version):
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    h = 0
    for i in range(L-1):
        for s in (0, 1):
            p, q = 2*i+s, 2*(i+1)+s
            h = h - (fc.Cdag[p]*fc.C[q] + fc.Cdag[q]*fc.C[p])
    for i in range(L):
        h = h + U*(fc.N[2*i]-0.5)*(fc.N[2*i+1]-0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 20
    return fc

# dmrgpy's own ED, as a check that its convention is the anchor's
fe = chain("python")
_, yed = fe.get_dynamical_correlator(mode="ED", name=(fe.C[0], fe.Cdag[0]), es=ES,
                                     delta=DELTA, submode="CVM")
print("dmrgpy ED CVM (C0,Cdag0) - anchor: max %.1e" % np.max(np.abs(np.real(yed) - ref[0])))
sys.stdout.flush()

for version in ("python", 3):
    fc = chain(version)
    t0 = time.time()
    e = fc.gs_energy()
    print("\n[%s] E0(DMRG) - E0(mine) = %.1e (%.1f s)" % (version, e - E0, time.time()-t0))
    for k in (0, 1, 4, 10, 11):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            t0 = time.time()
            _, y, rep = fc.get_dynamical_correlator(name=(fc.C[k], fc.Cdag[k]), es=ES,
                                                    delta=DELTA, submode="CVM_explicit",
                                                    info=True)
        y = np.real(np.asarray(y))
        err = np.max(np.abs(y - ref[k]))/np.max(np.abs(ref[k]))
        print("[%s] k=%2d CVM_explicit max|y-anchor|/peak %.2e (%.1f s) | converged all %s, "
              "max change %.1e, max estimated_error %.1e, sweeps %s | warnings %s"
              % (version, k, err, time.time()-t0, all(rep["converged"]),
                 max(rep["change"]), max(rep["estimated_error"]), sorted(set(rep["sweeps"])),
                 [str(q.message)[:90] for q in w] or "none"))
        if k == 0:
            print("        y      %s\n        anchor %s" % (np.round(y, 4), np.round(ref[k], 4)))
        sys.stdout.flush()
```

Observed:

```
my ED, lowest levels (E, <N>, <Sz>):
   -7.5463137944  N=6.0000  Sz=+0.0000
   -6.9677333801  N=6.0000  Sz=+0.9861
   -6.9677333801  N=6.0000  Sz=-0.5119
   -6.9677333801  N=6.0000  Sz=-0.4742
   -6.9377307696  N=6.3147  Sz=+0.1741
   -6.9377307696  N=6.9731  Sz=+0.0209
gap to the next level 0.5786
anchor k= 0: [0.01166 0.02179 0.05576 0.22791 0.16519 0.2137  0.10347 0.07025 0.03417
 0.01796 0.0099 ]
anchor k= 1: [0.01166 0.02179 0.05576 0.22791 0.16519 0.2137  0.10347 0.07025 0.03417
 0.01796 0.0099 ]
anchor k= 4: [0.00996 0.01813 0.0449  0.17858 0.12615 0.1775  0.17709 0.08147 0.03427
 0.02782 0.02075]
anchor k=10: [0.01166 0.02179 0.05576 0.22791 0.16519 0.2137  0.10347 0.07025 0.03417
 0.01796 0.0099 ]
anchor k=11: [0.01166 0.02179 0.05576 0.22791 0.16519 0.2137  0.10347 0.07025 0.03417
 0.01796 0.0099 ]
exact y at w=1: <n_0>, <n_2> = [0.7134 0.6429] (b has <n_0> = 1)
dmrgpy ED CVM (C0,Cdag0) - anchor: max 2.4e-14

[python] E0(DMRG) - E0(mine) = -2.8e-14 (0.3 s)
[python] k= 0 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 5.3e-15, max estimated_error 2.4e-59, sweeps [2] | warnings none
        y      [0.0107 0.0189 0.0415 0.1437 0.3554 0.1269 0.1143 0.0563 0.0329 0.0185
 0.0095]
        anchor [0.0117 0.0218 0.0558 0.2279 0.1652 0.2137 0.1035 0.0702 0.0342 0.018
 0.0099]
[python] k= 1 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 5.0e-15, max estimated_error 2.4e-14, sweeps [2] | warnings none
[python] k= 4 CVM_explicit max|y-anchor|/peak 1.54e-10 (1.4 s) | converged all True, max change 5.8e-11, max estimated_error 1.6e-10, sweeps [2] | warnings none
[python] k=10 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 1.2e-14, max estimated_error 5.7e-16, sweeps [2] | warnings none
[python] k=11 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 2.0e-14, max estimated_error 0.0e+00, sweeps [2] | warnings none

[3] E0(DMRG) - E0(mine) = 5.3e-15 (0.4 s)
[3] k= 0 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 4.2e-15, max estimated_error 5.8e-13, sweeps [2] | warnings none
        y      [0.0107 0.0189 0.0415 0.1437 0.3554 0.1269 0.1143 0.0563 0.0329 0.0185
 0.0095]
        anchor [0.0117 0.0218 0.0558 0.2279 0.1652 0.2137 0.1035 0.0702 0.0342 0.018
 0.0099]
[3] k= 1 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 1.1e-14, max estimated_error 6.6e-13, sweeps [2] | warnings none
[3] k= 4 CVM_explicit max|y-anchor|/peak 4.22e-10 (1.5 s) | converged all True, max change 1.6e-11, max estimated_error 1.6e-10, sweeps [2] | warnings none
[3] k=10 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.6 s) | converged all True, max change 8.6e-15, max estimated_error 6.2e-13, sweeps [2] | warnings none
[3] k=11 CVM_explicit max|y-anchor|/peak 8.34e-01 (0.7 s) | converged all True, max change 4.7e-15, max estimated_error 8.3e-13, sweeps [2] | warnings none
```

The mechanism, the starts and the spinless chains:

```python
"""Review C5, probe 2 ("python" only): the mechanism and the fix.
A. 6-site Hubbard (Spinful_Fermionic_Chain), b = Cdag_k|gs> applied exactly,
   resolvent_solve forced to 30 sweeps: G per sweep, <n_k> of y, the bond
   dimensions of b and y, the residual ||(z-H)y-b||/||b|| and the discarded
   weight. Then starts: b (cold), GSE(b) through resolvent_solve (its
   truncating canonicalization), GSE(b) fed to the same sweeps without it,
   b + 1e-2 random (3 seeds), b + 1e-6 random; at k=0 (edge) and k=4.
   Then the residual at a truncated bond dimension where nothing is
   trapped (k=4, maxdim 4, 8, 16).
B. spinless chain of 8 sites: t2-only hopping + V n_i n_{i+1} (N_even and
   N_odd separately conserved, the only move of the edge electron skips a
   site), t1+t2+V, and t1+V; b = Cdag_0|gs>, the public CVM_explicit and
   the bond dimensions of b and of the solved y.
Anchors: my own scipy.sparse Jordan-Wigner Hamiltonians."""
import sys, time, warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import fermionchain
from dmrgpy.pyitensor.resolvent import resolvent_solve, SWEEP_FRACTION
from dmrgpy.pyitensor.implicit import _residual, _fresh_copy, _galerkin_sweep
from dmrgpy.pyitensor.mpsalgebra import applyMPO, inner, sum as msum
from dmrgpy.pyitensor.resolvent import local_tolerance

a1 = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
Z = sp.csr_matrix(np.diag([1., -1.]))
I2 = sp.identity(2, format="csr")


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kron(out, m, format="csr")
    return out


class Model:
    """terms: ("hop", p, q, t): -t (c_p^dag c_q + h.c.); ("nnh", p, q, V):
    V (n_p - 1/2)(n_q - 1/2); ("nn", p, q, V): V n_p n_q; ("mu", p, m): m n_p"""
    def __init__(self, nm, terms, spinful=False):
        self.nm, self.terms = nm, terms
        c = [kron_list([Z]*k + [a1] + [I2]*(nm-k-1)) for k in range(nm)]
        cd = [x.T.tocsr() for x in c]
        n = [cd[k] @ c[k] for k in range(nm)]
        Id = sp.identity(2**nm, format="csr")
        H = sp.csr_matrix((2**nm, 2**nm))
        for t in terms:
            if t[0] == "hop": H = H - t[3]*(cd[t[1]] @ c[t[2]] + cd[t[2]] @ c[t[1]])
            elif t[0] == "nnh": H = H + t[3]*(n[t[1]] - 0.5*Id) @ (n[t[2]] - 0.5*Id)
            elif t[0] == "nn": H = H + t[3]*(n[t[1]] @ n[t[2]])
            elif t[0] == "mu": H = H + t[2]*n[t[1]]
        vals, vecs = sla.eigsh(H, k=3, which="SA")
        o = np.argsort(vals)
        self.E0, self.gs, self.gap = vals[o[0]], vecs[:, o[0]], vals[o[1]] - vals[o[0]]
        self.H, self.Id, self.cd, self.n = H, Id, cd, n

    def G(self, k, w, delta):
        b = self.cd[k] @ self.gs
        y = sla.spsolve(((self.E0 + w + 1j*delta)*self.Id - self.H).tocsc(), b.astype(complex))
        return np.vdot(b, y)

    def chain(self, version="python", cls=fermionchain.Fermionic_Chain, maxm=64):
        fc = cls(self.nm//2, itensor_version=version) if cls is fermionchain.Spinful_Fermionic_Chain \
            else cls(self.nm, itensor_version=version)
        h = 0
        for t in self.terms:
            if t[0] == "hop": h = h - t[3]*(fc.Cdag[t[1]]*fc.C[t[2]] + fc.Cdag[t[2]]*fc.C[t[1]])
            elif t[0] == "nnh": h = h + t[3]*(fc.N[t[1]]-0.5)*(fc.N[t[2]]-0.5)
            elif t[0] == "nn": h = h + t[3]*fc.N[t[1]]*fc.N[t[2]]
            elif t[0] == "mu": h = h + t[2]*fc.N[t[1]]
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = maxm, 20
        return fc, h


def dims(s, m):
    return [int(np.shape(x)[2]) for x in s.mps_site_arrays(m)[:-1]]


def setup(fc, h, k):
    s = fc._session
    e0 = fc.gs_energy()
    wf = fc.get_gs().cpp_handle
    H = s._mpo(h.to_terms())
    b = applyMPO(s._mpo(fc.Cdag[k].to_terms()), wf, cutoff=0.0, maxdim=10**9, method="exact")
    b.noPrime("Site")
    return s, e0, H, b


def sweeps_from(y0, H, b, z, maxdim, cutoff, nsweeps, tol=1e-2, min_sweeps=2):
    """resolvent_solve's loop on a start y0 whose centre is on site 1,
    without its truncating canonicalization of the start"""
    y = _fresh_copy(y0)
    assert y.center == 1
    prev, G, k = None, None, 0
    stats = dict(solves=0, matvecs=0, at_cap=0, discarded=0.0)
    for k in range(nsweeps):
        stats["discarded"] = 0.0
        _galerkin_sweep(y, b, H, z, -1.0, 1.0, 0.0, cutoff, maxdim,
                        local_tolerance(tol, True), 30, 2000, stats=stats, hermitian=True)
        G = complex(inner(b, y))
        if prev is not None and k + 1 >= min_sweeps and \
                abs(G.imag - prev)/max(abs(G.imag), 1e-300) <= SWEEP_FRACTION*tol:
            break
        prev = G.imag
    return y, G, k + 1, stats


# ------------------------------------------------------------------ A
L, U, DELTA, W = 6, 2.0, 0.3, 1.0
terms = [("hop", 2*i+s, 2*(i+1)+s, 1.0) for i in range(L-1) for s in (0, 1)]
terms += [("nnh", 2*i, 2*i+1, U) for i in range(L)]
hub = Model(2*L, terms)
print("A. Hubbard L=6 U=2: my E0 %.10f, gap %.4f" % (hub.E0, hub.gap))
fc, h = hub.chain(cls=fermionchain.Spinful_Fermionic_Chain)
for k in (0, 4):
    s, e0, H, b = setup(fc, h, k)
    print("\n k=%d: E0(DMRG)-E0(mine) %.1e; bond dims of b %s" % (k, e0 - hub.E0, dims(s, b)))
    z = e0 + W + 1j*DELTA
    Gex = hub.G(k, W, DELTA)
    nb = float(np.sqrt(abs(inner(b, b))))
    A = s._mpo((h*(-1.0) + z).to_terms())
    Nk = s._mpo(fc.N[k].to_terms())
    t0 = time.time()
    y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 30, 1e-2, True, min_sweeps=30)
    print("  cold start, 30 sweeps forced: Im G per sweep %s ... (%.1f s)"
          % (np.round([g.imag for g in rec["G_sweeps"][:4]], 8), time.time()-t0))
    print("  G rel err %.2e | <n_k>_y %.6f | bond dims of y %s | residual/|b| %.3e | 100*discarded %.1e"
          % (abs(rec["G"] - Gex)/abs(Gex), (inner(y, Nk, y)/inner(y, y)).real, dims(s, y),
             _residual(A, y, b)/nb, 100*rec["discarded"][-1]))
    # starts
    gse = s.global_subspace_expand(H, b, 3, 1e-8, 0)
    print("  GSE(b, order 3, cutoff 1e-8) bond dims %s, centre %s, <gse|b>/|b|^2-1 %.1e"
          % (dims(s, gse), gse.center, abs(inner(gse, b)/nb**2 - 1)))
    runs = []
    t0 = time.time(); y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 10, 1e-2, True)
    runs.append(("cold b (as CVM_explicit)", rec["G"], rec["sweeps"], sum(rec["matvecs"]), time.time()-t0, y))
    t0 = time.time(); y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 10, 1e-2, True, y0=gse)
    runs.append(("y0=GSE(b) via resolvent_solve", rec["G"], rec["sweeps"], sum(rec["matvecs"]), time.time()-t0, y))
    t0 = time.time(); y, G, nsw, st = sweeps_from(gse, H, b, z, 64, fc.cutoff, 10)
    runs.append(("GSE(b), no truncating start", G, nsw, st["matvecs"], time.time()-t0 + 0.0, y))
    for seed in (0, 1, 2):
        for eps in ((1e-2, 1e-6) if seed == 0 else (1e-2,)):
            np.random.seed(seed)
            r = s.random_mps()
            y0 = msum(b, r*(eps*nb/float(np.sqrt(abs(inner(r, r))))), cutoff=0.0, maxdim=None)
            t0 = time.time(); y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 10, 1e-2, True, y0=y0)
            runs.append(("b + %.0e random, seed %d" % (eps, seed), rec["G"], rec["sweeps"],
                         sum(rec["matvecs"]), time.time()-t0, y))
    for label, G, nsw, mv, sec, y in runs:
        print("  %-32s G rel err %.2e | sweeps %2d | H_eff products %6d | %.2f s | residual/|b| %.1e"
              % (label, abs(G - Gex)/abs(Gex), nsw, mv, sec, _residual(A, y, b)/nb))
    sys.stdout.flush()
    if k == 4:
        print("  truncated, nothing trapped (k=4):")
        for md in (4, 8, 16):
            y, rec = resolvent_solve(H, b, b, z, md, fc.cutoff, 10, 1e-2, True)
            print("   maxdim %2d: G rel err %.2e | residual/|b| %.2e | 100*discarded %.1e | converged %s"
                  % (md, abs(rec["G"] - Gex)/abs(Gex), _residual(A, y, b)/nb,
                     100*rec["discarded"][-1], rec["change"] is not None and rec["change"] <= 1e-3))
sys.stdout.flush()

# ------------------------------------------------------------------ B
print("\nB. spinless, 8 sites, b = Cdag_0|gs>, delta 0.3, public CVM_explicit vs my anchor")
ES = np.linspace(-1.0, 4.0, 11)
specs = {
    "t2 only + V":   [("hop", i, i+2, 1.0) for i in range(6)] + [("nn", i, i+1, 0.7) for i in range(7)]
                     + [("mu", i, -0.2) for i in range(8)],
    "t1 + t2 + V":   [("hop", i, i+1, 0.5) for i in range(7)] + [("hop", i, i+2, 1.0) for i in range(6)]
                     + [("nn", i, i+1, 0.7) for i in range(7)] + [("mu", i, -0.2) for i in range(8)],
    "t1 + V":        [("hop", i, i+1, 1.0) for i in range(7)] + [("nn", i, i+1, 0.7) for i in range(7)]
                     + [("mu", i, -0.2) for i in range(8)],
}
for label, tt in specs.items():
    m = Model(8, tt)
    ref = np.array([-np.imag(m.G(0, w, 0.3))/np.pi for w in ES])
    fc, h = m.chain()
    s, e0, H, b = setup(fc, h, 0)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        _, y, rep = fc.get_dynamical_correlator(name=(fc.C[0], fc.Cdag[0]), es=ES, delta=0.3,
                                                submode="CVM_explicit", info=True)
    yv, rec = resolvent_solve(H, b, b, e0 + 1.0 + 0.3j, 64, fc.cutoff, 10, 1e-2, True)
    print(" %-12s gap %.3f E0 diff %.1e | max|y-anchor|/peak %.2e | converged %s | warnings %d"
          % (label, m.gap, e0 - m.E0, np.max(np.abs(np.real(y) - ref))/np.max(np.abs(ref)),
             all(rep["converged"]), len(wl)))
    print("    bond dims b %s | y at w=1 %s" % (dims(s, b), dims(s, yv)))
    sys.stdout.flush()
```

```
A. Hubbard L=6 U=2: my E0 -7.5463137944, gap 0.5786

 k=0: E0(DMRG)-E0(mine) 8.9e-15; bond dims of b [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
  cold start, 30 sweeps forced: Im G per sweep [-1.11645043 -1.11645043 -1.11645043 -1.11645043] ... (0.4 s)
  G rel err 1.24e+00 | <n_k>_y 1.000000 | bond dims of y [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2] | residual/|b| 1.640e+00 | 100*discarded 1.3e-60
  GSE(b, order 3, cutoff 1e-8) bond dims [5, 10, 16, 30, 42, 56, 32, 16, 8, 4, 2], centre 1, <gse|b>/|b|^2-1 4.4e-16
  cold b (as CVM_explicit)         G rel err 1.24e+00 | sweeps  2 | H_eff products    186 | 0.05 s | residual/|b| 1.6e+00
  y0=GSE(b) via resolvent_solve    G rel err 1.24e+00 | sweeps  2 | H_eff products    186 | 0.05 s | residual/|b| 1.6e+00
  GSE(b), no truncating start      G rel err 1.33e-11 | sweeps  2 | H_eff products    294 | 0.10 s | residual/|b| 1.2e-05
  b + 1e-02 random, seed 0         G rel err 8.09e-11 | sweeps  2 | H_eff products    474 | 0.16 s | residual/|b| 1.2e-05
  b + 1e-06 random, seed 0         G rel err 1.24e+00 | sweeps  2 | H_eff products    314 | 0.06 s | residual/|b| 1.6e+00
  b + 1e-02 random, seed 1         G rel err 2.77e-11 | sweeps  2 | H_eff products    464 | 0.17 s | residual/|b| 1.2e-05
  b + 1e-02 random, seed 2         G rel err 1.94e-11 | sweeps  2 | H_eff products    474 | 0.16 s | residual/|b| 1.2e-05

 k=4: E0(DMRG)-E0(mine) 8.9e-15; bond dims of b [2, 4, 8, 16, 32, 64, 32, 16, 8, 4, 2]
  cold start, 30 sweeps forced: Im G per sweep [-0.39632344 -0.39632344 -0.39632344 -0.39632344] ... (1.0 s)
  G rel err 1.56e-12 | <n_k>_y 0.651173 | bond dims of y [2, 4, 8, 16, 28, 38, 32, 16, 8, 4, 2] | residual/|b| 1.214e-05 | 100*discarded 8.0e-11
  GSE(b, order 3, cutoff 1e-8) bond dims [6, 12, 24, 45, 64, 64, 32, 16, 8, 4, 2], centre 1, <gse|b>/|b|^2-1 0.0e+00
  cold b (as CVM_explicit)         G rel err 7.09e-12 | sweeps  2 | H_eff products    304 | 0.10 s | residual/|b| 1.2e-05
  y0=GSE(b) via resolvent_solve    G rel err 1.46e-11 | sweeps  2 | H_eff products    304 | 0.10 s | residual/|b| 1.2e-05
  GSE(b), no truncating start      G rel err 1.22e-11 | sweeps  2 | H_eff products    384 | 0.13 s | residual/|b| 1.2e-05
  b + 1e-02 random, seed 0         G rel err 1.60e-11 | sweeps  2 | H_eff products    424 | 0.16 s | residual/|b| 1.2e-05
  b + 1e-06 random, seed 0         G rel err 3.26e-12 | sweeps  2 | H_eff products    514 | 0.16 s | residual/|b| 1.2e-05
  b + 1e-02 random, seed 1         G rel err 2.51e-11 | sweeps  2 | H_eff products    424 | 0.16 s | residual/|b| 1.2e-05
  b + 1e-02 random, seed 2         G rel err 1.17e-11 | sweeps  2 | H_eff products    424 | 0.15 s | residual/|b| 1.2e-05
  truncated, nothing trapped (k=4):
   maxdim  4: G rel err 9.01e-01 | residual/|b| 2.06e+00 | 100*discarded 6.2e+00 | converged True
   maxdim  8: G rel err 1.36e-01 | residual/|b| 8.59e-01 | 100*discarded 3.2e+00 | converged True
   maxdim 16: G rel err 5.66e-03 | residual/|b| 1.61e-01 | 100*discarded 6.9e-02 | converged True

B. spinless, 8 sites, b = Cdag_0|gs>, delta 0.3, public CVM_explicit vs my anchor
 t2 only + V  gap 0.261 E0 diff 3.6e-15 | max|y-anchor|/peak 1.78e-01 | converged True | warnings 0
    bond dims b [1, 2, 4, 8, 8, 4, 2] | y at w=1 [1, 2, 4, 8, 8, 4, 2]
 t1 + t2 + V  gap 0.021 E0 diff 1.1e-10 | max|y-anchor|/peak 2.79e-07 | converged True | warnings 0
    bond dims b [1, 2, 4, 8, 8, 4, 2] | y at w=1 [2, 4, 8, 16, 8, 4, 2]
 t1 + V       gap 0.175 E0 diff 1.2e-14 | max|y-anchor|/peak 5.17e-11 | converged True | warnings 0
    bond dims b [1, 2, 4, 8, 8, 4, 2] | y at w=1 [2, 4, 8, 10, 8, 4, 2]
```

The other routes and model variants (the run stopped at the Native
class, which has no `N`; that row was rerun in `p4_more.py`; the row at
`mu=-0.9` has a degenerate N = 7 ground state and was dropped by the
reviewer):

```python
"""Review C5, probe 3: how wide. Same 6-site Hubbard and my own anchor.
(1) other submodes on v3 at the edge orbital k=0 and the middle k=4:
    KPM (default), CVM (cg), TD (default TDVP), TD with TDVP_GSE, TDZ,
    CVMimag; and get_gr(i=0) on DMRG (particle minus hole resolvent).
(2) applyinverse with b = Cdag_0|gs>: v3 default and "sweep", "python"
    default, for A = z - H and A = H - E0 + 1.
(3) CVM_explicit at k=0 (and k=4) on variants: off half filling, a
    transverse field Bx (mixes up and down on a site), 4 and 8 sites,
    Spinful_Fermionic_Chain_Native, and a spin chain whose Sz_even and
    Sz_odd are separately conserved (XY on i,i+2, ZZ on i,i+1)."""
import sys, time, warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import fermionchain, spinchain

a1 = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
Z = sp.csr_matrix(np.diag([1., -1.]))
I2 = sp.identity(2, format="csr")


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kron(out, m, format="csr")
    return out


class Model:
    def __init__(self, nm, terms):
        self.nm, self.terms = nm, terms
        c = [kron_list([Z]*k + [a1] + [I2]*(nm-k-1)) for k in range(nm)]
        cd = [x.T.tocsr() for x in c]
        n = [cd[k] @ c[k] for k in range(nm)]
        Id = sp.identity(2**nm, format="csr")
        H = sp.csr_matrix((2**nm, 2**nm))
        for t in terms:
            if t[0] == "hop": H = H - t[3]*(cd[t[1]] @ c[t[2]] + cd[t[2]] @ c[t[1]])
            elif t[0] == "nnh": H = H + t[3]*(n[t[1]] - 0.5*Id) @ (n[t[2]] - 0.5*Id)
            elif t[0] == "mu": H = H + t[2]*n[t[1]]
        vals, vecs = sla.eigsh(H, k=3, which="SA")
        o = np.argsort(vals)
        self.E0, self.gs, self.gap = vals[o[0]], vecs[:, o[0]], vals[o[1]] - vals[o[0]]
        self.N = np.real(np.vdot(self.gs, sum(n) @ self.gs))
        self.H, self.Id, self.c, self.cd = H, Id, c, cd

    def R(self, b, z):
        y = sla.spsolve((z*self.Id - self.H).tocsc(), b.astype(complex))
        return np.vdot(b, y)

    def particle(self, k, es, delta):
        b = self.cd[k] @ self.gs
        return np.array([-np.imag(self.R(b, self.E0 + w + 1j*delta))/np.pi for w in es])

    def gr(self, k, es, delta):
        bp, bh = self.cd[k] @ self.gs, self.c[k] @ self.gs
        return np.array([self.R(bp, self.E0 + w + 1j*delta) - self.R(bh, self.E0 - w - 1j*delta)
                         for w in es])

    def chain(self, version=3, cls=fermionchain.Spinful_Fermionic_Chain, maxm=64):
        fc = cls(self.nm//2, itensor_version=version)
        h = 0
        for t in self.terms:
            if t[0] == "hop": h = h - t[3]*(fc.Cdag[t[1]]*fc.C[t[2]] + fc.Cdag[t[2]]*fc.C[t[1]])
            elif t[0] == "nnh": h = h + t[3]*(fc.N[t[1]]-0.5)*(fc.N[t[2]]-0.5)
            elif t[0] == "mu": h = h + t[2]*fc.N[t[1]]
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = maxm, 20
        return fc, h


def hubbard(L, U=2.0, mu=0.0, bx=0.0):
    tt = [("hop", 2*i+s, 2*(i+1)+s, 1.0) for i in range(L-1) for s in (0, 1)]
    tt += [("nnh", 2*i, 2*i+1, U) for i in range(L)]
    tt += [("mu", k, mu) for k in range(2*L) if mu != 0.0]
    tt += [("hop", 2*i, 2*i+1, -0.5*bx) for i in range(L) if bx != 0.0]
    return tt


def err(y, ref):
    return np.max(np.abs(np.real(np.asarray(y)) - ref))/np.max(np.abs(ref))


def wlist(wl):
    return [str(q.message)[:110] for q in wl] or "none"


ES = np.linspace(-1.0, 4.0, 11)
D = 0.3
hub = Model(12, hubbard(6))
ref = {k: hub.particle(k, ES, D) for k in (0, 4)}

# (1)
print("(1) v3, 6-site Hubbard, other routes; error = max|y-anchor|/peak")
for sub, extra in (("KPM", {}), ("CVM", {}), ("TD", {}), ("TD", {"tevol_method": "TDVP_GSE"}),
                   ("TDZ", {}), ("CVMimag", {})):
    line = []
    for k in (0, 4):
        fc, h = hub.chain()
        for key, v in extra.items(): setattr(fc, key, v)
        fc.gs_energy()
        t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            try:
                out = fc.get_dynamical_correlator(name=(fc.C[k], fc.Cdag[k]), es=ES, delta=D,
                                                  submode=sub)
                line.append("k=%d %.2e (%.0f s, %d warnings)" % (k, err(out[1], ref[k]),
                                                                time.time()-t0, len(wl)))
            except Exception as e:
                line.append("k=%d raises %s: %s" % (k, type(e).__name__, str(e)[:80]))
    print("  %-8s %-26s %s" % (sub, extra or "", " | ".join(line)))
    sys.stdout.flush()
fc, h = hub.chain()
fc.gs_energy()
g_ref = hub.gr(0, ES, D)
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    _, G = fc.get_gr(i=0, j=0, es=ES, delta=D)
print("  get_gr(i=0,j=0) DMRG: max|G-anchor|/max|anchor| %.2e | warnings %s"
      % (np.max(np.abs(G - g_ref))/np.max(np.abs(g_ref)), wlist(wl)))
sys.stdout.flush()

# (2)
print("\n(2) applyinverse, b = Cdag_0|gs>, <b|x> against the anchor")
b_ex = hub.cd[0] @ hub.gs
for version, solver in ((3, None), (3, "sweep"), ("python", None), ("python", "bicgstab")):
    fc, h = hub.chain(version=version)
    e0 = fc.gs_energy()
    gs = fc.get_gs()
    b = fc.Cdag[0]*gs
    for label, A, zref in (("z-H, z=E0+1+0.3i", h*(-1.0) + (e0 + 1.0 + 0.3j), hub.E0 + 1.0 + 0.3j),
                           ("H-E0+1 (Hermitian)", h - (e0 - 1.0), hub.E0 - 1.0)):
        fc.inverse_solver = solver
        if label.startswith("z"):
            gex = hub.R(b_ex, zref)
        else:
            gex = -hub.R(b_ex, zref)   # <b|(H - E0 + 1)^-1|b> = -<b|(E0 - 1 - H)^-1|b>
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            x = fc.applyinverse(A, b, delta=1e-8)
        g = b.dot(x)
        print("  %-6s inverse_solver=%-8s %-20s rel err %.2e | warnings %s"
              % (version, solver, label, abs(g - gex)/abs(gex), wlist(wl)))
        sys.stdout.flush()

# (3)
print("\n(3) CVM_explicit at the edge orbital (k=0) and k=4, v3 unless noted")
cases = [("Hubbard 6, mu=-0.9 (off half filling)", Model(12, hubbard(6, mu=-0.9)), {}),
         ("Hubbard 6, Bx=0.3 (mixes up, down)", Model(12, hubbard(6, bx=0.3)), {}),
         ("Hubbard 4", Model(8, hubbard(4)), {}),
         ("Hubbard 8, maxm 128", Model(16, hubbard(8)), {"maxm": 128}),
         ("Hubbard 6, Native class", hub, {"cls": fermionchain.Spinful_Fermionic_Chain_Native})]
for label, m, kw in cases:
    line = []
    for k in (0, 4):
        r = m.particle(k, ES, D)
        fc, h = m.chain(**kw)
        e0 = fc.gs_energy()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            _, y, rep = fc.get_dynamical_correlator(name=(fc.C[k], fc.Cdag[k]), es=ES, delta=D,
                                                    submode="CVM_explicit", info=True)
        line.append("k=%d %.2e (converged %s, %d warnings)" % (k, err(y, r), all(rep["converged"]),
                                                               len(wl)))
    print("  %-38s <N>=%.3f E0 diff %.1e | %s" % (label, m.N, e0 - m.E0, " | ".join(line)))
    sys.stdout.flush()
# spin analog, anchor: dmrgpy ED CVM
n = 8
line = []
for k in (0, 4):
    res = {}
    for mode in ("ED", "DMRG"):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
        h = sum(sc.Sx[i]*sc.Sx[i+2] + sc.Sy[i]*sc.Sy[i+2] for i in range(n-2))
        h = h + sum(0.7*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) + sum(0.1*sc.Sz[i] for i in range(n))
        sc.set_hamiltonian(h)
        sc.maxm, sc.nsweeps = 64, 20
        Sm, Spl = sc.Sx[k] - 1j*sc.Sy[k], sc.Sx[k] + 1j*sc.Sy[k]
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            res[mode] = np.real(np.asarray(sc.get_dynamical_correlator(
                mode=mode, name=(Sm, Spl), es=ES, delta=D,
                submode=("CVM" if mode == "ED" else "CVM_explicit"))[1]))
    line.append("k=%d %.2e (%d warnings)" % (k, err(res["DMRG"], res["ED"]), len(wl)))
print("  %-38s %s" % ("spin chain 8, XY on (i,i+2), ZZ on (i,i+1)", " | ".join(line)))
```

```
(1) v3, 6-site Hubbard, other routes; error = max|y-anchor|/peak
  KPM                                 k=0 7.67e-01 (0 s, 0 warnings) | k=4 7.47e-01 (0 s, 0 warnings)
CVM in E =  -1.0  iterations =  34  residual =  1.8912806707015497e-06
CVM in E =  -0.5  iterations =  42  residual =  1.8459737656020642e-06
CVM in E =  0.0  iterations =  53  residual =  2.0612022798106446e-06
CVM in E =  0.5  iterations =  72  residual =  1.610924959385175e-06
CVM in E =  1.0  iterations =  91  residual =  1.5354967234555636e-06
CVM in E =  1.5  iterations =  116  residual =  1.6686145788231106e-06
CVM in E =  2.0  iterations =  135  residual =  1.9562231198231116e-06
CVM in E =  2.5  iterations =  139  residual =  1.8876869318051642e-06
CVM in E =  3.0  iterations =  142  residual =  2.1127514211026204e-06
CVM in E =  3.5  iterations =  134  residual =  1.8595563154254754e-06
CVM in E =  4.0  iterations =  131  residual =  1.9568800189395455e-06
CVM in E =  -1.0  iterations =  38  residual =  1.7749498393653346e-06
CVM in E =  -0.5  iterations =  47  residual =  1.444155975560619e-06
CVM in E =  0.0  iterations =  59  residual =  1.1896348432584665e-06
CVM in E =  0.5  iterations =  78  residual =  1.5961759088691627e-06
CVM in E =  1.0  iterations =  98  residual =  1.567047470087399e-06
CVM in E =  1.5  iterations =  127  residual =  1.8324456762360657e-06
CVM in E =  2.0  iterations =  150  residual =  1.4123037914822911e-06
CVM in E =  2.5  iterations =  172  residual =  1.8782616748363323e-06
CVM in E =  3.0  iterations =  169  residual =  1.7436561483808371e-06
CVM in E =  3.5  iterations =  168  residual =  1.8803219379579598e-06
CVM in E =  4.0  iterations =  161  residual =  1.9674049018161818e-06
  CVM                                 k=0 5.89e-10 (10 s, 0 warnings) | k=4 3.25e-08 (11 s, 0 warnings)
  TD                                  k=0 8.35e-01 (7 s, 0 warnings) | k=4 3.64e-04 (11 s, 0 warnings)
  TD       {'tevol_method': 'TDVP_GSE'} k=0 2.00e-04 (10 s, 0 warnings) | k=4 3.64e-04 (12 s, 0 warnings)
  TDZ                                 k=0 8.42e-01 (7 s, 0 warnings) | k=4 3.33e-03 (11 s, 0 warnings)
  CVMimag                             k=0 8.53e-01 (1 s, 0 warnings) | k=4 1.24e-01 (4 s, 1 warnings)
  get_gr(i=0,j=0) DMRG: max|G-anchor|/max|anchor| 7.99e-01 | warnings none

(2) applyinverse, b = Cdag_0|gs>, <b|x> against the anchor
  3      inverse_solver=None     z-H, z=E0+1+0.3i     rel err 3.70e-11 | warnings ['applyinverse (BiCGSTAB): the relative residual ||A x - wf||/||wf|| is 1.2e-05, above 10 times the requested 1.']
  3      inverse_solver=None     H-E0+1 (Hermitian)   rel err 1.36e-12 | warnings ['applyinverse (BiCGSTAB): the relative residual ||A x - wf||/||wf|| is 7.7e-06, above 10 times the requested 1.']
  3      inverse_solver=sweep    z-H, z=E0+1+0.3i     rel err 1.24e+00 | warnings ["applyinverse (inverse_solver='sweep'): the relative residual is 1.6e+00 after 2 sweeps, above the requested 1."]
  3      inverse_solver=sweep    H-E0+1 (Hermitian)   rel err 2.78e-02 | warnings ["applyinverse (inverse_solver='sweep'): the relative residual is 2.0e-01 after 2 sweeps, above the requested 1."]
  python inverse_solver=None     z-H, z=E0+1+0.3i     rel err 1.24e+00 | warnings ["applyinverse (inverse_solver='sweep'): the relative residual is 1.6e+00 after 2 sweeps, above the requested 1."]
  python inverse_solver=None     H-E0+1 (Hermitian)   rel err 1.79e-13 | warnings ['applyinverse (BiCGSTAB): the relative residual ||A x - wf||/||wf|| is 7.7e-06, above 10 times the requested 1.']
  python inverse_solver=bicgstab z-H, z=E0+1+0.3i     rel err 2.95e-09 | warnings ['applyinverse (BiCGSTAB): the relative residual ||A x - wf||/||wf|| is 1.2e-05, above 10 times the requested 1.']
  python inverse_solver=bicgstab H-E0+1 (Hermitian)   rel err 1.25e-11 | warnings ['applyinverse (BiCGSTAB): the relative residual ||A x - wf||/||wf|| is 7.7e-06, above 10 times the requested 1.']

(3) CVM_explicit at the edge orbital (k=0) and k=4, v3 unless noted
  Hubbard 6, mu=-0.9 (off half filling)  <N>=7.000 E0 diff 4.3e-14 | k=0 1.37e+00 (converged True, 0 warnings) | k=4 1.37e-01 (converged True, 0 warnings)
  Hubbard 6, Bx=0.3 (mixes up, down)     <N>=6.000 E0 diff -1.7e-14 | k=0 4.39e-10 (converged True, 0 warnings) | k=4 9.71e-11 (converged True, 0 warnings)
  Hubbard 4                              <N>=4.000 E0 diff 1.3e-14 | k=0 7.02e-01 (converged True, 0 warnings) | k=4 2.29e-12 (converged True, 0 warnings)
  Hubbard 8, maxm 128                    <N>=8.000 E0 diff 3.2e-10 | k=0 4.37e-01 (converged True, 0 warnings) | k=4 8.28e-04 (converged True, 0 warnings)
Traceback (most recent call last):
  File "/l/ladovj1/agents/sketchhunt/runs/review_c5/p3_width.py", line 158, in <module>
    fc, h = m.chain(**kw)
            ^^^^^^^^^^^^^
  File "/l/ladovj1/agents/sketchhunt/runs/review_c5/p3_width.py", line 65, in chain
    elif t[0] == "nnh": h = h + t[3]*(fc.N[t[1]]-0.5)*(fc.N[t[2]]-0.5)
                                      ^^^^
AttributeError: 'Spinful_Fermionic_Chain_Native' object has no attribute 'N'
```

The first reviewer's certificate of `CVM_explicit` on the same chain,
part (a) of its `r9_final.py` (parts (b) and (c) serve findings
3 and 7):

```python
"""Final checks. (a) the certificate of CVM_explicit on the trapped edge
orbital of the 6-site Hubbard chain, and the same chain on native spinful
sites; (b) C2: kpmmaxm scan on the charged autocorrelator, fresh against
stale session flag, which warnings each run gives; (c) C4: the two
products of one Taylor step (H2 = H*H, H3 = H*H2) on v3 at 20 sites"""
import sys, time, warnings
import numpy as np
from dmrgpy import fermionchain, spinchain

which = [a for a in sys.argv[1:] if a] or ["a", "b", "c"]

if "a" in which:
    def hub(version, native=False):
        n = 6
        if native:
            fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=version)
            h = 0
            for i in range(n-1):
                t = fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
                h = h - (t + t.get_dagger())
            for i in range(n):
                h = h + 2.0*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5)
            ops = (fc.Cup[0], fc.Cdagup[0])
        else:
            fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
            h = 0
            for i in range(n-1):
                for s in (0, 1):
                    a, b = 2*i+s, 2*(i+1)+s
                    h = h - (fc.Cdag[a]*fc.C[b] + fc.Cdag[b]*fc.C[a])
            for i in range(n):
                h = h + 2.0*(fc.N[2*i]-0.5)*(fc.N[2*i+1]-0.5)
            ops = (fc.C[0], fc.Cdag[0])
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = 64, 12
        return fc, ops

    es = np.array([-2.0, -0.5, 0.5, 2.0])
    for native in (False, True):
        ref, ops = hub("python", native)
        _, ed = ref.get_dynamical_correlator(mode="ED", name=ops, es=es, delta=0.3, submode="CVM")
        ed = np.asarray(ed)
        for version in ("python", 3):
            fc, ops = hub(version, native)
            fc.gs_energy()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                _, y, rep = fc.get_dynamical_correlator(name=ops, es=es, delta=0.3,
                                                        submode="CVM_explicit", info=True)
            y = np.asarray(y)
            keys = {k: rep[k] for k in ("converged", "estimated_error", "change", "sweeps")
                    if k in rep}
            print("Hubbard 6 sites %-7s edge orbital %-6s max|y-ED|/max|ED| %.1e | warnings %s"
                  % ("native" if native else "interleaved", version,
                     np.max(np.abs(y-ed))/np.max(np.abs(ed)), [str(q.message)[:80] for q in w] or "none"))
            print("     certificate:", keys)
            if not native and version == "python":
                print("     info keys:", sorted(rep.keys()))
            sys.stdout.flush()

if "b" in which:
    print("C2: t-V chain 10 sites, Nf=5, charged autocorrelator (C4, Cdag4), python")
    ES = np.linspace(-2.0, 8.0, 401)

    def tv(kpmmaxm):
        m = 10
        fc = fermionchain.Fermionic_Chain(m, itensor_version="python")
        hh = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]) for i in range(m-1))
        hh = hh + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(m-1)) + 0.13*fc.N[0]
        fc.set_hamiltonian(hh)
        fc.maxm, fc.nsweeps, fc.kpmmaxm = 40, 10, kpmmaxm
        fc.set_conserved_sector(Nf=5)
        return fc

    ref = tv(40)
    _, ed = ref.get_dynamical_correlator(mode="ED", name=(ref.C[4], ref.Cdag[4]), es=ES,
                                         delta=0.15, submode="KPM")
    ed = np.asarray(ed); peak = np.max(np.abs(ed))
    for kpmmaxm in (5, 6, 7, 8, 10, 12, 16):
        line = []
        for stale in (False, True):
            fc = tv(kpmmaxm)
            fc.gs_energy()
            if stale:
                fc.kpm_energy_truncate = True
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    fc.get_dynamical_correlator(name=(fc.N[3], fc.N[3]), es=ES, delta=0.15, submode="KPM")
                fc.kpm_energy_truncate = False
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                _, y = fc.get_dynamical_correlator(name=(fc.C[4], fc.Cdag[4]), es=ES, delta=0.15,
                                                   submode="KPM")
            kinds = []
            for q in wl:
                s = str(q.message)
                kinds.append("doubling" if "direct and the doubled" in s else
                             "first-moments" if "first two moments" in s else s[:60])
            line.append("%s: err %.1e warns %s" % ("stale" if stale else "fresh",
                        np.max(np.abs(np.asarray(y)-ed))/peak, kinds or "none"))
        print("  kpmmaxm=%2d | %s" % (kpmmaxm, " | ".join(line)))
        sys.stdout.flush()

if "c" in which:
    print("C4: v3, 20 sites, Hop = toMPO(H - e0), the two products of evoloperator")
    n = 20
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    sc.set_hamiltonian(h)
    Hop = sc.toMPO(h + 8.6)
    for m in ("deterministic", "sketch"):
        sc.compress_method = m
        t2, t3 = [], []
        for _ in range(9):
            t0 = time.perf_counter(); H2 = Hop*Hop; t2.append(time.perf_counter()-t0)
            t0 = time.perf_counter(); H3 = Hop*H2; t3.append(time.perf_counter()-t0)
        print("  %-13s H*H %.4f s, H*H2 %.4f s (median of 9)" % (m, np.median(t2), np.median(t3)))
```

```
Hubbard 6 sites interleaved edge orbital python max|y-ED|/max|ED| 3.7e-01 | warnings none
     certificate: {'converged': [True, True, True, True], 'estimated_error': [2.700782485605487e-59, 4.52009263038088e-58, 1.4941532264215358e-58, 3.5647329536638603e-59], 'change': [6.820341176241139e-16, 8.197693202578142e-16, 1.3525157554388478e-15, 1.545552133592718e-16], 'sweeps': [2, 2, 2, 2]}
     info keys: ['backend', 'change', 'converged', 'cvm_maxm', 'discarded', 'estimated_error', 'matvecs', 'omega', 'seconds', 'solves', 'solves_at_cap', 'solves_per_frequency', 'sweeps', 'symmetry', 'tol', 'weight']
Hubbard 6 sites interleaved edge orbital 3      max|y-ED|/max|ED| 3.7e-01 | warnings none
     certificate: {'converged': [True, True, True, True], 'estimated_error': [3.552713678800501e-13, 5.440092820663267e-13, 6.994405055138486e-13, 4.3298697960381105e-13], 'change': [1.4777405881754877e-15, 2.5764178636512283e-15, 2.8279874886288135e-15, 2.3183282004104012e-15], 'sweeps': [2, 2, 2, 2]}
Hubbard 6 sites native  edge orbital python max|y-ED|/max|ED| 4.4e-11 | warnings none
     certificate: {'converged': [True, True, True, True], 'estimated_error': [9.900141428178697e-11, 1.9867347473996434e-10, 1.6396877870676078e-10, 1.4970344942904417e-29], 'change': [1.5343153296076254e-14, 5.186736855852305e-13, 2.9036256335223122e-11, 5.122988791999138e-16], 'sweeps': [2, 2, 2, 2]}
Hubbard 6 sites native  edge orbital 3      max|y-ED|/max|ED| 3.4e-11 | warnings none
     certificate: {'converged': [True, True, True, True], 'estimated_error': [9.919842725025774e-11, 1.9901857939430556e-10, 1.641908831118144e-10, 1.6653345369377348e-13], 'change': [6.794825031150994e-15, 4.726459582124604e-13, 1.475955426555038e-11, 2.3907281033445482e-15], 'sweeps': [2, 2, 2, 2]}
C2: t-V chain 10 sites, Nf=5, charged autocorrelator (C4, Cdag4), python
  kpmmaxm= 5 | fresh: err 4.6e-01 warns ['doubling'] | stale: err 5.6e-01 warns none
  kpmmaxm= 6 | fresh: err 3.1e-01 warns ['doubling'] | stale: err 3.4e-01 warns none
  kpmmaxm= 7 | fresh: err 1.6e-01 warns ['doubling'] | stale: err 1.9e-01 warns none
  kpmmaxm= 8 | fresh: err 2.6e-02 warns ['doubling'] | stale: err 2.7e-02 warns none
  kpmmaxm=10 | fresh: err 8.2e-03 warns ['doubling'] | stale: err 1.0e-02 warns none
  kpmmaxm=12 | fresh: err 1.8e-03 warns ['doubling'] | stale: err 2.1e-03 warns none
  kpmmaxm=16 | fresh: err 2.0e-05 warns none | stale: err 2.0e-05 warns none
C4: v3, 20 sites, Hop = toMPO(H - e0), the two products of evoloperator
  deterministic H*H 0.0059 s, H*H2 0.0186 s (median of 9)
  sketch        H*H 0.0020 s, H*H2 0.0045 s (median of 9)
```

**Reviewer (CONFIRMED, NARROWED)**: the hunter's lead was a dropped
`inverse_nsweeps`; the first reviewer struck that (the keyword is
consumed, and with the stall test removed 40 sweeps stay at 0.384) and
found `CVM_explicit`. The second reviewer, with its own ED, struck
"cannot create the quantum-number blocks that b lacks" (the cause is a
term that skips a site acting on a closed end bond), "0.37 of the peak"
as the size (it holds on one 4-point grid), "names no remedy" as a
defect, and "b plus a random part of 1e-2" as the fix (1e-6 stays
trapped: its weight is at the cutoff and is stripped). The ground state
is unique and converged to 3e-14, 30 forced sweeps change nothing, and
the same sweeps from a random MPS converge to 1e-11. The reach widened
to `CVMimag` and `get_gr()`, and to `TD` and `TDZ`, which are finding
2.

**Suggested fix**: the global subspace expansion of the start that the
codebase already uses (`GSE_ORDER=3`, cutoff 1e-8), gated by
`_skips_a_site(h)` and `_below_full_bonds(b)` as in
`_evolve_with_start_expansion`, so that first-neighbour chains keep
their numbers bit for bit. The first reviewer of this finding said the
middle orbitals keep theirs too; the reviewer of finding 2 measured
the gate open for the middle orbital as well, so on an H that skips a
site they move at the truncation level. On "python" it gives
1.3e-11 instead of 1.24 at 6 sites (294 products of H_eff against 186),
and at 8 sites 2.0e-5, the truncation error of the middle orbital, in
2.7 s against 2.6 s; the expansion itself takes 0.11 s. The expansion
must not pass through the truncating canonicalization of the start:
`resolvent_solve`'s `position(1, cutoff, maxdim)` strips the new
directions (an expanded start passed through it stays 1.24 off), and so
does v3 at `chain_session.h:3983`. `linear_solve`'s `position(1)` is a
no-op on an expanded state, and v3's `apply_inverse_sweep`
canonicalizes with Cutoff -1. The reviewers advise against a residual
certificate (no threshold separates the trap, 0.19 to 1.6, from correct
truncated solves, 0.16 and 0.36, and `.claude/rules/dynamics.md` forbids
a stop on the residual) and against naming BiCGSTAB in the warning
(development document section 4.14 records it diverging under
truncation). Not measured: the v3 ports, `julia_live`,
`cvm_solver="variational"`.

The fix, measured at 8 sites with the gate predicates:

```python
"""Review C5, probe 2 ("python" only): the mechanism and the fix.
A. 6-site Hubbard (Spinful_Fermionic_Chain), b = Cdag_k|gs> applied exactly,
   resolvent_solve forced to 30 sweeps: G per sweep, <n_k> of y, the bond
   dimensions of b and y, the residual ||(z-H)y-b||/||b|| and the discarded
   weight. Then starts: b (cold), GSE(b) through resolvent_solve (its
   truncating canonicalization), GSE(b) fed to the same sweeps without it,
   b + 1e-2 random (3 seeds), b + 1e-6 random; at k=0 (edge) and k=4.
   Then the residual at a truncated bond dimension where nothing is
   trapped (k=4, maxdim 4, 8, 16).
B. spinless chain of 8 sites: t2-only hopping + V n_i n_{i+1} (N_even and
   N_odd separately conserved, the only move of the edge electron skips a
   site), t1+t2+V, and t1+V; b = Cdag_0|gs>, the public CVM_explicit and
   the bond dimensions of b and of the solved y.
Anchors: my own scipy.sparse Jordan-Wigner Hamiltonians."""
import sys, time, warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import fermionchain
from dmrgpy.pyitensor.resolvent import resolvent_solve, SWEEP_FRACTION
from dmrgpy.pyitensor.implicit import _residual, _fresh_copy, _galerkin_sweep
from dmrgpy.pyitensor.mpsalgebra import applyMPO, inner, sum as msum
from dmrgpy.pyitensor.resolvent import local_tolerance

a1 = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
Z = sp.csr_matrix(np.diag([1., -1.]))
I2 = sp.identity(2, format="csr")


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kron(out, m, format="csr")
    return out


class Model:
    """terms: ("hop", p, q, t): -t (c_p^dag c_q + h.c.); ("nnh", p, q, V):
    V (n_p - 1/2)(n_q - 1/2); ("nn", p, q, V): V n_p n_q; ("mu", p, m): m n_p"""
    def __init__(self, nm, terms, spinful=False):
        self.nm, self.terms = nm, terms
        c = [kron_list([Z]*k + [a1] + [I2]*(nm-k-1)) for k in range(nm)]
        cd = [x.T.tocsr() for x in c]
        n = [cd[k] @ c[k] for k in range(nm)]
        Id = sp.identity(2**nm, format="csr")
        H = sp.csr_matrix((2**nm, 2**nm))
        for t in terms:
            if t[0] == "hop": H = H - t[3]*(cd[t[1]] @ c[t[2]] + cd[t[2]] @ c[t[1]])
            elif t[0] == "nnh": H = H + t[3]*(n[t[1]] - 0.5*Id) @ (n[t[2]] - 0.5*Id)
            elif t[0] == "nn": H = H + t[3]*(n[t[1]] @ n[t[2]])
            elif t[0] == "mu": H = H + t[2]*n[t[1]]
        vals, vecs = sla.eigsh(H, k=3, which="SA")
        o = np.argsort(vals)
        self.E0, self.gs, self.gap = vals[o[0]], vecs[:, o[0]], vals[o[1]] - vals[o[0]]
        self.H, self.Id, self.cd, self.n = H, Id, cd, n

    def G(self, k, w, delta):
        b = self.cd[k] @ self.gs
        y = sla.spsolve(((self.E0 + w + 1j*delta)*self.Id - self.H).tocsc(), b.astype(complex))
        return np.vdot(b, y)

    def chain(self, version="python", cls=fermionchain.Fermionic_Chain, maxm=64):
        fc = cls(self.nm//2, itensor_version=version) if cls is fermionchain.Spinful_Fermionic_Chain \
            else cls(self.nm, itensor_version=version)
        h = 0
        for t in self.terms:
            if t[0] == "hop": h = h - t[3]*(fc.Cdag[t[1]]*fc.C[t[2]] + fc.Cdag[t[2]]*fc.C[t[1]])
            elif t[0] == "nnh": h = h + t[3]*(fc.N[t[1]]-0.5)*(fc.N[t[2]]-0.5)
            elif t[0] == "nn": h = h + t[3]*fc.N[t[1]]*fc.N[t[2]]
            elif t[0] == "mu": h = h + t[2]*fc.N[t[1]]
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = maxm, 20
        return fc, h


def dims(s, m):
    return [int(np.shape(x)[2]) for x in s.mps_site_arrays(m)[:-1]]


def setup(fc, h, k):
    s = fc._session
    e0 = fc.gs_energy()
    wf = fc.get_gs().cpp_handle
    H = s._mpo(h.to_terms())
    b = applyMPO(s._mpo(fc.Cdag[k].to_terms()), wf, cutoff=0.0, maxdim=10**9, method="exact")
    b.noPrime("Site")
    return s, e0, H, b


def sweeps_from(y0, H, b, z, maxdim, cutoff, nsweeps, tol=1e-2, min_sweeps=2):
    """resolvent_solve's loop on a start y0 whose centre is on site 1,
    without its truncating canonicalization of the start"""
    y = _fresh_copy(y0)
    assert y.center == 1
    prev, G, k = None, None, 0
    stats = dict(solves=0, matvecs=0, at_cap=0, discarded=0.0)
    for k in range(nsweeps):
        stats["discarded"] = 0.0
        _galerkin_sweep(y, b, H, z, -1.0, 1.0, 0.0, cutoff, maxdim,
                        local_tolerance(tol, True), 30, 2000, stats=stats, hermitian=True)
        G = complex(inner(b, y))
        if prev is not None and k + 1 >= min_sweeps and \
                abs(G.imag - prev)/max(abs(G.imag), 1e-300) <= SWEEP_FRACTION*tol:
            break
        prev = G.imag
    return y, G, k + 1, stats


```

```python
"""Review C5, probe 5 ("python"): the fix where the bond dimension limits.
8-site Hubbard (U=2, half filling), maxm 64 (full needs 256), one frequency
w=1, delta 0.3; starts: cold b (as CVM_explicit), GSE(b) without the
truncating canonicalization, b + 1e-2 random (2 seeds); at k=0 and k=4,
against my own anchor; and the gate predicates of the 2026-12-13 fix."""
exec(open("p5_head.py").read())
from dmrgpy import timedependent as td
L, U, DELTA, W = 8, 2.0, 0.3, 1.0
terms = [("hop", 2*i+s, 2*(i+1)+s, 1.0) for i in range(L-1) for s in (0, 1)]
terms += [("nnh", 2*i, 2*i+1, U) for i in range(L)]
hub = Model(2*L, terms)
fc, h = hub.chain(cls=fermionchain.Spinful_Fermionic_Chain)
t0 = time.time(); e0 = fc.gs_energy()
print("8-site Hubbard: E0(DMRG)-E0(mine) %.1e (%.0f s); _skips_a_site(h) %s"
      % (e0 - hub.E0, time.time()-t0, td._skips_a_site(h)))
for k in (0, 4):
    s, e0, H, b = setup(fc, h, k)
    print(" k=%d: _below_full_bonds(b) %s, bond dims of b %s" % (k, td._below_full_bonds(fc, b), dims(s, b)))
    z = e0 + W + 1j*DELTA
    Gex = hub.G(k, W, DELTA)
    nb = float(np.sqrt(abs(inner(b, b))))
    runs = []
    t0 = time.time(); y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 10, 1e-2, True)
    runs.append(("cold b (as CVM_explicit)", rec["G"], rec["sweeps"], sum(rec["matvecs"]), time.time()-t0,
                 100*rec["discarded"][-1]))
    t0 = time.time()
    gse = s.global_subspace_expand(H, b, 3, 1e-8, 0)
    tg = time.time()-t0
    y, G, nsw, st = sweeps_from(gse, H, b, z, 64, fc.cutoff, 10)
    runs.append(("GSE(b) start (GSE %.2f s)" % tg, G, nsw, st["matvecs"], time.time()-t0, 100*st["discarded"]))
    for seed in (0, 1):
        np.random.seed(seed)
        r = s.random_mps()
        y0 = msum(b, r*(1e-2*nb/float(np.sqrt(abs(inner(r, r))))), cutoff=0.0, maxdim=None)
        t0 = time.time(); y, rec = resolvent_solve(H, b, b, z, 64, fc.cutoff, 10, 1e-2, True, y0=y0)
        runs.append(("b + 1e-2 random, seed %d" % seed, rec["G"], rec["sweeps"], sum(rec["matvecs"]),
                     time.time()-t0, 100*rec["discarded"][-1]))
    for label, G, nsw, mv, sec, est in runs:
        print("  %-30s G rel err %.2e | sweeps %2d | H_eff products %6d | %.1f s | 100*discarded %.1e"
              % (label, abs(G - Gex)/abs(Gex), nsw, mv, sec, est))
    sys.stdout.flush()
```

```
8-site Hubbard: E0(DMRG)-E0(mine) 1.0e-06 (1 s); _skips_a_site(h) True
 k=0: _below_full_bonds(b) True, bond dims of b [1, 2, 4, 8, 16, 32, 64, 64, 64, 64, 32, 16, 8, 4, 2]
  cold b (as CVM_explicit)       G rel err 6.96e-01 | sweeps  2 | H_eff products    690 | 1.2 s | 100*discarded 1.1e-05
  GSE(b) start (GSE 0.11 s)      G rel err 2.01e-05 | sweeps  2 | H_eff products   1400 | 2.7 s | 100*discarded 8.9e-05
  b + 1e-2 random, seed 0        G rel err 2.01e-05 | sweeps  2 | H_eff products   1660 | 3.6 s | 100*discarded 8.9e-05
  b + 1e-2 random, seed 1        G rel err 2.01e-05 | sweeps  2 | H_eff products   1650 | 3.7 s | 100*discarded 8.9e-05
 k=4: _below_full_bonds(b) False, bond dims of b [2, 4, 8, 16, 32, 64, 64, 64, 64, 64, 32, 16, 8, 4, 2]
  cold b (as CVM_explicit)       G rel err 1.71e-05 | sweeps  2 | H_eff products   1300 | 2.6 s | 100*discarded 7.3e-05
  GSE(b) start (GSE 0.12 s)      G rel err 1.70e-05 | sweeps  2 | H_eff products   1430 | 2.8 s | 100*discarded 7.3e-05
  b + 1e-2 random, seed 0        G rel err 1.70e-05 | sweeps  2 | H_eff products   1560 | 3.3 s | 100*discarded 7.3e-05
  b + 1e-2 random, seed 1        G rel err 1.70e-05 | sweeps  2 | H_eff products   1580 | 3.3 s | 100*discarded 7.3e-05
```

### 2. `submode="TD"` and `"TDZ"` evolve b = B|GS> by TDVP without the expansion of the start: on `Spinful_Fermionic_Chain` the end orbitals come back 0.82 of the peak off ED, silently, and `evolve_and_measure` with `tevol_method="TDVP_CBE"` stays frozen

`bug` &middot; severity **HIGH** &middot; CONFIRMED, NARROWED &middot; found by the second reviewer of finding 1

**Status**: FIXED on "python", PARTIAL on v3, in 3d996ca0. The same
gated expansion runs before each of the first two steps inside the
sessions' `quench_tdvp`, `quench_tdvp_cbe` and
`evolve_and_measure_tdvp_cbe` (on "python" after `_strip_bond_padding`,
with the environments dropped), and in TDZ with its own counter.
NUMBERS CHANGE, 6-site Hubbard chain, k = 0: TD 0.785 to 1.7e-7
("python") and 3.1e-7 (v3), with `"AUTO"` the same; TD with
`"TDVP_CBE"` to 1.1e-6 and 4.2e-6; TDZ 0.790 to 2.6e-5 on both;
`evolve_and_measure` with `"TDVP_CBE"` on "python" 0.198 to 5.2e-8.
The middle orbital moves toward ED at 1e-7 and below. Left open on v3:
`Chain::global_subspace_expand` truncates with two `position()` sweeps
when an expanded bond passes `maxm`, and their SVD replaces the
zero-weight Krylov directions by an arbitrary completion, so at 8 sites
and `maxm=64` v3 TD of the end orbital keeps its old value (0.1806
against 0.1734), with no warning; v3 TDZ, the CBE start and the v3 fix
of 2026-12-13 likely share that limit (not measured). TD costs 1.25
times at 8 sites on "python"
(`tests/test_audit_2026_12_18b_start.py`). v3 FIXED later on 2026-12-18:
`gse_add_basis` caps each enlarged bond at `maxm` inside the sweep, as
`pyitensor/gse.py` does, and the two truncating `position()` sweeps are
gone. NUMBERS CHANGE, v3, end orbital: 8 sites at
`maxm=64`, y[5] of TD 0.1806 to 0.173454, TDZ 0.173333, TD with
`"TDVP_CBE"` 0.173472, against 0.173367 (`CVM_explicit`) and 0.173453
("python" TD); 6 sites at `maxm=32`, TD 2.2e-2 to 2.2e-4 and TDZ 1.8e-2
to 2.4e-2 (0.84 in one start) to 2.7e-3 of the peak off ED, the
"python" values; the v3 start fix of 2026-12-13 had the same limit:
`evolve_and_measure` of <n_0(t)> from Cdag_0|GS> on 8 sites with
`"TDVP"` and `"TDVP_CBE"` stayed at its start (0.201 off ED) and is
3.7e-6 and 3.4e-6 off now. A `TDVP_GSE` quench of a 10-site XXZ chain
at `maxm` 8, 16 and 64 does not move at the printed digits
(`test_v3_tdz_end_orbital_with_the_expansion_at_maxm`,
and the TD case in the full suite; both fail on the code before).

**Where**: `src/dmrgpy/timedependent.py::evolution_dmrg_DC`, which calls
the session's `quench_tdvp` directly (the default `tevol_method="TDVP"`,
and `"AUTO"` after its TEBD refusal) and `quench_tdvp_cbe` for
`"TDVP_CBE"`; `src/dmrgpy/tdz.py::_advance_complex_time_step`, which
calls `tdvp_step`/`tdvp_cbe_step` and expands only under `"TDVP_GSE"`;
`src/dmrgpy/pyitensor/chain.py::quench_tdvp_cbe` and
`evolve_and_measure_tdvp_cbe`, which call `_strip_bond_padding` at entry.

This is the trap of finding 1 in real time. The fix of
2026-12-13 for TDVP from a closed start
(`_evolve_with_start_expansion`, gated by `_skips_a_site(h)` and
`_below_full_bonds(b)`) reached only `evolve_and_measure_dmrg`, and
`tests/test_audit_2026_12_13_tdvpstart.py` pins only that route. The
rule of a term that skips a site is in `.claude/rules/thermal.md`, not
in `dynamics.md`, the rule file of `timedependent.py` and `tdz.py`.

The trap appears when b is an eigenstate of the occupation n_k of an
outermost orbital of a charge and every term of H that changes n_k
skips a site. On `Spinful_Fermionic_Chain` these are the first and the
last orbital of each spin, k = 0, 1, 2L-2 and 2L-1. On a chain whose
only moves skip a site, these are the end sites of both sublattices.
The particle then never leaves: <n_0(t)> = 1.000000 at every one of
200 steps, where the exact values are 0.9156, 0.5747 and 0.8565 at
t = 1, 5 and 19.9, and the bond dimensions of the evolved state stay
those of b.

On the 6-site Hubbard chain (t = 1, U = 2, half filling, unique ground
state, gap 0.58), with the pair (C_k, Cdag_k), delta = 0.3 and the TD
defaults (dt = 0.1, nt = 200, prediction on), against TD's own
frequency stage applied to the exact C(t) on 101 frequencies in
[-1, 4]:

- TD is 0.823 of the peak off at k = 0, with the same digits on
  "python" and on v3 (0.392 against 0.178 at w = 0.9), and the same
  0.823 at k = 1, 10 and 11. The middle orbital k = 4 is right to 4e-9.
  The raw C(t) is 0.77 off.
- TDZ is 0.828 off at k = 0 against its own stage with `predict=False`,
  on both backends, and 4.3e-5 at k = 4.
- `tevol_method="TDVP_CBE"` and `"AUTO"` give the same 0.823;
  `"TDVP_GSE"` is right (7e-8 on "python", 4.5e-7 on v3).
- Public `evolve_and_measure(tevol_method="TDVP_CBE")` from b is 0.47
  off in <n_0(t)>, frozen: the strip at the entry of the CBE routes
  removes the zero-weight directions the expansion adds (bonds of b
  [1, 2, 4, 8, ...], of the expanded state [5, 10, 16, 30, 42, 56, ...],
  stripped again to [1, 2, 4, 8, ...]). This is the open lead of the
  2026-12-13 record, "TDVP_CBE stays frozen after the expansion", on
  "python".
- Nothing warns on any route.

The reach, TD on "python" against TD's stage on the exact C(t): 8-site
Hubbard chain at the default `maxm=64`, 0.79 at the end and 1.2e-4 in
the middle; 6 sites at N = 7 (Bz = 0.2) and at N = 8, 0.19; a spinless
8-site chain with next-nearest hopping only plus V n_i n_i+1 and a
staggered potential, 0.39 at k = 0 and 0.83 at k = 1; a spin-1/2 chain
of 8 with XY on (i, i+2) and ZZ on (i, i+1), 0.24 for (S-_0, S+_0).
Clean: `Spinful_Fermionic_Chain_Native` (6e-8), KPM, the default
submode (7e-4 against ED KPM at k = 0 and k = 4), and the two-time
primitive of the Kondo route, `dmrgtwotime._tdvp_trajectory`, from
S_x|GS> or S_z|GS> (7e-9), since a spin operator acts within one
orbital and fixes no single-mode charge.

**Expected**: the exact C(t), or a warning.

Repro, the anchor and the reproduction (`head.py` holds the reviewer's
Jordan-Wigner ED, mode 0 leftmost, and the anchors):

```python
"""Shared head of the TD review probes: my own Jordan-Wigner ED of a
spinful chain on 2L modes (mode 2i up, 2i+1 down, mode 0 leftmost), the
exact time correlator of the TD route, and helpers."""
import sys, time, warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import fermionchain, timedependent

a1 = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))
Zm = sp.csr_matrix(np.diag([1., -1.]))
I2 = sp.identity(2, format="csr")


def kron_list(ms):
    out = ms[0]
    for m in ms[1:]:
        out = sp.kron(out, m, format="csr")
    return out


class Exact:
    """terms: ("hop", p, q, t) -> -t(c+_p c_q + h.c.); ("nnh", p, q, U)
    -> U(n_p-1/2)(n_q-1/2); ("nn", p, q, V) -> V n_p n_q;
    ("mu", p, m) -> m n_p."""
    def __init__(self, nm, terms):
        self.nm, self.terms = nm, terms
        c = [kron_list([Zm]*k + [a1] + [I2]*(nm-k-1)) for k in range(nm)]
        cd = [x.T.tocsr() for x in c]
        n = [cd[k] @ c[k] for k in range(nm)]
        Id = sp.identity(2**nm, format="csr")
        H = sp.csr_matrix((2**nm, 2**nm))
        for t in terms:
            if t[0] == "hop": H = H - t[3]*(cd[t[1]] @ c[t[2]] + cd[t[2]] @ c[t[1]])
            elif t[0] == "nnh": H = H + t[3]*(n[t[1]] - 0.5*Id) @ (n[t[2]] - 0.5*Id)
            elif t[0] == "nn": H = H + t[3]*(n[t[1]] @ n[t[2]])
            elif t[0] == "mu": H = H + t[2]*n[t[1]]
        vals, vecs = sla.eigsh(H.tocsc(), k=4, which="SA", tol=1e-14)
        o = np.argsort(vals)
        self.E0, self.gs = vals[o[0]], vecs[:, o[0]]
        self.gap = vals[o[1]] - vals[o[0]]
        self.H, self.c, self.cd, self.n = H, c, cd, n
        self.Nop = sum(n)
        self.Ngs = float(self.gs @ (self.Nop @ self.gs))
        self.pop = np.array([bin(i).count("1") for i in range(2**nm)])

    def spectral(self, b):
        """Lehmann data of b in the sector of fixed N it lives in:
        D_n = E_n - E0, amplitudes <n|b>, sector eigenvectors, indices."""
        nb = self.pop[np.argmax(np.abs(b))]
        idx = np.where(self.pop == nb)[0]
        assert np.linalg.norm(b[self.pop != nb]) < 1e-12
        Hs = self.H[idx][:, idx].toarray()
        w, V = np.linalg.eigh(Hs)
        amps = V.T @ b[idx]
        return w - self.E0, amps, V, idx

    def ct(self, b, ts):
        """conj(<b|e^{-i(H-E0)t}|b>) = sum_n M_n e^{+i D_n t}: what
        timedependent.evolution_DC returns for the pair (O1,O2) with
        b = O1^dagger|GS> = O2|GS> (here O1 = C_k, O2 = Cdag_k)."""
        D, amps, _, _ = self.spectral(b)
        M = np.abs(amps)**2
        return np.exp(1j*np.outer(ts, D)) @ M

    def lorentz(self, b, es, delta):
        D, amps, _, _ = self.spectral(b)
        M = np.abs(amps)**2
        return np.array([np.sum(M*delta/np.pi/((w-D)**2+delta**2)) for w in es])

    def occupation(self, b, m, ts):
        """<b(t)|n_m|b(t)>/<b|b>, b(t) = e^{-iHt} b, exactly."""
        D, amps, V, idx = self.spectral(b)
        nd = self.n[m].diagonal()[idx]
        out = []
        for t in ts:
            v = V @ (np.exp(-1j*D*t)*amps)
            out.append(np.real(np.vdot(v, nd*v)))
        return np.array(out)/np.real(np.vdot(b, b))


def td_of_exact(ex, b, es, delta, dt=0.1, damping_periods=6):
    """TD's own frequency stage applied to the exact C(t): what
    submode="TD" returns at its defaults if its time evolution is exact."""
    nt = int(damping_periods/delta/dt)
    ts = dt*np.arange(nt)
    cs = ex.ct(b, ts)
    lp_order = min(20, max(4, nt//10))
    _, y = timedependent._fourier_transform_correlator(ts, cs, dt, es=es,
            delta=delta, predict=True, lp_order=lp_order, lp_extend_factor=10,
            lp_fit_start_fraction=0.5, lp_max_pole_radius=1.0)
    return np.real(y)


def hubbard(L, U=2.0, mu=0.0, bz=0.0):
    tt = [("hop", 2*i+s, 2*(i+1)+s, 1.0) for i in range(L-1) for s in (0, 1)]
    tt += [("nnh", 2*i, 2*i+1, U) for i in range(L)]
    if mu != 0.0: tt += [("mu", k, mu) for k in range(2*L)]
    if bz != 0.0:
        tt += [("mu", 2*i, -0.5*bz) for i in range(L)]
        tt += [("mu", 2*i+1, 0.5*bz) for i in range(L)]
    return tt


def dmrgpy_h(fc, terms):
    h = 0
    for t in terms:
        if t[0] == "hop": h = h - t[3]*(fc.Cdag[t[1]]*fc.C[t[2]] + fc.Cdag[t[2]]*fc.C[t[1]])
        elif t[0] == "nnh": h = h + t[3]*(fc.N[t[1]]-0.5)*(fc.N[t[2]]-0.5)
        elif t[0] == "nn": h = h + t[3]*fc.N[t[1]]*fc.N[t[2]]
        elif t[0] == "mu": h = h + t[2]*fc.N[t[1]]
    return h


def spinful(L, terms, version, maxm=64, nsweeps=20):
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    h = dmrgpy_h(fc, terms)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = maxm, nsweeps
    return fc, h


def rel(y, ref):
    return np.max(np.abs(np.real(np.asarray(y)) - ref))/np.max(np.abs(ref))


def bond_dims(fc, handle):
    arrs = fc._session.mps_site_arrays(handle)
    return [int(np.shape(a)[2]) for a in arrs[:-1]]


def wl(w):
    return [str(q.message)[:100] for q in w] or "none"


def td_stage(ts, cs, dt, es, delta, predict=True):
    """TD's (predict=True) or TDZ's (predict=False) frequency stage."""
    nt = len(ts)
    lp_order = min(20, max(4, nt//10)) if predict else 20
    _, y = timedependent._fourier_transform_correlator(ts, cs, dt, es=es,
            delta=delta, predict=predict, lp_order=lp_order, lp_extend_factor=10,
            lp_fit_start_fraction=0.5, lp_max_pole_radius=1.0)
    return np.real(y)


def sparse_ct(H, E0, b, ts):
    """conj(<b|e^{-i(H-E0)t}|b>) by expm_multiply in the popcount sector of b."""
    nm = int(np.log2(H.shape[0]))
    pop = np.array([bin(i).count("1") for i in range(2**nm)])
    nb = pop[np.argmax(np.abs(b))]
    idx = np.where(pop == nb)[0]
    assert np.linalg.norm(b[pop != nb]) < 1e-12
    Hs = (H[idx][:, idx] - E0*sp.identity(len(idx))).tocsc()
    vs = sla.expm_multiply(-1j*Hs, b[idx].astype(complex), start=ts[0], stop=ts[-1],
                           num=len(ts), endpoint=True)
    return np.conj(vs @ np.conj(b[idx]))
```

```python
"""TD review, probe 1: anchor and reproduction on the 6-site Hubbard chain
(t=1, U=2 as U(n-1/2)(n-1/2), half filling), pair (C_k, Cdag_k).
Anchors: (i) the Lorentzian Lehmann density sum_n M_n L_delta(w-D_n) from
my own dense ED; (ii) TD's own frequency stage (window exp(-delta t),
nt = 6/delta/dt, dt = 0.1, linear prediction) applied to my exact C(t),
i.e. what TD gives if its time evolution is exact. Then dmrgpy's
mode="ED" TD, DMRG TD on "python" and v3 at the default
tevol_method="TDVP", and the raw time series C(t) of the DMRG route
against the exact one."""
exec(open("head.py").read())

L, DELTA, DT = 6, 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ES11 = np.linspace(-1.0, 4.0, 11)
ex = Exact(2*L, hubbard(L))
print("my ED: E0 %.12f, <N> %.6f, gap %.4f, NT %d" % (ex.E0, ex.Ngs, ex.gap, NT))

anchors = {}
for k in (0, 4):
    b = ex.cd[k] @ ex.gs
    lor = ex.lorentz(b, ES, DELTA)
    tde = td_of_exact(ex, b, ES, DELTA)
    anchors[k] = (b, lor, tde)
    print("k=%d |b|^2 %.6f  peak of Lorentzian %.4f at w=%.2f; TD-of-exact - Lorentzian: %.2e of peak"
          % (k, np.vdot(b, b).real, lor.max(), ES[np.argmax(lor)], rel(tde, lor)))
sys.stdout.flush()

# dmrgpy ED, same submode
fe, h = spinful(L, hubbard(L), "python")
for k in (0, 4):
    b, lor, tde = anchors[k]
    _, y = fe.get_dynamical_correlator(mode="ED", submode="TD", name=(fe.C[k], fe.Cdag[k]),
                                       es=ES, delta=DELTA)
    print("dmrgpy mode=ED TD k=%d: vs TD-of-exact %.2e, vs Lorentzian %.2e, max|Im| %.1e"
          % (k, rel(y, tde), rel(y, lor), np.max(np.abs(np.imag(y)))))
    ts, cs = timedependent.evolution_DC(fe, mode="ED", name=[fe.C[k], fe.Cdag[k]], nt=NT, dt=DT)
    print("    raw ED C(t) vs my exact C(t): max %.2e" % np.max(np.abs(cs - ex.ct(b, ts))))
sys.stdout.flush()

for version in ("python", 3):
    fc, h = spinful(L, hubbard(L), version)
    e = fc.gs_energy()
    print("\n[%s] E0(DMRG)-E0(mine) %.1e, tevol_method %s, maxm %d, cutoff %.0e"
          % (version, e - ex.E0, fc.tevol_method, fc.maxm, fc.cutoff))
    for k in (0, 4):
        b, lor, tde = anchors[k]
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            t0 = time.time()
            _, y = fc.get_dynamical_correlator(submode="TD", name=(fc.C[k], fc.Cdag[k]),
                                               es=ES, delta=DELTA)
            tt = time.time() - t0
            _, y11 = fc.get_dynamical_correlator(submode="TD", name=(fc.C[k], fc.Cdag[k]),
                                                 es=ES11, delta=DELTA)
        print("[%s] TD k=%d: vs TD-of-exact %.3e, vs Lorentzian %.3e (101 pts); 11-pt grid vs Lorentzian %.3e;"
              " %.1f s; warnings %s"
              % (version, k, rel(y, tde), rel(y, lor), rel(y11, ex.lorentz(b, ES11, DELTA)), tt, wl(w)))
        if k == 0:
            i = np.argmax(np.abs(np.real(y) - lor))
            print("      worst at w=%.2f: TD %.4f, exact %.4f" % (ES[i], np.real(y)[i], lor[i]))
            print("      TD     at ES11: %s" % np.round(np.real(y11), 4))
            print("      exact  at ES11: %s" % np.round(ex.lorentz(b, ES11, DELTA), 4))
        ts, cs = timedependent.evolution_DC(fc, mode="DMRG", name=[fc.C[k], fc.Cdag[k]], nt=NT, dt=DT)
        ce = ex.ct(b, ts)
        d = np.abs(cs - ce)
        print("      raw C(t) vs exact: max %.2e; at t=0 %.1e, t=1 %.2e, t=5 %.2e, t=19.9 %.2e; |C(t)| at t=5: dmrg %.4f exact %.4f"
              % (d.max(), d[0], d[10], d[50], d[-1], abs(cs[50]), abs(ce[50])))
        sys.stdout.flush()
```

Observed:

```
my ED: E0 -7.546313794436, <N> 6.000000, gap 0.5786, NT 200
k=0 |b|^2 0.500000  peak of Lorentzian 0.2597 at w=0.60; TD-of-exact - Lorentzian: 3.62e-04 of peak
k=4 |b|^2 0.500000  peak of Lorentzian 0.2523 at w=1.75; TD-of-exact - Lorentzian: 2.58e-04 of peak
dmrgpy mode=ED TD k=0: vs TD-of-exact 1.73e-11, vs Lorentzian 3.62e-04, max|Im| 0.0e+00
    raw ED C(t) vs my exact C(t): max 3.64e-14
dmrgpy mode=ED TD k=4: vs TD-of-exact 4.69e-12, vs Lorentzian 2.58e-04, max|Im| 0.0e+00
    raw ED C(t) vs my exact C(t): max 3.69e-14

[python] E0(DMRG)-E0(mine) -9.8e-15, tevol_method TDVP, maxm 64, cutoff 1e-12
[python] TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (101 pts); 11-pt grid vs Lorentzian 8.346e-01; 6.4 s; warnings none
      worst at w=0.90: TD 0.3921, exact 0.1784
      TD     at ES11: [0.0108 0.0189 0.0415 0.1437 0.3554 0.127  0.1144 0.0563 0.0329 0.0185
 0.0095]
      exact  at ES11: [0.0117 0.0218 0.0558 0.2279 0.1652 0.2137 0.1035 0.0702 0.0342 0.018
 0.0099]
      raw C(t) vs exact: max 7.65e-01; at t=0 3.0e-12, t=1 2.44e-02, t=5 4.21e-01, t=19.9 1.62e-01; |C(t)| at t=5: dmrg 0.3426 exact 0.1679
[python] TD k=4: vs TD-of-exact 4.215e-09, vs Lorentzian 2.579e-04 (101 pts); 11-pt grid vs Lorentzian 3.644e-04; 9.0 s; warnings none
      raw C(t) vs exact: max 1.62e-09; at t=0 2.3e-12, t=1 1.70e-10, t=5 9.22e-10, t=19.9 1.06e-09; |C(t)| at t=5: dmrg 0.2792 exact 0.2792

[3] E0(DMRG)-E0(mine) 0.0e+00, tevol_method TDVP, maxm 64, cutoff 1e-12
[3] TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (101 pts); 11-pt grid vs Lorentzian 8.346e-01; 7.3 s; warnings none
      worst at w=0.90: TD 0.3921, exact 0.1784
      TD     at ES11: [0.0108 0.0189 0.0415 0.1437 0.3554 0.127  0.1144 0.0563 0.0329 0.0185
 0.0095]
      exact  at ES11: [0.0117 0.0218 0.0558 0.2279 0.1652 0.2137 0.1035 0.0702 0.0342 0.018
 0.0099]
      raw C(t) vs exact: max 7.65e-01; at t=0 5.4e-14, t=1 2.44e-02, t=5 4.21e-01, t=19.9 1.62e-01; |C(t)| at t=5: dmrg 0.3426 exact 0.1679
[3] TD k=4: vs TD-of-exact 8.707e-09, vs Lorentzian 2.579e-04 (101 pts); 11-pt grid vs Lorentzian 3.644e-04; 11.6 s; warnings none
      raw C(t) vs exact: max 1.62e-09; at t=0 2.0e-15, t=1 1.20e-10, t=5 5.05e-10, t=19.9 1.46e-09; |C(t)| at t=5: dmrg 0.2792 exact 0.2792
```

The mechanism: the gates, <n_k(t)>, the bonds, a loop of session
primitives with and without the expansion, and the other `tevol_method`:

```python
"""TD review, probe 2: the mechanism and the fix, on "python" and v3.
(a) the gate predicates on b = Cdag_k|GS> and its bond dimensions;
(b) <n_k(t)> under the plain two-site TDVP of the quench (the session's
    evolve_and_measure_tdvp, the same step as quench_tdvp, no expansion),
    and its bond dimensions at the end, against my exact <n_k(t)>;
(c) the public evolve_and_measure from the same b (takes the start
    expansion) for contrast;
(d) my own Python loop of quench_tdvp built from session primitives:
    without expansion it must reproduce evolution_DC's C(t); with the
    gated start expansion (GSE order 3, cutoff 1e-8, first two steps)
    it is the proposed fix; both against my exact C(t), with timing;
(e) TD with tevol_method TDVP_CBE, TDVP_GSE and AUTO at k=0."""
exec(open("head.py").read())

L, DELTA, DT = 6, 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ex = Exact(2*L, hubbard(L))
ts = DT*np.arange(NT)


def my_quench(fc, h, O1, O2, nt, dt, expand):
    s = fc._session
    E0 = fc.gs_energy()
    gs = fc.get_gs()
    A, B = O1.get_dagger(), O2
    psi1 = (A*gs).cpp_handle
    psi2 = (B*gs).cpp_handle
    Hsh = fc.toMPO(h - E0).cpp_handle
    gate = timedependent._skips_a_site(h) and timedependent._below_full_bonds(fc, psi1)
    norm0 = np.sqrt(s.overlap(psi1, psi1).real)
    out, tgse = [], 0.0
    for it in range(nt):
        out.append(s.overlap(psi2, psi1))
        if expand and gate and it < 2:
            t0 = time.time()
            psi1 = s.global_subspace_expand(Hsh, psi1, 3, 1e-8, fc.maxm)
            tgse += time.time() - t0
        psi1 = s.tdvp_step(Hsh, psi1, dt)
        nn = np.sqrt(s.overlap(psi1, psi1).real)
        psi1 = s.scale_mps(psi1, norm0/nn)
    return np.conj(np.array(out)), gate, tgse, bond_dims(fc, psi1)


for version in ("python", 3):
    fc, h = spinful(L, hubbard(L), version)
    fc.gs_energy()
    gs = fc.get_gs()
    print("\n[%s] _skips_a_site(h) = %s" % (version, timedependent._skips_a_site(h)))
    for k in (0, 4):
        bx = ex.cd[k] @ ex.gs
        b = fc.Cdag[k]*gs
        nb2 = b.dot(b).real
        print("[%s] k=%d |b|^2 %.6f (exact %.6f); bonds of b %s; _below_full_bonds(b) %s"
              % (version, k, nb2, np.vdot(bx, bx).real, bond_dims(fc, b.cpp_handle),
                 timedependent._below_full_bonds(fc, b.cpp_handle)))
        nex = ex.occupation(bx, k, ts)
        c, wfh = fc._session.evolve_and_measure_tdvp(h.to_terms(), fc.N[k].to_terms(),
                                                     b.cpp_handle, NT, DT)
        nk = np.real(np.array(c))/nb2
        print("    plain two-site TDVP: <n_%d(t)> at t=0,1,5,19.9: %s; exact %s; max dev %.3e; min over t %.6f;"
              " bonds at the end %s"
              % (k, np.round(nk[[0, 10, 50, -1]], 6), np.round(nex[[0, 10, 50, -1]], 4),
                 np.max(np.abs(nk - nex)), nk.min(), bond_dims(fc, wfh)))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, c2 = timedependent.evolve_and_measure(fc, operator=fc.N[k], wf=b, nt=NT, dt=DT)
        n2 = np.real(np.array(c2))/nb2
        print("    public evolve_and_measure (start expansion): max dev %.3e; warnings %s"
              % (np.max(np.abs(n2 - nex)), wl(w)))
        ce = ex.ct(bx, ts)
        _, cs = timedependent.evolution_DC(fc, mode="DMRG", name=[fc.C[k], fc.Cdag[k]], nt=NT, dt=DT)
        t0 = time.time()
        c0, gate, _, bd0 = my_quench(fc, h, fc.C[k], fc.Cdag[k], NT, DT, False)
        t_plain = time.time() - t0
        t0 = time.time()
        c1, gate, tgse, bd1 = my_quench(fc, h, fc.C[k], fc.Cdag[k], NT, DT, True)
        t_fix = time.time() - t0
        print("    my loop, no expansion: vs session C(t) %.1e, vs exact %.3e (%.2f s), bonds %s"
              % (np.max(np.abs(c0 - cs)), np.max(np.abs(c0 - ce)), t_plain, bd0))
        print("    my loop, gated start expansion (gate %s): vs exact %.3e (%.2f s, expansion %.3f s), bonds %s"
              % (gate, np.max(np.abs(c1 - ce)), t_fix, tgse, bd1))
        sys.stdout.flush()

print("\n(e) TD at k=0 with the other tevol_methods")
for version in ("python", 3):
    for meth in ("TDVP_CBE", "TDVP_GSE", "AUTO"):
        fc, h = spinful(L, hubbard(L), version)
        fc.tevol_method = meth
        fc.gs_energy()
        bx = ex.cd[0] @ ex.gs
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            t0 = time.time()
            _, y = fc.get_dynamical_correlator(submode="TD", name=(fc.C[0], fc.Cdag[0]),
                                               es=ES, delta=DELTA)
        print("[%s] %s TD k=0: vs TD-of-exact %.3e, vs Lorentzian %.3e (%.1f s) warnings %s"
              % (version, meth, rel(y, td_of_exact(ex, bx, ES, DELTA)),
                 rel(y, ex.lorentz(bx, ES, DELTA)), time.time()-t0, wl(w)))
        sys.stdout.flush()
```

```

[python] _skips_a_site(h) = True
[python] k=0 |b|^2 0.500000 (exact 0.500000); bonds of b [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]; _below_full_bonds(b) True
    plain two-site TDVP: <n_0(t)> at t=0,1,5,19.9: [1. 1. 1. 1.]; exact [1.     0.9156 0.5747 0.8565]; max dev 4.720e-01; min over t 1.000000; bonds at the end [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
    public evolve_and_measure (start expansion): max dev 1.750e-07; warnings none
    my loop, no expansion: vs session C(t) 2.7e-14, vs exact 7.652e-01 (7.20 s), bonds [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
    my loop, gated start expansion (gate True): vs exact 1.106e-07 (9.98 s, expansion 0.044 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
[python] k=4 |b|^2 0.500000 (exact 0.500000); bonds of b [2, 4, 8, 16, 16, 32, 32, 16, 8, 4, 2]; _below_full_bonds(b) True
    plain two-site TDVP: <n_4(t)> at t=0,1,5,19.9: [1.       0.831443 0.728082 0.613579]; exact [1.     0.8314 0.7281 0.6136]; max dev 1.221e-08; min over t 0.475609; bonds at the end [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
    public evolve_and_measure (start expansion): max dev 1.221e-08; warnings none
    my loop, no expansion: vs session C(t) 3.0e-14, vs exact 1.620e-09 (9.91 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
    my loop, gated start expansion (gate True): vs exact 1.621e-09 (9.77 s, expansion 0.051 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]

[3] _skips_a_site(h) = True
[3] k=0 |b|^2 0.500000 (exact 0.500000); bonds of b [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]; _below_full_bonds(b) True
    plain two-site TDVP: <n_0(t)> at t=0,1,5,19.9: [1. 1. 1. 1.]; exact [1.     0.9156 0.5747 0.8565]; max dev 4.720e-01; min over t 1.000000; bonds at the end [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
    public evolve_and_measure (start expansion): max dev 1.780e-07; warnings none
    my loop, no expansion: vs session C(t) 6.2e-14, vs exact 7.652e-01 (7.15 s), bonds [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
    my loop, gated start expansion (gate True): vs exact 1.101e-07 (11.01 s, expansion 0.039 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
[3] k=4 |b|^2 0.500000 (exact 0.500000); bonds of b [2, 4, 8, 16, 16, 32, 32, 16, 8, 4, 2]; _below_full_bonds(b) True
    plain two-site TDVP: <n_4(t)> at t=0,1,5,19.9: [1.       0.831443 0.728082 0.613579]; exact [1.     0.8314 0.7281 0.6136]; max dev 1.416e-08; min over t 0.475609; bonds at the end [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
    public evolve_and_measure (start expansion): max dev 1.417e-08; warnings none
    my loop, no expansion: vs session C(t) 4.2e-14, vs exact 1.617e-09 (11.41 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
    my loop, gated start expansion (gate True): vs exact 1.618e-09 (11.46 s, expansion 0.043 s), bonds [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]

(e) TD at k=0 with the other tevol_methods
[python] TDVP_CBE TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (14.1 s) warnings none
[python] TDVP_GSE TD k=0: vs TD-of-exact 6.804e-08, vs Lorentzian 3.620e-04 (8.8 s) warnings none
[python] AUTO TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (6.2 s) warnings none
[3] TDVP_CBE TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (7.4 s) warnings none
[3] TDVP_GSE TD k=0: vs TD-of-exact 4.525e-07, vs Lorentzian 3.619e-04 (10.7 s) warnings none
[3] AUTO TD k=0: vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 (7.3 s) warnings none
```

TDZ, the other end orbitals and KPM:

```python
"""TD review, probe 3, 6-site Hubbard at half filling:
(a) TDZ at k=0 and k=4 on "python" and v3, against TDZ's own frequency
    stage (predict=False, the TDZ default) on my exact C(t), and against
    the Lorentzian density;
(b) TD at the other end orbitals k=1, 10, 11 (and the bonds of b and the
    gate there), "python";
(c) the default submode, KPM, at k=0 and k=4 on v3 against mode="ED" KPM."""
exec(open("head.py").read())

L, DELTA, DT = 6, 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ex = Exact(2*L, hubbard(L))
ts = DT*np.arange(NT)


def tdz_of_exact(b):
    _, y = timedependent._fourier_transform_correlator(ts, ex.ct(b, ts), DT, es=ES,
            delta=DELTA, predict=False)
    return np.real(y)


print("(a) TDZ")
for version in ("python", 3):
    fc, h = spinful(L, hubbard(L), version)
    fc.gs_energy()
    for k in (0, 4):
        bx = ex.cd[k] @ ex.gs
        ref, lor = tdz_of_exact(bx), ex.lorentz(bx, ES, DELTA)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            t0 = time.time()
            _, y = fc.get_dynamical_correlator(submode="TDZ", name=(fc.C[k], fc.Cdag[k]),
                                               es=ES, delta=DELTA)
        print("[%s] TDZ k=%d: vs TDZ-of-exact %.3e, vs Lorentzian %.3e (TDZ-of-exact vs Lorentzian %.2e); %.1f s; warnings %s"
              % (version, k, rel(y, ref), rel(y, lor), rel(ref, lor), time.time()-t0, wl(w)))
        sys.stdout.flush()

print("(b) TD at the other end orbitals, python")
fc, h = spinful(L, hubbard(L), "python")
fc.gs_energy()
gs = fc.get_gs()
for k in (1, 10, 11):
    bx = ex.cd[k] @ ex.gs
    b = fc.Cdag[k]*gs
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y = fc.get_dynamical_correlator(submode="TD", name=(fc.C[k], fc.Cdag[k]),
                                           es=ES, delta=DELTA)
    print("  k=%2d bonds of b %s, below full %s | TD vs TD-of-exact %.3e, vs Lorentzian %.3e | warnings %s"
          % (k, bond_dims(fc, b.cpp_handle), timedependent._below_full_bonds(fc, b.cpp_handle),
             rel(y, td_of_exact(ex, bx, ES, DELTA)), rel(y, ex.lorentz(bx, ES, DELTA)), wl(w)))
    sys.stdout.flush()

print("(c) KPM (the default submode), v3 against mode='ED' KPM")
fc, h = spinful(L, hubbard(L), 3)
fc.gs_energy()
for k in (0, 4):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, yd = fc.get_dynamical_correlator(name=(fc.C[k], fc.Cdag[k]), es=ES, delta=DELTA)
        _, ye = fc.get_dynamical_correlator(mode="ED", name=(fc.C[k], fc.Cdag[k]), es=ES, delta=DELTA)
    print("  k=%d KPM DMRG vs ED %.2e of the ED peak; warnings %s" % (k, rel(yd, np.real(np.asarray(ye))), wl(w)))
    sys.stdout.flush()
```

```
(a) TDZ
[python] TDZ k=0: vs TDZ-of-exact 8.279e-01, vs Lorentzian 8.241e-01 (TDZ-of-exact vs Lorentzian 2.55e-03); 6.5 s; warnings none
[python] TDZ k=4: vs TDZ-of-exact 4.282e-05, vs Lorentzian 2.784e-03 (TDZ-of-exact vs Lorentzian 2.83e-03); 9.4 s; warnings none
[3] TDZ k=0: vs TDZ-of-exact 8.279e-01, vs Lorentzian 8.241e-01 (TDZ-of-exact vs Lorentzian 2.55e-03); 6.5 s; warnings none
[3] TDZ k=4: vs TDZ-of-exact 4.282e-05, vs Lorentzian 2.784e-03 (TDZ-of-exact vs Lorentzian 2.83e-03); 11.5 s; warnings none
(b) TD at the other end orbitals, python
  k= 1 bonds of b [2, 2, 4, 8, 16, 32, 28, 16, 8, 4, 2], below full True | TD vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 | warnings none
  k=10 bonds of b [2, 4, 8, 16, 28, 32, 16, 8, 4, 2, 2], below full True | TD vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 | warnings none
  k=11 bonds of b [2, 4, 8, 16, 32, 32, 16, 8, 4, 2, 1], below full True | TD vs TD-of-exact 8.227e-01, vs Lorentzian 8.230e-01 | warnings none
(c) KPM (the default submode), v3 against mode='ED' KPM
  k=0 KPM DMRG vs ED 7.04e-04 of the ED peak; warnings none
  k=4 KPM DMRG vs ED 6.47e-04 of the ED peak; warnings none
```

The reach (part (a) of this script had a degenerate ground state and is
void; it was redone in `p6_more.py` below):

```python
"""TD review, probe 4: reach of the TD trap (default tevol_method, "python"
unless said), each against TD's own frequency stage applied to my exact
C(t) (expm_multiply on my own sparse H), pair (O^dagger, O) with
b = O|GS>, the end site and a middle site.
(a) spinless 8-site chain, NNN hopping only (t2=1) plus V n_i n_i+1 (V=1);
(b) spin-1/2 chain of 8, XY on (i,i+2), 0.7 ZZ on (i,i+1), 0.1 Sz,
    pair (S-_k, S+_k);
(c) Spinful_Fermionic_Chain_Native, 6-site Hubbard, k=0;
(d) 6-site Hubbard off half filling, N=7 (mu=-0.9, Bz=0.2) and N=8 (mu=-1.6);
(e) 8-site Hubbard at half filling, default maxm=64, k=0 and k=8."""
exec(open("head.py").read())
from dmrgpy import spinchain

DELTA, DT = 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ts = DT*np.arange(NT)


def gs_of(H):
    vals, vecs = sla.eigsh(H.tocsc(), k=4, which="SA", tol=1e-14)
    o = np.argsort(vals)
    return vals[o[0]], vecs[:, o[0]], vals[o[1]] - vals[o[0]]


def run_td(fc, O, Od, b_exact, H, E0, label):
    ref = td_stage(ts, sparse_ct(H, E0, b_exact, ts), DT, ES, DELTA)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t0 = time.time()
        _, y = fc.get_dynamical_correlator(submode="TD", name=(Od, O), es=ES, delta=DELTA)
    print("  %s: TD vs TD-of-exact %.3e of the peak (%.1f s), warnings %s"
          % (label, rel(y, ref), time.time()-t0, wl(w)))
    sys.stdout.flush()


print("(a) spinless NNN-only + V n n, 8 sites")
n = 8
tt = [("hop", i, i+2, 1.0) for i in range(n-2)] + [("nn", i, i+1, 1.0) for i in range(n-1)]
ex = Exact(n, tt)
print("  my ED: E0 %.10f <N> %.4f gap %.4f" % (ex.E0, ex.Ngs, ex.gap))
fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
h = dmrgpy_h(fc, tt); fc.set_hamiltonian(h); fc.maxm, fc.nsweeps = 64, 20
print("  E0 diff %.1e" % (fc.gs_energy() - ex.E0))
for k in (0, 3):
    run_td(fc, fc.Cdag[k], fc.C[k], ex.cd[k] @ ex.gs, ex.H, ex.E0, "k=%d (C_k, Cdag_k)" % k)

print("(b) spin chain of 8, XY on (i,i+2), ZZ on (i,i+1)")
sp_ = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))      # S+ in the basis (dn, up)? -> (|0>=dn,|1>=up)
sp_ = sp.csr_matrix(np.array([[0., 0.], [1., 0.]]))      # |0>=dn -> |1>=up
szm = sp.csr_matrix(np.diag([-0.5, 0.5]))
Spl = [kron_list([I2]*k + [sp_] + [I2]*(n-k-1)) for k in range(n)]
Smi = [x.T.tocsr() for x in Spl]
Szs = [kron_list([I2]*k + [szm] + [I2]*(n-k-1)) for k in range(n)]
H = sp.csr_matrix((2**n, 2**n))
for i in range(n-2):
    H = H + 0.5*(Spl[i] @ Smi[i+2] + Smi[i] @ Spl[i+2])   # SxSx + SySy
for i in range(n-1):
    H = H + 0.7*(Szs[i] @ Szs[i+1])
for i in range(n):
    H = H + 0.1*Szs[i]
E0, gsv, gap = gs_of(H)
print("  my ED: E0 %.10f gap %.4f" % (E0, gap))
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
h = sum(sc.Sx[i]*sc.Sx[i+2] + sc.Sy[i]*sc.Sy[i+2] for i in range(n-2))
h = h + sum(0.7*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)) + sum(0.1*sc.Sz[i] for i in range(n))
sc.set_hamiltonian(h); sc.maxm, sc.nsweeps = 64, 20
print("  E0 diff %.1e" % (sc.gs_energy() - E0))
for k in (0, 3):
    Sp, Sm = sc.Sx[k] + 1j*sc.Sy[k], sc.Sx[k] - 1j*sc.Sy[k]
    run_td(sc, Sp, Sm, Spl[k] @ gsv, H, E0, "k=%d (S-_k, S+_k)" % k)

print("(c) Spinful_Fermionic_Chain_Native, 6-site Hubbard, k=0")
L = 6
ex = Exact(2*L, hubbard(L))
fc = fermionchain.Spinful_Fermionic_Chain_Native(L, itensor_version="python")
h = 0
for i in range(L-1):
    t = fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
    h = h - (t + t.get_dagger())
for i in range(L):
    h = h + 2.0*(fc.Cdagup[i]*fc.Cup[i]-0.5)*(fc.Cdagdn[i]*fc.Cdn[i]-0.5)
fc.set_hamiltonian(h); fc.maxm, fc.nsweeps = 64, 20
print("  E0 diff %.1e" % (fc.gs_energy() - ex.E0))
run_td(fc, fc.Cdag[0], fc.C[0], ex.cd[0] @ ex.gs, ex.H, ex.E0, "Native k=0")

print("(d) Hubbard off half filling")
for mu, bz in ((-0.9, 0.2), (-1.6, 0.0)):
    tt = hubbard(L, mu=mu, bz=bz)
    ex = Exact(2*L, tt)
    fc, h = spinful(L, tt, "python")
    print("  mu=%.1f Bz=%.1f: <N> %.3f gap %.3f, E0 diff %.1e" % (mu, bz, ex.Ngs, ex.gap, fc.gs_energy() - ex.E0))
    for k in (0, 4):
        run_td(fc, fc.Cdag[k], fc.C[k], ex.cd[k] @ ex.gs, ex.H, ex.E0, "   k=%d" % k)

print("(e) 8-site Hubbard at half filling, default maxm")
L = 8
ex = Exact(2*L, hubbard(L))
fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version="python")
h = dmrgpy_h(fc, hubbard(L)); fc.set_hamiltonian(h)
print("  maxm %d nsweeps %d; gap %.3f; E0 diff %.1e" % (fc.maxm, fc.nsweeps, ex.gap, fc.gs_energy() - ex.E0))
for k in (0, 8):
    run_td(fc, fc.Cdag[k], fc.C[k], ex.cd[k] @ ex.gs, ex.H, ex.E0, "k=%d" % k)
```

```
(a) spinless NNN-only + V n n, 8 sites
  my ED: E0 -3.0264646629 <N> 3.0000 gap 0.0000
  E0 diff 4.9e-15
  k=0 (C_k, Cdag_k): TD vs TD-of-exact 7.503e-01 of the peak (2.2 s), warnings none
  k=3 (C_k, Cdag_k): TD vs TD-of-exact 4.903e-01 of the peak (2.2 s), warnings none
(b) spin chain of 8, XY on (i,i+2), ZZ on (i,i+1)
  my ED: E0 -2.2829442492 gap 0.1966
  E0 diff 0.0e+00
  k=0 (S-_k, S+_k): TD vs TD-of-exact 2.422e-01 of the peak (1.8 s), warnings none
  k=3 (S-_k, S+_k): TD vs TD-of-exact 2.493e-10 of the peak (1.9 s), warnings none
(c) Spinful_Fermionic_Chain_Native, 6-site Hubbard, k=0
  E0 diff 2.5e-14
  Native k=0: TD vs TD-of-exact 5.940e-08 of the peak (5.8 s), warnings none
(d) Hubbard off half filling
  mu=-0.9 Bz=0.2: <N> 7.000 gap 0.120, E0 diff 3.9e-13
     k=0: TD vs TD-of-exact 1.868e-01 of the peak (4.0 s), warnings none
     k=4: TD vs TD-of-exact 6.604e-06 of the peak (4.4 s), warnings none
  mu=-1.6 Bz=0.0: <N> 8.000 gap 0.088, E0 diff 7.5e-14
     k=0: TD vs TD-of-exact 1.856e-01 of the peak (3.7 s), warnings none
     k=4: TD vs TD-of-exact 1.548e-05 of the peak (4.0 s), warnings none
(e) 8-site Hubbard at half filling, default maxm
  maxm 64 nsweeps 15; gap 0.457; E0 diff 1.0e-06
  k=0: TD vs TD-of-exact 7.898e-01 of the peak (52.0 s), warnings none
  k=8: TD vs TD-of-exact 1.162e-04 of the peak (68.6 s), warnings none
```

```python
"""TD review, probe 6:
(a) spinless 8-site chain with NNN hopping only plus V n_i n_i+1, made
    nondegenerate (a staggered potential and a chemical potential), TD at
    the end site and a middle site, "python";
(b) the Kondo two-time primitive dmrgtwotime._tdvp_trajectory on the
    6-site Hubbard chain (Spinful_Fermionic_Chain, "python"), from
    S_j|GS> at orbital 0 (the end) and orbital 2 (the middle), j = x, z:
    <S_j GS| psi_j(t)> against my exact e^{-i(H-E0)t}, t in [-5, 5]."""
exec(open("head.py").read())
from dmrgpy.kondospectrumtk import dmrgtwotime

DELTA, DT = 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ts = DT*np.arange(NT)

print("(a) spinless NNN-only + V n n, 8 sites, nondegenerate")
n = 8
for (mu, st) in ((-0.5, 0.3), (-1.0, 0.3)):
    tt = [("hop", i, i+2, 1.0) for i in range(n-2)] + [("nn", i, i+1, 1.0) for i in range(n-1)]
    tt += [("mu", i, mu + st*(-1)**i) for i in range(n)]
    ex = Exact(n, tt)
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = dmrgpy_h(fc, tt); fc.set_hamiltonian(h); fc.maxm, fc.nsweeps = 64, 20
    print("  mu=%.1f stagger=%.1f: <N> %.4f gap %.4f, E0 diff %.1e" % (mu, st, ex.Ngs, ex.gap, fc.gs_energy() - ex.E0))
    for k in (0, 1, 3):
        bx = ex.cd[k] @ ex.gs
        if np.linalg.norm(bx) < 1e-6:
            print("    k=%d: Cdag_k|GS> = 0, skipped" % k); continue
        ref = td_stage(ts, ex.ct(bx, ts), DT, ES, DELTA)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, y = fc.get_dynamical_correlator(submode="TD", name=(fc.C[k], fc.Cdag[k]), es=ES, delta=DELTA)
        print("    k=%d: |b|^2 %.3f, TD vs TD-of-exact %.3e of the peak, warnings %s"
              % (k, np.vdot(bx, bx).real, rel(y, ref), wl(w)))
        sys.stdout.flush()

print("(b) Kondo two-time primitive on the 6-site Hubbard chain")
L = 6
ex = Exact(2*L, hubbard(L))
fc, h = spinful(L, hubbard(L), "python")
E0 = fc.gs_energy()
gs = fc.get_gs()
Hop = fc.toMPO(h - E0)
for site in (0, 2):
    up, dn = 2*site, 2*site+1
    Sx_ex = 0.5*(ex.cd[up] @ ex.c[dn] + ex.cd[dn] @ ex.c[up])
    Sz_ex = 0.5*(ex.n[up] - ex.n[dn])
    for name, Sop, Sx in (("Sx", fc.Sx[site], Sx_ex), ("Sz", fc.Sz[site], Sz_ex)):
        b = Sx @ ex.gs
        D, amps, V, idx = ex.spectral(b)
        t0 = time.time()
        times, wfs = dmrgtwotime._tdvp_trajectory(fc, Hop, Sop*gs, 0.1, 50)
        bra = Sop*gs
        g = np.array([bra.dot(w) for w in wfs])
        gex = np.array([np.sum(np.abs(amps)**2*np.exp(-1j*D*t)) for t in times])
        print("  site %d %s: max|<S GS|psi(t)> - exact| %.3e (|exact| up to %.3f), at t=+5 dmrg %.4f%+.4fi exact %.4f%+.4fi (%.1f s)"
              % (site, name, np.max(np.abs(g - gex)), np.max(np.abs(gex)), g[-1].real, g[-1].imag,
                 gex[-1].real, gex[-1].imag, time.time()-t0))
        sys.stdout.flush()
```

```
(a) spinless NNN-only + V n n, 8 sites, nondegenerate
  mu=-0.5 stagger=0.3: <N> 4.0000 gap 0.0312, E0 diff 4.4e-15
    k=0: |b|^2 0.330, TD vs TD-of-exact 3.921e-01 of the peak, warnings none
    k=1: |b|^2 0.607, TD vs TD-of-exact 8.271e-01 of the peak, warnings none
    k=3: |b|^2 0.469, TD vs TD-of-exact 2.488e-09 of the peak, warnings none
  mu=-1.0 stagger=0.3: <N> 4.0000 gap 0.1309, E0 diff -2.8e-14
    k=0: |b|^2 0.330, TD vs TD-of-exact 3.921e-01 of the peak, warnings none
    k=1: |b|^2 0.607, TD vs TD-of-exact 8.271e-01 of the peak, warnings none
    k=3: |b|^2 0.469, TD vs TD-of-exact 7.317e-11 of the peak, warnings none
(b) Kondo two-time primitive on the 6-site Hubbard chain
  site 0 Sx: max|<S GS|psi(t)> - exact| 6.665e-09 (|exact| up to 0.180), at t=+5 dmrg -0.0109-0.0226i exact -0.0109-0.0226i (5.9 s)
  site 0 Sz: max|<S GS|psi(t)> - exact| 6.723e-09 (|exact| up to 0.180), at t=+5 dmrg -0.0109-0.0226i exact -0.0109-0.0226i (5.8 s)
  site 2 Sx: max|<S GS|psi(t)> - exact| 4.885e-10 (|exact| up to 0.166), at t=+5 dmrg -0.0513-0.0658i exact -0.0513-0.0658i (5.8 s)
  site 2 Sz: max|<S GS|psi(t)> - exact| 4.889e-10 (|exact| up to 0.166), at t=+5 dmrg -0.0513-0.0658i exact -0.0513-0.0658i (5.8 s)
```

The strip of the CBE routes:

```python
"""TD review, probe 9 ("python"): does the CBE route's _strip_bond_padding
at entry undo the start expansion? 6-site Hubbard, b = Cdag_0|GS>.
(1) bond dimensions of b, of e = global_subspace_expand(b), and of
    _strip_bond_padding(e);
(2) <n_0(t)> from b through the public evolve_and_measure with
    tevol_method TDVP_CBE (expansion, then the session's
    evolve_and_measure_tdvp_cbe, which strips at entry), and through the
    session's evolve_and_measure_tdvp_cbe from e directly, against exact;
(3) the same from e by tdvp_cbe_step primitives (no strip)."""
exec(open("head.py").read())
from dmrgpy.pyitensor import chain as pch

L, DT, NT = 6, 0.1, 100
ts = DT*np.arange(NT)
ex = Exact(2*L, hubbard(L))
bx = ex.cd[0] @ ex.gs
nex = ex.occupation(bx, 0, ts)
fc, h = spinful(L, hubbard(L), "python")
E0 = fc.gs_energy()
gs = fc.get_gs()
s = fc._session
b = fc.Cdag[0]*gs
Hm = s.build_operator(h.to_terms())
e = s.global_subspace_expand(Hm, b.cpp_handle, 3, 1e-8, fc.maxm)
st = pch._strip_bond_padding(e.copy())
print("bonds of b %s\nbonds of e %s\nbonds of strip(e) %s"
      % (bond_dims(fc, b.cpp_handle), bond_dims(fc, e), bond_dims(fc, st)))
print("|<b|e>|/|b|^2 %.12f" % (abs(s.overlap(b.cpp_handle, e))/s.overlap(b.cpp_handle, b.cpp_handle).real))
nb2 = 0.5
fc.tevol_method = "TDVP_CBE"
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    _, c = timedependent.evolve_and_measure(fc, operator=fc.N[0], wf=b, nt=NT, dt=DT)
print("public evolve_and_measure, TDVP_CBE, from b: max|<n_0(t)> - exact| %.3e, <n_0> at t=5 %.6f (exact %.4f); warnings %s"
      % (np.max(np.abs(np.real(c)/nb2 - nex)), np.real(c)[50]/nb2, nex[50], wl(w)))
c2, wf2 = s.evolve_and_measure_tdvp_cbe(h.to_terms(), fc.N[0].to_terms(), e, NT, DT)
print("session evolve_and_measure_tdvp_cbe from e: max dev %.3e, bonds at the end %s"
      % (np.max(np.abs(np.real(c2)/nb2 - nex)), bond_dims(fc, wf2)))
psi, out = e, []
for it in range(NT):
    out.append(s.vev(fc.N[0].to_terms(), psi) if False else s.overlap_aMb(psi, fc.N[0].to_terms(), psi))
    psi = s.tdvp_cbe_step(Hm, psi, DT)
    psi = s.scale_mps(psi, np.sqrt(nb2/s.overlap(psi, psi).real))
print("tdvp_cbe_step primitives from e: max dev %.3e, bonds at the end %s"
      % (np.max(np.abs(np.real(out)/nb2 - nex)), bond_dims(fc, psi)))
```

```
bonds of b [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
bonds of e [5, 10, 16, 30, 42, 56, 32, 16, 8, 4, 2]
bonds of strip(e) [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
|<b|e>|/|b|^2 1.000000000000
public evolve_and_measure, TDVP_CBE, from b: max|<n_0(t)> - exact| 4.720e-01, <n_0> at t=5 1.000000 (exact 0.5747); warnings none
session evolve_and_measure_tdvp_cbe from e: max dev 4.720e-01, bonds at the end [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
tdvp_cbe_step primitives from e: max dev 3.781e-07, bonds at the end [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
```

**Reviewer (CONFIRMED, NARROWED)**: the anchor holds (dmrgpy's own
`mode="ED"` TD agrees with the reviewer's TD of the exact C(t) to
1.7e-11, its raw C(t) to 3.6e-14, and the window error of the method is
3.6e-4); E0 agrees to 1e-14; the time step and the sweeps are not the
cause, since the same steps with the expansion follow the exact
evolution to 1.1e-7; CBE does not rescue the route; and nothing in the
known issues, `ROADMAP.md`, `audits.md` or the 2026-12-13 record lists
the correlator routes as open. Struck: "the end bond of b has
dimension 1" as the mechanism (at k = 1 the bonds of b are
[2, 2, 4, ...] and TD is still 0.823 off; what holds is that b is an
eigenstate of n_k and every term that changes n_k skips a site);
"0.835" as the size (an 11-point grid; 0.823 on 101 points); "TDZ 0.842
on v3 against 3.3e-3 at k = 4" (0.828 on both backends against its own
stage, 4.3e-5 at k = 4; the 3.3e-3 is the window floor of `predict=False`);
the Kondo two-time route as part of the reach (clean); and, from the
fix of finding 1, that the gate keeps the middle orbitals bit for
bit: `_below_full_bonds(Cdag_4|GS>)` is True on both backends (bonds
[2, 4, 8, 16, 16, 32, ...], 16 where the full bond is 32), so on any H
that skips a site the gate reduces to `_skips_a_site(h)` and the middle
orbitals move at the truncation level (6 sites, k = 4: 4.218e-9 to
4.220e-9; 8 sites at `maxm=64`, k = 8: 1.164e-4 to 1.103e-4). Only
first-neighbour chains keep their numbers bit for bit. The real-time
leg of the METTS dynamical correlator (`pyitensor/metts.py`) has the
same omission in its code, but 96 samples could not separate a trap
from the sampling noise; it is a lead.

**Suggested fix**: the gated expansion of the start before each of the
first two steps (`GSE_ORDER=3`, cutoff 1e-8). Measured: TD on "python"
0.823 to 1.7e-7 at k = 0 (1.6e-7 at k = 1); TD on v3 through a loop of
session primitives 1.1e-7; TDZ 0.828 to 2.9e-5 on both backends, with
k = 4 at 4.3e-5. The expansion takes 0.04 s; the rest of the extra
time is the evolution the trap skipped (6 sites: 6.2 s trapped, 8.7 s
fixed, 8.9 s at k = 4; 8 sites: 53 s, 68 s and 67 s). Four points of
shape: `_evolve_with_start_expansion` cannot wrap `quench_tdvp`, whose
start is built inside the session, so the session needs a start or an
expansion path; the "python" environment cache is dropped after each
expansion; TDZ counts its own two steps rather than `do_gse`, which is
tied to `tdvp_gse_sweeps`; and the CBE routes expand after
`_strip_bond_padding`, not before (from the expanded state the
`tdvp_cbe_step` primitives are 3.8e-7 off, the session method 0.47).

```python
"""TD review, probe 5: the proposed fix end to end on "python", by a
monkeypatch of the session's quench_tdvp (a copy of
pyitensor/chain.py's quench_tdvp plus the gated start expansion of
_evolve_with_start_expansion: _skips_a_site(h) and _below_full_bonds(psi1),
GSE_ORDER=3, cutoff 1e-8, before each of the first two steps, the
environment cache dropped after an expansion), and of
tdz._advance_complex_time_step for TDZ. Then whether the same expansion
opens TDVP_CBE (my loop of session primitives, python and v3), and the
cost on 8 sites at the default maxm."""
exec(open("head.py").read())
from dmrgpy import tdz, mps as mpsmod
from dmrgpy.pyitensor import chain as pch
from dmrgpy.vevtk.mettsvev import GSE_ORDER

DELTA, DT = 0.3, 0.1
NT = int(6/DELTA/DT)
ES = np.linspace(-1.0, 4.0, 101)
ts = DT*np.arange(NT)
NEXP = {"n": 0}


def patch_quench(fc):
    s = fc._session

    def quench_tdvp(terms_h, terms_i, terms_j, nt, dt):
        self = s
        if self.wf0 is None:
            self.gs_energy()
        ampo_h = self._ampo(terms_h)
        H = pch.to_mpo(ampo_h, cutoff=pch._BUILD_CUTOFF, maxdim=self.mpomaxm)
        EGS = pch.inner(self.wf0, H, self.wf0).real/pch.inner(self.wf0, self.wf0).real
        ampo_h.add(-EGS, "Id", 1)
        Hshift = pch.to_mpo(ampo_h, cutoff=pch._BUILD_CUTOFF, maxdim=self.mpomaxm)
        psi1 = self._apply_mpo(self._mpo(terms_i), self.wf0)
        psi2 = self._apply_mpo(self._mpo(terms_j), self.wf0)
        norm0 = np.sqrt(pch.inner(psi1, psi1))
        herm = pch.mpo_is_hermitian(Hshift)
        envs = {}
        gate = timedependent._skips_a_site(fc.hamiltonian) and timedependent._below_full_bonds(fc, psi1)
        correlator = []
        for it in range(nt):
            correlator.append(pch.inner(psi2, psi1))
            if gate and it < 2:
                psi1 = self.global_subspace_expand(Hshift, psi1, GSE_ORDER, 1e-8, self.maxm, route="TDVP")
                envs = {}
                NEXP["n"] += 1
            psi1 = pch._tdvp_step_fn(psi1, Hshift, dt, cutoff=self.cutoff, maxdim=self.maxm,
                                     niter=50, hermitian=herm, env_cache=envs)
            psi1.normalize()
            psi1 = psi1*norm0
        return correlator, psi1
    s.quench_tdvp = quench_tdvp


_orig_adv = tdz._advance_complex_time_step


def adv_with_expansion(self, Hop, wf, dz, do_gse=False):
    if self.tevol_method in ("TDVP", "AUTO") and do_gse and timedependent._skips_a_site(self.hamiltonian) \
            and timedependent._below_full_bonds(self, wf.cpp_handle):
        h2 = self._session.global_subspace_expand(Hop.cpp_handle, wf.cpp_handle, GSE_ORDER, 1e-8, self.maxm)
        wf = mpsmod.MPS(self, cpp_handle=h2).copy()
        NEXP["n"] += 1
    return _orig_adv(self, Hop, wf, dz, do_gse=do_gse)


def td(fc, k, submode="TD"):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t0 = time.time()
        _, y = fc.get_dynamical_correlator(submode=submode, name=(fc.C[k], fc.Cdag[k]), es=ES, delta=DELTA)
    return np.real(np.asarray(y)), time.time() - t0, wl(w)


L = 6
ex = Exact(2*L, hubbard(L))
print("(a) TD with the patched quench_tdvp, python, 6-site Hubbard")
for k in (0, 1, 4):
    bx = ex.cd[k] @ ex.gs
    ref = td_of_exact(ex, bx, ES, DELTA)
    fc, h = spinful(L, hubbard(L), "python"); fc.gs_energy()
    y0, t_0, _ = td(fc, k)
    fc, h = spinful(L, hubbard(L), "python"); fc.gs_energy()
    patch_quench(fc)
    NEXP["n"] = 0
    y1, t_1, w1 = td(fc, k)
    print("  k=%d: unpatched %.3e (%.1f s), patched %.3e (%.1f s, %d expansions, warnings %s); "
          "max|patched-unpatched| %.1e"
          % (k, rel(y0, ref), t_0, rel(y1, ref), t_1, NEXP["n"], w1, np.max(np.abs(y1 - y0))))
    sys.stdout.flush()

print("(b) TDZ with the expansion before steps 0 and 1 (tdvp_gse_sweeps=2), python and v3")
tdz._advance_complex_time_step = adv_with_expansion
for version in ("python", 3):
    for k in (0, 4):
        bx = ex.cd[k] @ ex.gs
        ref = td_stage(ts, ex.ct(bx, ts), DT, ES, DELTA, predict=False)
        fc, h = spinful(L, hubbard(L), version); fc.gs_energy()
        fc.tdvp_gse_sweeps = 2
        NEXP["n"] = 0
        y1, t_1, w1 = td(fc, k, "TDZ")
        print("  [%s] TDZ k=%d patched: vs TDZ-of-exact %.3e (%.1f s, %d expansions, warnings %s)"
              % (version, k, rel(y1, ref), t_1, NEXP["n"], w1))
        sys.stdout.flush()
tdz._advance_complex_time_step = _orig_adv


def my_quench_cbe(fc, h, k, nt, dt, expand):
    s = fc._session
    E0 = fc.gs_energy()
    gs = fc.get_gs()
    psi1 = (fc.Cdag[k]*gs).cpp_handle
    psi2 = (fc.Cdag[k]*gs).cpp_handle
    Hsh = fc.toMPO(h - E0).cpp_handle
    norm0 = np.sqrt(s.overlap(psi1, psi1).real)
    out = []
    for it in range(nt):
        out.append(s.overlap(psi2, psi1))
        if expand and it < 2:
            psi1 = s.global_subspace_expand(Hsh, psi1, GSE_ORDER, 1e-8, fc.maxm)
        psi1 = s.tdvp_cbe_step(Hsh, psi1, dt)
        nn = np.sqrt(s.overlap(psi1, psi1).real)
        psi1 = s.scale_mps(psi1, norm0/nn)
    return np.conj(np.array(out)), bond_dims(fc, psi1)


print("(c) TDVP_CBE steps from b = Cdag_0|GS>, with and without the start expansion")
bx = ex.cd[0] @ ex.gs
ce = ex.ct(bx, ts)
for version in ("python", 3):
    fc, h = spinful(L, hubbard(L), version); fc.gs_energy()
    fc.tevol_method = "TDVP_CBE"
    for expand in (False, True):
        c, bd = my_quench_cbe(fc, h, 0, NT, DT, expand)
        print("  [%s] CBE, expansion %s: max|C(t)-exact| %.3e, bonds at the end %s" % (version, expand, np.max(np.abs(c - ce)), bd))
        sys.stdout.flush()

print("(d) cost on the 8-site Hubbard chain at the default maxm (64), python")
L = 8
ex = Exact(2*L, hubbard(L))
for k in (0, 8):
    bx = ex.cd[k] @ ex.gs
    ref = td_stage(ts, sparse_ct(ex.H, ex.E0, bx, ts), DT, ES, DELTA)
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version="python")
    fc.set_hamiltonian(dmrgpy_h(fc, hubbard(L))); fc.gs_energy()
    y0, t_0, _ = td(fc, k)
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version="python")
    fc.set_hamiltonian(dmrgpy_h(fc, hubbard(L))); fc.gs_energy()
    patch_quench(fc)
    NEXP["n"] = 0
    y1, t_1, w1 = td(fc, k)
    print("  k=%d: unpatched %.3e (%.1f s), patched %.3e (%.1f s, %d expansions, warnings %s); max|patched-unpatched| %.1e"
          % (k, rel(y0, ref), t_0, rel(y1, ref), t_1, NEXP["n"], w1, np.max(np.abs(y1 - y0))))
    sys.stdout.flush()
```

```
(a) TD with the patched quench_tdvp, python, 6-site Hubbard
  k=0: unpatched 8.227e-01 (6.2 s), patched 1.664e-07 (8.7 s, 2 expansions, warnings none); max|patched-unpatched| 2.1e-01
  k=1: unpatched 8.227e-01 (5.9 s), patched 1.601e-07 (8.8 s, 2 expansions, warnings none); max|patched-unpatched| 2.1e-01
  k=4: unpatched 4.218e-09 (8.9 s), patched 4.220e-09 (9.0 s, 2 expansions, warnings none); max|patched-unpatched| 1.4e-12
(b) TDZ with the expansion before steps 0 and 1 (tdvp_gse_sweeps=2), python and v3
  [python] TDZ k=0 patched: vs TDZ-of-exact 2.865e-05 (9.5 s, 2 expansions, warnings none)
  [python] TDZ k=4 patched: vs TDZ-of-exact 4.282e-05 (9.6 s, 2 expansions, warnings none)
  [3] TDZ k=0 patched: vs TDZ-of-exact 2.865e-05 (10.8 s, 2 expansions, warnings none)
  [3] TDZ k=4 patched: vs TDZ-of-exact 4.282e-05 (11.8 s, 2 expansions, warnings none)
(c) TDVP_CBE steps from b = Cdag_0|GS>, with and without the start expansion
  [python] CBE, expansion False: max|C(t)-exact| 7.652e-01, bonds at the end [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
  [python] CBE, expansion True: max|C(t)-exact| 1.645e-07, bonds at the end [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
  [3] CBE, expansion False: max|C(t)-exact| 7.652e-01, bonds at the end [1, 2, 4, 8, 16, 32, 32, 16, 8, 4, 2]
  [3] CBE, expansion True: max|C(t)-exact| 1.659e-07, bonds at the end [2, 4, 8, 16, 28, 40, 32, 16, 8, 4, 2]
(d) cost on the 8-site Hubbard chain at the default maxm (64), python
  k=0: unpatched 7.903e-01 (53.4 s), patched 4.593e-04 (68.2 s, 2 expansions, warnings none); max|patched-unpatched| 1.8e-01
  k=8: unpatched 1.164e-04 (66.7 s), patched 1.103e-04 (66.7 s, 2 expansions, warnings none); max|patched-unpatched| 2.9e-06
```

### 3. After one KPM with `kpm_energy_truncate=True` the "python" session keeps the flag: every later sketched operation runs the deterministic route 10 times slower, and a later KPM in a sector runs truncated with its warning gone, 0.56 of the peak off ED and silent

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `auto-dispatch`

**Status**: FIXED in 0a7fa113. `kpmdmrg` pushes False in a `finally`
after the KPM call that pushed True, so the session never holds the flag
outside that call. NUMBERS CHANGE only for a caller who ran an
energy-truncated KPM before another operation on "python": the later
operation takes `"auto"` again (`<gs|HH|gs>` 22.862041711132 becomes
22.862041683432 on the chain above), and a later sector KPM is the one
of a fresh chain, with its warning
(`tests/test_audit_2026_12_18b_session.py::test_a_sector_kpm_after_an_energy_truncated_one_is_the_fresh_one`).

**Where**: `src/dmrgpy/kpmdmrg.py:325` (`_sync_kpm_energy_truncation`,
the only place that pushes True), `src/dmrgpy/pyitensor/chain.py`
(`_takes_sketch` reads `self.kpm_energy_truncate`),
`src/dmrgpy/kpmsector.py:320` (`_mps_moments` calls the session's
`general_kpm` without pushing the flag).

`kpmdmrg` pushes the chain's `kpm_energy_truncate` to the session at the
entry of a KPM and never takes it back. On "python" the session reads it
in `_takes_sketch`, for every apply, sum, product, `residual_norm`, the
GSE and the CLIK residuals. So after one energy-truncated KPM, with the
chain flag set back to False, every such operation takes the
deterministic route: the bits of `"deterministic"` and its time, 0.183 s
against 0.0175 s for `H*wf` at 14 sites with couplings of range 4 and
`maxm=32`. The flag stays until the next KPM through `kpmdmrg`, which
pushes the chain's value again.

A charged-pair KPM in a conserved sector goes through `kpmsector`, which
does not push the flag. It then runs with the energy truncation on
(4.02 s against 0.75 s), `kpm_doubling_gap` is None, and the doubling
check that names `kpmmaxm` is skipped. On a 10-site t-V chain at Nf=5,
pair (C4, Cdag4), a fresh chain warns at every `kpmmaxm` from 5 to 12;
with the stale flag the result is 0.56 to 2.1e-3 of the peak off ED
with no warning at all. v3 keeps the truncation in a separate method
and is not affected.

The tests pass because no test runs another operation after an
energy-truncated KPM; the numbers of the first half are those of
`"deterministic"`, so no accuracy check sees them.

**Expected**: the flag of a KPM call holds for that call only.

Repro (the reviewer's):

```python
"""Review of C2: the kpm_energy_truncate flag left on the "python" session.
(A) the hunter's measurement: A*wf after an energy-truncated KPM with the
chain flag reset, its value against auto and deterministic, and its time.
(B) the sequence that could change a number: a sector, an in-sector KPM
with the energy truncation, the chain flag reset, then a KPM of a charged
pair, which kpmsector sends to the session's general_kpm without a push of
the flag. Against a fresh chain and against ED."""
import sys, time, warnings
import numpy as np
from dmrgpy import spinchain, fermionchain

np.set_printoptions(linewidth=200)


def med(f, rep=5):
    ts, out = [], None
    for _ in range(rep):
        t0 = time.perf_counter(); out = f(); ts.append(time.perf_counter()-t0)
    return out, float(np.median(ts))


print("=== (A) python, 14 sites, couplings of range 4, maxm 32")
n, R = 14, 4
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
h = sum((j-i)**-1.5*(sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] + 0.6*sc.Sz[i]*sc.Sz[j])
        for i in range(n) for j in range(i+1, min(n, i+R+1)))
sc.set_hamiltonian(h)
sc.maxm, sc.nsweeps, sc.kpmmaxm = 32, 8, 16
sc.gs_energy()
gs = sc.get_gs()


def fp(label):
    y, t = med(lambda: h*gs)
    print("  %-46s chain %-13s session flag %-5s <gs|HH|gs> %.13f  t(H*wf) %.4f s"
          % (label, sc.compress_method, sc._session.kpm_energy_truncate, y.dot(y).real, t))
    sys.stdout.flush()


kw = dict(name=(sc.Sz[3], sc.Sz[3]), es=np.linspace(0, 3, 20), delta=0.5, submode="KPM")
fp("fresh")
sc.compress_method = "deterministic"; fp("fresh, deterministic"); sc.compress_method = "auto"
sc.kpm_energy_truncate = True
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    sc.get_dynamical_correlator(**kw)
sc.kpm_energy_truncate = False
fp("after KPM(energy truncation), chain flag reset")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    sc.get_dynamical_correlator(**kw)
fp("after one plain KPM")

print("=== (B) python, spinless t-V chain, 8 sites, Nf=3")


def tv(version):
    m = 8
    fc = fermionchain.Fermionic_Chain(m, itensor_version=version)
    hh = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]) for i in range(m-1))
    hh = hh + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(m-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(hh)
    fc.maxm, fc.nsweeps, fc.kpmmaxm = 40, 10, 40
    fc.set_conserved_sector(Nf=3)
    return fc


ES = np.linspace(-2.0, 8.0, 401)
charged = lambda fc: dict(name=(fc.C[2], fc.Cdag[5]), es=ES, delta=0.15, submode="KPM")
neutral = lambda fc: dict(name=(fc.N[3], fc.N[3]), es=ES, delta=0.15, submode="KPM")

ref = tv("python")
_, ed = ref.get_dynamical_correlator(mode="ED", **charged(ref))
ed = np.asarray(ed)
peak = np.max(np.abs(ed))

curves = {}
for label in ("fresh", "after truncated KPM, flag reset"):
    fc = tv("python")
    fc.gs_energy()
    if label != "fresh":
        fc.kpm_energy_truncate = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fc.get_dynamical_correlator(**neutral(fc))
        fc.kpm_energy_truncate = False
    before = fc._session.kpm_energy_truncate
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        t0 = time.perf_counter()
        _, y = fc.get_dynamical_correlator(**charged(fc))
        t = time.perf_counter() - t0
    y = np.asarray(y)
    curves[label] = y
    print("  %-34s session flag before %-5s after %-5s | max|y-ED|/peak %.2e | %.2f s | warnings %s"
          % (label, before, fc._session.kpm_energy_truncate,
             np.max(np.abs(y-ed))/peak, t, [str(q.message)[:120] for q in w] or "none"))
    sys.stdout.flush()
d = np.max(np.abs(curves["fresh"]-curves["after truncated KPM, flag reset"]))/peak
print("  max|fresh - after|/peak %.2e" % d)
```

Observed:

```
=== (A) python, 14 sites, couplings of range 4, maxm 32
  fresh                                          chain auto          session flag False <gs|HH|gs> 22.8620416834297  t(H*wf) 0.0175 s
  fresh, deterministic                           chain deterministic session flag False <gs|HH|gs> 22.8620417111302  t(H*wf) 0.1828 s
  after KPM(energy truncation), chain flag reset chain auto          session flag True  <gs|HH|gs> 22.8620417111302  t(H*wf) 0.1827 s
  after one plain KPM                            chain auto          session flag False <gs|HH|gs> 22.8620416834297  t(H*wf) 0.0159 s
=== (B) python, spinless t-V chain, 8 sites, Nf=3
  fresh                              session flag before False after False | max|y-ED|/peak 9.66e-14 | 0.75 s | warnings none
  after truncated KPM, flag reset    session flag before True  after True  | max|y-ED|/peak 1.30e-11 | 4.02 s | warnings none
  max|fresh - after|/peak 1.30e-11
```

The scan over `kpmmaxm` is part (b) of the script of finding 1
(`r9_final.py`); its lines:

```
C2: t-V chain 10 sites, Nf=5, charged autocorrelator (C4, Cdag4), python
  kpmmaxm= 5 | fresh: err 4.6e-01 warns ['doubling'] | stale: err 5.6e-01 warns none
  kpmmaxm= 6 | fresh: err 3.1e-01 warns ['doubling'] | stale: err 3.4e-01 warns none
  kpmmaxm= 7 | fresh: err 1.6e-01 warns ['doubling'] | stale: err 1.9e-01 warns none
  kpmmaxm= 8 | fresh: err 2.6e-02 warns ['doubling'] | stale: err 2.7e-02 warns none
  kpmmaxm=10 | fresh: err 8.2e-03 warns ['doubling'] | stale: err 1.0e-02 warns none
  kpmmaxm=12 | fresh: err 1.8e-03 warns ['doubling'] | stale: err 2.1e-03 warns none
  kpmmaxm=16 | fresh: err 2.0e-05 warns none | stale: err 2.0e-05 warns none
```

**Reviewer (CONFIRMED, NARROWED)**: the hunter's "route and speed only"
and "until the next plain KPM" are struck. The stale flag also runs the
energy truncation in a later sector KPM that the caller ran without it,
and removes its warning; it is reset by any KPM through `kpmdmrg`
(a correlator, or `get_distribution`'s general KPM), not by `kpmsector`.
Where nothing is truncated the curve moves by 1.3e-11.

**Suggested fix**: scope the flag to the call, with a `finally` that
pushes False after `kpmdmrg.py:325`, or pass it as an argument of the
session's KPM entries. Keep the test in `_takes_sketch`: `_chebyshev_step`
reaches it through `_apply_mpo_with`, and dropping it would sketch the
applies inside the energy-truncated recursion.

### 4. The NH-DMRG certificate is formed with H psi and the sum truncated at `maxm`: it reads 2.5 to 21 times low, and pairs whose true residual is 1.6 to 14 times `tol` pass with no warning

`bug` &middot; severity **LOW to MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `truncated-residuals`

**Status**: FIXED in 2a933f3f and 643874ee (the split, the author's
pick). The certificate of truncated MPS arithmetic still drives the
retry break of `nhdmrg()` and the route test of the imaginary-time
route. The exact residual (`nhdmrg.measure_exact`, through
`mpsalgebra.residual_norm_untruncated`, once per solve) sets every
verdict: `_nh_last_residual`, the backward errors of the choice when
both routes miss, `_gs_unconverged` and the warning, which names `maxm`.
`nhdmrg_generalized` applies H - lambda A once, untruncated. `tol=None`
is max(1e-4, 5 sqrt(cutoff)) (`NH_CERT_CUTOFF_FACTOR`): a pair that
`maxm` does not limit keeps an exact residual of 0.7 to 1.6 sqrt(cutoff)
from 10 to 30 sites, and the factor 30 of the excited-state check let
the 8-site `maxm=8` pair (8.6 tol) pass silently from a cutoff of 1e-9.
NUMBERS CHANGE: when both routes miss, the pair of smaller exact
backward error is kept; on 10 sites at `maxm=12` (v3 and "python")
`gs_energy()` gave -4.2214240 (the imaginary-time pair, 3e-7 from ED)
and gives -4.2214217 (the NH-DMRG pair, 2.0e-6 from ED), the two
backward errors 1.2% apart; it warns before and after. The stored
certificate on 12 sites at `maxm=12` goes from 7.5e-5 (silent) to
1.10e-3, equal to the dense residual, with a warning. The extra cost is
0.05% to 0.5% of a `gs_energy()`. `julia_live` takes the same code; it
was checked by a smoke run only
(`tests/test_audit_2026_12_18b_nhcert.py`).

**Where**: `src/dmrgpy/nhdmrg.py:95-111` (`_measure`),
`src/dmrgpy/nhdmrg.py:451-457` (`nhdmrg_generalized`),
`src/dmrgpy/nhlevels.py:336` (`gs_energy_imaginary_time`, the default
non-Hermitian `gs_energy()` on v3 and "python"), `src/dmrgpy/nhdmrg.py:601`
(`store_nh_pair` sets `_gs_unconverged`).

`_measure` forms `Hc*psir - E*psir` and `Hcd*psil - E^* psil` with MPS
products and sums truncated at the chain's `maxm` and cutoff, so the
two-sided certificate sees only the part of the residual that survives
that truncation. `nhdmrg_generalized` does the same with three truncated
operations. The certificate decides the retry break and the warning of
`nhdmrg()`, the route and the stored `_nh_last_residual` of the default
non-Hermitian `gs_energy()`, `backward_error`, and `_gs_unconverged`.
`excited._measure_nh_residuals` already uses
`mpsalgebra.residual_norm_untruncated`.

Where `maxm` limits the pair, the certificate reads low against the
dense residual of the same pair: 2.5 to 21 times on the Heisenberg chain
with 0.3i Sz_0, 1 to 6 times on an interacting Hatano-Nelson chain and
on a PT-symmetric XX chain, once high (0.8). On the first family, pairs
pass with no warning of any category while their true relative residual
is 1.6 to 14.2 times `tol`. The levels themselves are right (E is 6e-6
from ED at 12 sites, `maxm=12`); what is lost is the convergence
statement and the warning that names `maxm`, which the guide promises
(`docs/guide/non-hermitian.md`). On the other two families no decision
changed between `maxm=8` and 24.

The tests pass because they run at 4 to 10 sites with `maxm` 16 to 64,
where nothing truncates.

**Expected**: the certificate is the residual of the pair returned, as
`excited.py` measures it.

Repro (the reviewer's; the pair is contracted to a dense vector from
`mps_site_arrays`, the basis map checked against `aMb` to 1e-15):

```python
"""Reviewer of candidate 1: the two-sided certificate that the public
non-Hermitian gs_energy() (or nhdmrg() directly) stores, against the
residual of the SAME pair formed densely: both MPS contracted to a
2^n vector from their site arrays, the ED matrix applied, nothing
truncated anywhere. Also residual_norm_untruncated as the hunter used.
Every warning category and the printed nhlevels warnings are counted.

args: model ver n route maxm[,maxm..] nsweeps runs
model: heis (Heisenberg + 0.3i Sz0), hn (interacting Hatano-Nelson in
spin language, g=0.1, V=1), pt (PT-symmetric XX chain, 0.3i (-1)^i Sz_i)
route: public (gs_energy()) or direct (nhdmrg())"""
import sys, io, time, warnings, contextlib, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from dmrgpy import spinchain
import dmrgpy.nhdmrg as fnh
from dmrgpy.mpsalgebra import residual_norm_untruncated

model, ver, n, route = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
maxms = [int(m) for m in sys.argv[5].split(",")]
nsweeps, runs = int(sys.argv[6]), int(sys.argv[7])
ver = int(ver) if ver in ("2", "3") else ver


def build(maxm):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=ver)
    h = 0
    if model == "heis":
        for i in range(n-1):
            h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.3j*sc.Sz[0]
    elif model == "hn":
        g, V = 0.1, 1.0
        for i in range(n-1):
            sp_i, sm_i = sc.Sx[i] + 1j*sc.Sy[i], sc.Sx[i] - 1j*sc.Sy[i]
            sp_j, sm_j = sc.Sx[i+1] + 1j*sc.Sy[i+1], sc.Sx[i+1] - 1j*sc.Sy[i+1]
            h = h + 0.5*(1+g)*sp_i*sm_j + 0.5*(1-g)*sm_i*sp_j + V*sc.Sz[i]*sc.Sz[i+1]
    elif model == "pt":
        for i in range(n-1):
            h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        for i in range(n):
            h = h + 0.3j*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = maxm, nsweeps
    return sc, h


def raw_vector(sc, psi):
    v = np.ones((1, 1), dtype=complex)
    for A in sc._session.mps_site_arrays(psi.cpp_handle):
        A = np.asarray(A)
        assert A.ndim == 3, A.shape
        v = np.einsum('sl,lpr->spr', v, A).reshape(-1, A.shape[2])
    return v[:, 0]


def mapped(v, rev, flip):
    t = v.reshape((2,)*n)
    if flip: t = t[(slice(None, None, -1),)*n]
    if rev: t = t.transpose(list(range(n))[::-1])
    return t.reshape(-1)


def ed(sc, op): return sp.csr_matrix(sc.get_ED_obj().get_operator(op))


ref = None
mapping = None
for maxm in maxms:
    for run in range(runs):
        sc, h = build(maxm)
        if ref is None:
            M = ed(sc, h)
            Md = M.conj().T.tocsr()
            try:
                low = sla.eigs(M, k=4, which="SR", tol=1e-12, maxiter=200000,
                               return_eigenvectors=False)
                low = np.array(sorted(low, key=lambda z: (z.real, z.imag)))
            except Exception as e:
                low = np.array([np.nan])
            obs = [ed(sc, sc.Sz[0]), ed(sc, sc.Sz[n-1]), ed(sc, sc.Sx[0]*sc.Sy[1])]
            ref = True
        np.random.seed(100 + run)
        out = io.StringIO()
        t0 = time.time()
        with warnings.catch_warnings(record=True) as w, contextlib.redirect_stdout(out):
            warnings.simplefilter("always")
            if route == "public":
                E = sc.gs_energy()
                psil, wf0 = sc.nh_left_wf, sc.wf0
                psir = wf0*(1./psil.dot(wf0))
                stored = sc._nh_last_residual[0]
            else:
                E, psil, psir = fnh.nhdmrg(sc, h)
                stored = sc._nh_last_residual[0]
        t = time.time() - t0
        cats = sorted(set(x.category.__name__ for x in w))
        printed = [l for l in out.getvalue().splitlines() if "arning" in l]
        Hc, Hcd, up, rscale, e_id = fnh.certificate_scales(h)
        den = up*(rscale + abs(E - e_id))
        cert = fnh._measure(Hc, Hcd, up, rscale, e_id, E, psil, psir)[0]
        eu = E*up
        rr = residual_norm_untruncated(sc, Hc, psir, eu*psir)
        rl = residual_norm_untruncated(sc, Hcd, psil, np.conj(eu)*psil)
        unt = max(rr, rl)/den
        # dense: fix the basis map once, on this pair, by observables
        vr0, vl0 = raw_vector(sc, psir), raw_vector(sc, psil)
        targets = [psir.aMb(sc.Sz[0], psir), psir.aMb(sc.Sz[n-1], psir),
                   psir.aMb(sc.Sx[0]*sc.Sy[1], psir), psil.aMb(h, psir)]
        best = None
        for rev, flip in itertools.product((False, True), (False, True)):
            vr, vl = mapped(vr0, rev, flip), mapped(vl0, rev, flip)
            got = [np.vdot(vr, O @ vr) for O in obs] + [np.vdot(vl, M @ vr)]
            mis = max(abs(a - b) for a, b in zip(got, targets))
            if best is None or mis < best[0]: best = (mis, rev, flip, vr, vl)
        mis, rev, flip, vr, vl = best
        nrm_mis = abs(np.vdot(vr, vr) - psir.dot(psir))
        dr = np.linalg.norm(M @ vr - E*vr)
        dl = np.linalg.norm(Md @ vl - np.conj(E)*vl)
        dense = max(dr, dl)/(rscale + abs(E - e_id))
        dist = np.min(abs(low - E)) if np.all(np.isfinite(low)) else np.nan
        print("%s %s n=%d %s maxm=%d nsweeps=%d run=%d: |E-ED nearest SR|=%.2e "
              "(E=%.8f%+.8fj) | stored=%.3e recomputed=%.3e untruncated=%.3e "
              "DENSE=%.3e dense/tol=%.1f ratio dense/stored=%.1f | map rev=%s flip=%s "
              "obs mismatch %.1e norm mismatch %.1e | warnings %d %s printed %d %s (%.0f s)"
              % (model, ver, n, route, maxm, nsweeps, run, dist, E.real, E.imag,
                 stored, cert, unt, dense, dense/1e-4, dense/stored, rev, flip, mis,
                 nrm_mis, len(w), cats, len(printed), printed[:1], t), flush=True)
print("ED levels of smallest real part:", np.round(low, 8))
```

Run as:

```bash
import subprocess, sys
for cmd in (["r1_dense.py", "heis", "3", "12", "public", "64,12", "15", "2"],
            ["r1_dense.py", "heis", "python", "12", "public", "12", "15", "2"],
            ["r1_dense.py", "heis", "3", "12", "public", "12,14", "40", "1"],
            ["r1_dense.py", "heis", "3", "14", "direct", "12", "8", "1"]):
    subprocess.run([sys.executable, *cmd], check=False)
```
```bash
import subprocess, sys
for cmd in (["r1_dense.py", "hn", "3", "12", "public", "8,10,12,16", "15", "1"],
            ["r1_dense.py", "hn", "python", "12", "public", "8,10,12", "15", "1"],
            ["r1_dense.py", "pt", "3", "12", "public", "8,10,12,16", "15", "1"],
            ["r1_dense.py", "pt", "python", "12", "public", "8,10,12", "15", "1"]):
    subprocess.run([sys.executable, *cmd], check=False)
```

Observed:

```
heis 3 n=12 public maxm=64 nsweeps=15 run=0: |E-ED nearest SR|=1.70e-11 (E=-5.10410757-0.00000000j) | stored=4.448e-07 recomputed=4.448e-07 untruncated=9.342e-07 DENSE=9.343e-07 dense/tol=0.0 ratio dense/stored=2.1 | map rev=True flip=True obs mismatch 1.0e-15 norm mismatch 1.1e-16 | warnings 0 [] printed 0 [] (12 s)
heis 3 n=12 public maxm=64 nsweeps=15 run=1: |E-ED nearest SR|=1.71e-11 (E=-5.10410757+0.00000000j) | stored=4.448e-07 recomputed=4.448e-07 untruncated=9.342e-07 DENSE=9.343e-07 dense/tol=0.0 ratio dense/stored=2.1 | map rev=True flip=True obs mismatch 1.3e-15 norm mismatch 1.1e-15 | warnings 0 [] printed 0 [] (12 s)
heis 3 n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=6.06e-06 (E=-5.10410151+0.00000000j) | stored=7.486e-05 recomputed=7.486e-05 untruncated=1.101e-03 DENSE=1.101e-03 dense/tol=11.0 ratio dense/stored=14.7 | map rev=True flip=True obs mismatch 1.0e-15 norm mismatch 4.5e-16 | warnings 0 [] printed 0 [] (14 s)
heis 3 n=12 public maxm=12 nsweeps=15 run=1: |E-ED nearest SR|=6.06e-06 (E=-5.10410151+0.00000000j) | stored=7.486e-05 recomputed=7.486e-05 untruncated=1.101e-03 DENSE=1.101e-03 dense/tol=11.0 ratio dense/stored=14.7 | map rev=True flip=True obs mismatch 2.3e-15 norm mismatch 8.9e-16 | warnings 0 [] printed 0 [] (14 s)
ED levels of smallest real part: [-5.10410757+0.j         -4.85698572+0.j         -4.84127641+0.07899401j
 -4.84127641-0.07899401j]
heis python n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=6.06e-06 (E=-5.10410151-0.00000000j) | stored=7.613e-05 recomputed=7.613e-05 untruncated=1.101e-03 DENSE=1.101e-03 dense/tol=11.0 ratio dense/stored=14.5 | map rev=True flip=True obs mismatch 1.7e-15 norm mismatch 1.6e-15 | warnings 0 [] printed 0 [] (11 s)
heis python n=12 public maxm=12 nsweeps=15 run=1: |E-ED nearest SR|=6.06e-06 (E=-5.10410151-0.00000000j) | stored=7.613e-05 recomputed=7.613e-05 untruncated=1.101e-03 DENSE=1.101e-03 dense/tol=11.0 ratio dense/stored=14.5 | map rev=True flip=True obs mismatch 2.1e-15 norm mismatch 8.9e-16 | warnings 0 [] printed 0 [] (11 s)
ED levels of smallest real part: [-5.10410757-0.j         -4.85698572-0.j         -4.84127641+0.07899401j
 -4.84127641-0.07899401j]
heis 3 n=12 public maxm=12 nsweeps=40 run=0: |E-ED nearest SR|=6.06e-06 (E=-5.10410151+0.00000000j) | stored=7.486e-05 recomputed=7.486e-05 untruncated=1.101e-03 DENSE=1.101e-03 dense/tol=11.0 ratio dense/stored=14.7 | map rev=True flip=True obs mismatch 1.8e-15 norm mismatch 2.5e-16 | warnings 0 [] printed 0 [] (21 s)
heis 3 n=12 public maxm=14 nsweeps=40 run=0: |E-ED nearest SR|=1.70e-06 (E=-5.10410587+0.00000000j) | stored=3.544e-05 recomputed=3.544e-05 untruncated=7.338e-04 DENSE=7.338e-04 dense/tol=7.3 ratio dense/stored=20.7 | map rev=True flip=True obs mismatch 2.7e-15 norm mismatch 3.1e-16 | warnings 0 [] printed 0 [] (23 s)
ED levels of smallest real part: [-5.10410757+0.j         -4.85698572+0.j         -4.84127641-0.07899401j
 -4.84127641+0.07899401j]
heis 3 n=14 direct maxm=12 nsweeps=8 run=0: |E-ED nearest SR|=1.37e-05 (E=-5.98760440-0.00000000j) | stored=9.654e-05 recomputed=9.654e-05 untruncated=1.418e-03 DENSE=1.418e-03 dense/tol=14.2 ratio dense/stored=14.7 | map rev=True flip=True obs mismatch 1.5e-14 norm mismatch 1.1e-15 | warnings 0 [] printed 0 [] (4 s)
ED levels of smallest real part: [-5.98761809-0.j         -5.77322165+0.j         -5.75848669-0.07255354j
 -5.75848669+0.07255354j]
```
```
hn 3 n=12 public maxm=8 nsweeps=15 run=0: |E-ED nearest SR|=1.18e-04 (E=-5.12479458+0.00000032j) | stored=4.321e-04 recomputed=4.321e-04 untruncated=2.510e-03 DENSE=2.510e-03 dense/tol=25.1 ratio dense/stored=5.8 | map rev=True flip=True obs mismatch 9.1e-16 norm mismatch 3.3e-17 | warnings 2 ['RuntimeWarning'] printed 0 [] (24 s)
hn 3 n=12 public maxm=10 nsweeps=15 run=0: |E-ED nearest SR|=7.53e-05 (E=-5.12483725+0.00000021j) | stored=6.589e-04 recomputed=6.589e-04 untruncated=1.569e-03 DENSE=1.569e-03 dense/tol=15.7 ratio dense/stored=2.4 | map rev=True flip=True obs mismatch 1.1e-15 norm mismatch 2.4e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (28 s)
hn 3 n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=2.87e-05 (E=-5.12488377+0.00000009j) | stored=3.473e-04 recomputed=3.473e-04 untruncated=8.418e-04 DENSE=8.419e-04 dense/tol=8.4 ratio dense/stored=2.4 | map rev=True flip=True obs mismatch 2.1e-15 norm mismatch 2.4e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (31 s)
hn 3 n=12 public maxm=16 nsweeps=15 run=0: |E-ED nearest SR|=9.18e-07 (E=-5.12491158+0.00000000j) | stored=1.785e-04 recomputed=1.785e-04 untruncated=1.461e-04 DENSE=1.462e-04 dense/tol=1.5 ratio dense/stored=0.8 | map rev=True flip=True obs mismatch 9.1e-16 norm mismatch 4.4e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (34 s)
ED levels of smallest real part: [-5.1249125 +0.j -4.84574669-0.j -4.8444904 -0.j -4.8444904 -0.j]
hn python n=12 public maxm=8 nsweeps=15 run=0: |E-ED nearest SR|=1.22e-04 (E=-5.12479077-0.00000004j) | stored=4.312e-04 recomputed=4.312e-04 untruncated=2.510e-03 DENSE=2.510e-03 dense/tol=25.1 ratio dense/stored=5.8 | map rev=True flip=True obs mismatch 1.8e-15 norm mismatch 1.1e-15 | warnings 2 ['RuntimeWarning'] printed 0 [] (13 s)
hn python n=12 public maxm=10 nsweeps=15 run=0: |E-ED nearest SR|=7.83e-05 (E=-5.12483418-0.00000012j) | stored=6.519e-04 recomputed=6.519e-04 untruncated=1.566e-03 DENSE=1.566e-03 dense/tol=15.7 ratio dense/stored=2.4 | map rev=True flip=True obs mismatch 7.2e-15 norm mismatch 8.9e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (15 s)
hn python n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=2.88e-05 (E=-5.12488369+0.00000003j) | stored=3.050e-04 recomputed=3.050e-04 untruncated=8.408e-04 DENSE=8.409e-04 dense/tol=8.4 ratio dense/stored=2.8 | map rev=True flip=True obs mismatch 3.6e-15 norm mismatch 8.9e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (16 s)
ED levels of smallest real part: [-5.1249125 +0.j -4.84574669-0.j -4.8444904 +0.j -4.8444904 +0.j]
pt 3 n=12 public maxm=8 nsweeps=15 run=0: |E-ED nearest SR|=3.47e-03 (E=-3.11425329+0.27815294j) | stored=5.084e-02 recomputed=5.084e-02 untruncated=5.150e-02 DENSE=5.150e-02 dense/tol=515.0 ratio dense/stored=1.0 | map rev=True flip=True obs mismatch 3.4e-15 norm mismatch 5.6e-17 | warnings 1 ['RuntimeWarning'] printed 0 [] (30 s)
pt 3 n=12 public maxm=10 nsweeps=15 run=0: |E-ED nearest SR|=3.95e-05 (E=-3.11370130+0.00002743j) | stored=1.274e-03 recomputed=1.274e-03 untruncated=6.058e-03 DENSE=6.059e-03 dense/tol=60.6 ratio dense/stored=4.8 | map rev=True flip=True obs mismatch 2.7e-15 norm mismatch 3.3e-16 | warnings 1 ['RuntimeWarning'] printed 0 [] (33 s)
pt 3 n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=8.87e-06 (E=-3.11373715+0.27472461j) | stored=4.828e-04 recomputed=4.828e-04 untruncated=1.929e-03 DENSE=1.930e-03 dense/tol=19.3 ratio dense/stored=4.0 | map rev=True flip=True obs mismatch 3.1e-15 norm mismatch 5.6e-16 | warnings 1 ['RuntimeWarning'] printed 0 [] (41 s)
pt 3 n=12 public maxm=16 nsweeps=15 run=0: |E-ED nearest SR|=7.22e-07 (E=-3.11373009+0.27472034j) | stored=1.089e-04 recomputed=1.089e-04 untruncated=6.064e-04 DENSE=6.065e-04 dense/tol=6.1 ratio dense/stored=5.6 | map rev=True flip=True obs mismatch 9.0e-16 norm mismatch 1.8e-15 | warnings 1 ['RuntimeWarning'] printed 0 [] (42 s)
ED levels of smallest real part: [-3.11372977-0.j         -3.11372977-0.27471969j -3.11372977+0.27471969j
 -3.11372977-0.j        ]
pt python n=12 public maxm=8 nsweeps=15 run=0: |E-ED nearest SR|=2.76e-04 (E=-3.11369802-0.27499370j) | stored=2.155e-03 recomputed=2.155e-03 untruncated=9.820e-03 DENSE=9.821e-03 dense/tol=98.2 ratio dense/stored=4.6 | map rev=True flip=True obs mismatch 3.9e-15 norm mismatch 1.8e-15 | warnings 1 ['RuntimeWarning'] printed 0 [] (12 s)
pt python n=12 public maxm=10 nsweeps=15 run=0: |E-ED nearest SR|=2.79e-05 (E=-3.11375755+0.00000266j) | stored=1.631e-03 recomputed=1.631e-03 untruncated=8.425e-03 DENSE=8.427e-03 dense/tol=84.3 ratio dense/stored=5.2 | map rev=True flip=True obs mismatch 3.6e-15 norm mismatch 3.3e-16 | warnings 1 ['RuntimeWarning'] printed 0 [] (13 s)
pt python n=12 public maxm=12 nsweeps=15 run=0: |E-ED nearest SR|=8.87e-06 (E=-3.11373715+0.27472461j) | stored=4.618e-04 recomputed=4.618e-04 untruncated=1.929e-03 DENSE=1.930e-03 dense/tol=19.3 ratio dense/stored=4.2 | map rev=True flip=True obs mismatch 2.3e-15 norm mismatch 3.3e-16 | warnings 1 ['RuntimeWarning'] printed 0 [] (19 s)
ED levels of smallest real part: [-3.11372977-0.27471969j -3.11372977+0.27471969j -3.11372977+0.j
 -3.11372977+0.j        ]
```
```
pt 3 n=12 public maxm=20 nsweeps=15 run=0: |E-ED nearest SR|=1.91e-05 (E=-3.11372126+0.27470261j) | stored=4.411e-04 recomputed=4.411e-04 untruncated=4.713e-04 DENSE=4.714e-04 dense/tol=4.7 ratio dense/stored=1.1 | map rev=True flip=True obs mismatch 1.8e-15 norm mismatch 4.4e-16 | warnings 2 ['RuntimeWarning'] printed 0 [] (58 s)
pt 3 n=12 public maxm=24 nsweeps=15 run=0: |E-ED nearest SR|=2.40e-05 (E=-3.11375378-0.00000064j) | stored=3.736e-05 recomputed=3.736e-05 untruncated=5.609e-05 DENSE=5.609e-05 dense/tol=0.6 ratio dense/stored=1.5 | map rev=True flip=True obs mismatch 2.4e-15 norm mismatch 1.3e-15 | warnings 0 [] printed 0 [] (17 s)
ED levels of smallest real part: [-3.11372977-0.27471969j -3.11372977+0.27471969j -3.11372977+0.j
 -3.11372977+0.j        ]
hn 3 n=12 public maxm=20 nsweeps=15 run=0: |E-ED nearest SR|=1.26e-08 (E=-5.12491249+0.00000000j) | stored=8.356e-06 recomputed=8.356e-06 untruncated=2.831e-05 DENSE=2.832e-05 dense/tol=0.3 ratio dense/stored=3.4 | map rev=True flip=True obs mismatch 9.3e-16 norm mismatch 6.7e-16 | warnings 0 [] printed 0 [] (11 s)
hn 3 n=12 public maxm=24 nsweeps=15 run=0: |E-ED nearest SR|=1.54e-08 (E=-5.12491249+0.00000000j) | stored=3.646e-06 recomputed=3.646e-06 untruncated=1.090e-05 DENSE=1.090e-05 dense/tol=0.1 ratio dense/stored=3.0 | map rev=True flip=True obs mismatch 2.1e-15 norm mismatch 2.3e-16 | warnings 0 [] printed 0 [] (12 s)
ED levels of smallest real part: [-5.1249125 -0.j -4.84574669+0.j -4.8444904 +0.j -4.8444904 +0.j]
3 n=24 maxm=12 nsweeps=15 route=NH-DMRG fallback E=-10.41090437-0.00000001j | stored=1.792e-04 untruncated=2.585e-03 exact sum=2.585e-03 exact/tol=25.9 ratio=14.4 | warnings 1 ['RuntimeWarning'] printed 0 (113 s)
3 n=24 maxm=16 nsweeps=15 route=NH-DMRG fallback E=-10.41103085-0.00000117j | stored=1.190e-04 untruncated=6.010e-04 exact sum=6.011e-04 exact/tol=6.0 ratio=5.1 | warnings 2 ['RuntimeWarning'] printed 0 (119 s)
```

The generalized solve, A = 1 + 0.2 Sz_0, 12 sites, v3
(`r5_gen.py 3 12 10,12,14,16`):

```python
"""Reviewer of candidate 1, generalized route: the public
gs_energy_generalized(A) of Heisenberg + 0.3i Sz0 with A = 1 + 0.2 Sz0.
The certificate as nhdmrg_generalized forms it (three truncated
operations), the exact one (Hc - lu*A applied with nothing truncated),
and the dense residual ||H r - lam A r||, ||H^dag l - lam* A l|| of the
same pair (MPS contracted to a 2^n vector, ED matrices).
args: ver n maxm,..."""
import sys, time, warnings, itertools
import numpy as np
import scipy.sparse as sp
import dmrgpy.nhdmrg as fnh
from common import chain, exact_norm

ver, n = sys.argv[1], int(sys.argv[2])
maxms = [int(m) for m in sys.argv[3].split(",")]


def raw_vector(sc, psi):
    v = np.ones((1, 1), dtype=complex)
    for A_ in sc._session.mps_site_arrays(psi.cpp_handle):
        A_ = np.asarray(A_)
        assert A_.ndim == 3, A_.shape
        v = np.einsum('sl,lpr->spr', v, A_).reshape(-1, A_.shape[2])
    return v[:, 0]


def mapped(v, rev, flip):
    t = v.reshape((2,)*n)
    if flip: t = t[(slice(None, None, -1),)*n]
    if rev: t = t.transpose(list(range(n))[::-1])
    return t.reshape(-1)


ref = None
for maxm in maxms:
    sc, h = chain(n, maxm, ver)
    A = 1.0 + 0.2*sc.Sz[0]
    if ref is None:
        ed = lambda op: sp.csr_matrix(sc.get_ED_obj().get_operator(op))
        Hm, Am = ed(h), ed(A)
        ev = np.linalg.eigvals(np.linalg.solve(Am.toarray(), Hm.toarray()))
        ref = np.array(sorted(ev, key=lambda z: (z.real, z.imag)))
        obs = [ed(sc.Sz[0]), ed(sc.Sz[n-1]), ed(sc.Sx[0]*sc.Sy[1])]
    np.random.seed(3)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        sc.gs_energy_generalized(A)
    t = time.time() - t0
    lam = sc.lam_generalized
    psil, wf0 = sc.nh_left_wf, sc.wf0
    psir = wf0*(1./psil.dot(wf0))
    Hd = h.get_dagger()
    rscale, shift, a_scale = fnh._generalized_residual_scale(h.to_terms(), A.to_terms())
    up = fnh._unit_scale_up(fnh._max_abs_coef(h.to_terms()))
    Hc, Hcd = (h, Hd) if up == 1.0 else (up*h, up*Hd)
    lu = lam*up
    den = up*(rscale + abs(lam - shift)*a_scale)
    r = Hc*psir - lu*(A*psir)
    l = Hcd*psil - lu.conjugate()*(A*psil)
    cert = max(abs(r.dot(r))**0.5, abs(l.dot(l))**0.5)/den
    ex = max(exact_norm(sc, Hc - lu*A, psir), exact_norm(sc, Hcd - np.conj(lu)*A, psil))/den
    vr0, vl0 = raw_vector(sc, psir), raw_vector(sc, psil)
    targets = [psir.aMb(sc.Sz[0], psir), psir.aMb(sc.Sz[n-1], psir),
               psir.aMb(sc.Sx[0]*sc.Sy[1], psir), psil.aMb(h, psir)]
    best = None
    for rev, flip in itertools.product((False, True), (False, True)):
        vr, vl = mapped(vr0, rev, flip), mapped(vl0, rev, flip)
        got = [np.vdot(vr, O @ vr) for O in obs] + [np.vdot(vl, Hm @ vr)]
        mis = max(abs(a - b) for a, b in zip(got, targets))
        if best is None or mis < best[0]: best = (mis, vr, vl)
    mis, vr, vl = best
    dr = np.linalg.norm(Hm @ vr - lam*(Am @ vr))
    dl = np.linalg.norm(Hm.conj().T @ vl - np.conj(lam)*(Am @ vl))
    dense = max(dr, dl)/(rescale := (rscale + abs(lam - shift)*a_scale))
    print("%s n=%d maxm=%d |lam-ED|=%.2e | certificate=%.3e exact=%.3e DENSE=%.3e "
          "dense/tol=%.1f ratio=%.1f | map mismatch %.1e | warnings %d %s (%.0f s)"
          % (ver, n, maxm, abs(lam - ref[0]), cert, ex, dense, dense/1e-4, dense/cert,
             mis, len(w), sorted(set(x.category.__name__ for x in w)), t), flush=True)
print("ED generalized levels of smallest real part:", np.round(ref[:3], 8))
```

```
3 n=12 maxm=10 |lam-ED|=4.40e-06 | certificate=8.950e-05 exact=5.949e-04 DENSE=5.949e-04 dense/tol=5.9 ratio=6.6 | map mismatch 1.6e-15 | warnings 0 [] (4 s)
3 n=12 maxm=12 |lam-ED|=1.08e-06 | certificate=4.817e-05 exact=3.206e-04 DENSE=3.206e-04 dense/tol=3.2 ratio=6.7 | map mismatch 2.8e-15 | warnings 0 [] (4 s)
3 n=12 maxm=14 |lam-ED|=2.56e-07 | certificate=2.233e-05 exact=1.565e-04 DENSE=1.565e-04 dense/tol=1.6 ratio=7.0 | map mismatch 5.0e-16 | warnings 0 [] (5 s)
3 n=12 maxm=16 |lam-ED|=4.34e-08 | certificate=5.585e-06 exact=6.729e-05 DENSE=6.729e-05 dense/tol=0.7 ratio=12.0 | map mismatch 3.6e-15 | warnings 0 [] (5 s)
ED generalized levels of smallest real part: [-5.43918078-0.13761064j -5.25691779-0.1472675j  -5.02118505-0.11758558j]
```

**Reviewer (CONFIRMED, NARROWED)**: not a documented choice
(`.claude/rules/session.md` says a variance is never read off a
truncated H|psi>, and `check_bicgstab` and the excited states measure
untruncated). The exact residual agrees with the dense one to 4 digits
in every run; 15 and 40 sweeps give the same digits, so this is a `maxm`
floor. Struck: "5 to 20 times low" as a general size, "1.6 to 16 times
tol" (15.9 tol warned), "3 of 3 runs" (every start lands on the same
`maxm` fixed point, so they are not independent draws), and the sub-claim
on the Gram matrices of `nhlevels._rayleigh_ritz`, which reads low or
high (0.5 to 10.6 times) and changed a decision once; it is under "New
leads".

**Suggested fix**: `residual_norm_untruncated` with the chain passed
explicitly (a `julia_live` MPS carries a light `MBO`). It costs 8 to 16
times the truncated certificate, 0.5% of a public `gs_energy()` at 30
sites. Using it everywhere has a second cost: every redraw lands on the
same `maxm` fixed point, so a `maxm`-limited run burns all `ntries` (31 s
against 14 s at 12 sites), and the imaginary-time route falls back to
NH-DMRG for nothing (113 to 156 s against 53 s at 24 sites). The
alternative is a split: the truncated residual keeps the retry break and
the routing, and the exact one feeds the stored certificate,
`backward_error`, `_gs_unconverged` and the warning. Above a cutoff of
about 1e-11 the floor of `excited.py` (`NH_EXCITED_CUTOFF_FACTOR` times
sqrt(cutoff)) is needed. `test_audit_2026_11_15_nh` asserts on the
truncated residual.

### 5. Every sketched operation draws seed 0, so the Taylor anneal of `Thermal_Spin_Chain` reuses one draw at all its applies: where `maxm` cuts, the thermal energy ends 1.4 to 1.8 times further from ED than with `"deterministic"`, silently

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED, NARROWED &middot; lens `sketch-seed`

**Status**: FIXED in 429b22e3 and 438332e1 (one generator per public
call, the author's pick). A public call that runs a sequence of sketched
operations seeds a generator with 0 at its start and carries it over
them (`sketchstream.py`; on "python" `Chain.begin_sketch_stream`, on v3
a `SketchStream` guard over a member generator); outside one, every
operation draws seed 0 as before, so a single `A*wf`, a public call and
a script repeat bit for bit. The calls that open one:
`Thermal_Spin_Chain`'s anneal, ROOTN's seed basis and each of its
resolvent passes, `exponential_apply`, `quench` and `evolve_and_measure`
(MPO routes) on both backends, and `TDVP_GSE` on v3. The norm readouts
of the CLIK certificate stay at seed 0. NUMBERS CHANGE: the Taylor
anneal on 10 spins at T = 0.05 (the chain above), energy minus ED at
`maxm=24`, 7.69e-4 to 5.10e-4 on "python" (1.60 to 1.06 times the
deterministic route) and 7.67e-4 to 5.18e-4 on v3 (1.45 to 0.98); at
`maxm=20` 2.30 to 1.09 and 1.45 to 0.85 times. ROOTN moves by about
1e-3 of the peak (10 spins, `maxm=16`, w = 1.0: 0.210196 to 0.210002 on
"python"), and the "python" MPO real-time route inside its truncation
error (`maxm=8`, TD, w = 0.4: 0.095436 to 0.093101). Left open: the
"python" `TDVP_GSE` expansion and TDZ on the MPO route still draw seed 0
at each step, and CLIK-MPS and a loop of `A*wf` written by the user take
no stream
(`tests/test_audit_2026_12_18b_sketch.py`).

**Where**: on "python", `src/dmrgpy/pyitensor/sketch.py::sketched_sum`
with `rng=None` and the `default_rng(0)` of `sketched_product`; on v3,
the local `std::mt19937_64 rng(0)` of `Chain::apply_mpo`
(`chain_session.h:8105` at 95492a59), of `sum_mps_weighted` (1976, the
one sum of ROOTN) and of `mult_mpo` (15051). The caller that matters is
`thermal.anneal`, which applies 8*nst factors one by one.

The sketch draws its random product states from a generator seeded with
0 at every call, so a single operation repeats exactly
(`docs/development.md` section 4.17 states it as a design choice: "The
seed is fixed, so a call repeats"). A recursion made of separate calls
then reuses one draw at every step. Where `maxm` cuts, the truncation
error of the sketch is correlated from one step to the next, while
independent draws would average it out. KPM avoids this by carrying one
generator over its recursion (`_kpm_moments` sets `self._sketch_rng`;
v3's KPM lambdas take `rng` by reference); the anneal, made of separate
calls, does not.

On "python" the anneal is always Taylor, so this is the default path.
On v3 the default reaches it where `auto_anneal_method` picks Taylor.
The numbers, J1-J2-J3 Heisenberg (1, 0.5, 0.25) against ED (Sz blocks
at 14 spins, checked against the dense ED at 10 spins to 2e-15):

| spins, `maxm`, T, backend | deterministic | code | carried generator |
|---|---|---|---|
| 10, 24, 0.05, "python", Taylor | 4.79e-4 | 7.69e-4 (1.60x) | 1.05 to 1.07x over 8 seeds |
| 10, 24, 0.05, "python", 8 fixed seeds | | 1.44 to 1.81x | |
| 10, 24, 0.05, XXZ with fields, "python" | 1.12e-3 | 1.17 to 1.74x (4 seeds) | 0.99 to 1.07x |
| 14, 40, 0.05, "python" | 5.43e-4 | 9.23e-4 (1.70x) | 1.06x |
| 10, 64, 0.05, "python", defaults | 1.57e-5 | 2.50e-5 (1.59x) | 1.07x |
| 14, 64, 0.1, "python", defaults | | 4.31e-4 | 3.53e-4 to 3.59e-4 (code 1.21x) |
| 14, 64, 0.05, "python", defaults | | 1.47e-4 | 1.01e-4 (code 1.46x) |
| 10, 24, 0.05, v3, default picks Taylor | 5.28e-4 | 7.67e-4 (1.45x) | |
| 14, 64, 0.1, v3, default picks Taylor | 3.35e-4 | 3.96e-4 (1.18x) | |
| 10, 24, 0.02 and 14, 64, 0.05, v3, default picks implicit | | 1.00x | |

A generator whose seed changes with the index of the call gives the
same as the carried one (1.045 to 1.067x), so the cause is the reuse of
one draw, not the value of the seed. The pass counts are the same in
every family, so only the draws change. `anneal()` has no certificate,
and the excess sits on top of a truncation error that is itself not
warned.

**Expected**: the error of the deterministic route, to within the
spread of independent draws (about 1.05x).

Repro: the reviewer's patch replaces `pyitensor.sketch.compress_sum` and
counts the calls; `fixed:0` reproduces the code bit for bit:

```python
"""Reviewer helpers: an ED of spin-1/2 chains (scipy, not dmrgpy) and a
patch of pyitensor.sketch.compress_sum that picks the generator per call:
  default  - the code (sketched_sum's default_rng(0) every call)
  fixed:s  - default_rng(s) again at every call
  carry:s  - one default_rng(s) carried over all calls of the run
  index:b  - default_rng(1000003*b + k), k the call index: fixed per call,
             different across calls, deterministic
  hash     - default_rng(hash of the input arrays): a pure function per call
It also counts the passes of _once (the size doublings)."""
import hashlib
import numpy as np
import scipy.sparse as sp
import dmrgpy.pyitensor.sketch as SK

_orig = SK.compress_sum
_orig_once = SK._once
STATE = {"mode": "default", "rng": None, "seed": 0, "calls": 0, "passes": 0}


def _hash_seed(terms):
    h = hashlib.blake2b(digest_size=8)
    for c, W, X in terms:
        h.update(np.asarray(c).tobytes())
        for x in X:
            h.update(np.ascontiguousarray(np.asarray(x)).tobytes())
    return int.from_bytes(h.digest(), "little")


def _patched(terms, maxdim, cutoff, rng, guess=None, xp=np):
    k = STATE["calls"]
    STATE["calls"] += 1
    m = STATE["mode"]
    if m == "carry":
        rng = STATE["rng"]
    elif m == "fixed":
        rng = np.random.default_rng(STATE["seed"])
    elif m == "index":
        rng = np.random.default_rng(1000003 * STATE["seed"] + k)
    elif m == "hash":
        rng = np.random.default_rng(_hash_seed(terms))
    return _orig(terms, maxdim, cutoff, rng, guess=guess, xp=xp)


def _once_counted(*a, **k):
    STATE["passes"] += 1
    return _orig_once(*a, **k)


SK.compress_sum = _patched
SK._once = _once_counted


def set_variant(variant):
    mode, seed = (variant.split(":") + ["0"])[:2]
    STATE.update(mode=mode, seed=int(seed), rng=np.random.default_rng(int(seed)),
                 calls=0, passes=0)
    return mode


sx = sp.csr_matrix(np.array([[0, 1], [1, 0]]) / 2.)
sy = sp.csr_matrix(np.array([[0, -1j], [1j, 0]]) / 2.)
sz = sp.csr_matrix(np.diag([0.5, -0.5]))


def site_op(o, i, n):
    return sp.kron(sp.kron(sp.identity(2 ** i), o), sp.identity(2 ** (n - i - 1))).tocsr()


def model_matrix(n, J, delta=1.0, hz=0.0, hx=0.0):
    """sum_r J_r sum_i (Sx Sx + Sy Sy + delta_r Sz Sz)(i,i+r) + hz Sz + hx Sx,
    delta applied to the first neighbours only"""
    H = sp.csr_matrix((2 ** n, 2 ** n), dtype=complex)
    for r, Jr in enumerate(J, start=1):
        d = delta if r == 1 else 1.0
        for i in range(n - r):
            for o, f in ((sx, 1.0), (sy, 1.0), (sz, d)):
                H = H + Jr * f * (site_op(o, i, n) @ site_op(o, i + r, n))
    for i in range(n):
        if hz: H = H + hz * site_op(sz, i, n)
        if hx: H = H + hx * site_op(sx, i, n)
    return H


def model_mo(S, n, J, delta=1.0, hz=0.0, hx=0.0):
    h = 0
    for r, Jr in enumerate(J, start=1):
        d = delta if r == 1 else 1.0
        for i in range(n - r):
            for k, f in ((0, 1.0), (1, 1.0), (2, d)):
                h = h + Jr * f * S[k][i] * S[k][i + r]
    for i in range(n):
        if hz: h = h + hz * S[2][i]
        if hx: h = h + hx * S[0][i]
    return h


def thermal_ed(H, T, C):
    w, U = np.linalg.eigh(H.toarray())
    p = np.exp(-(w - w.min()) / T)
    p /= p.sum()
    c = np.real(np.einsum("in,ij,jn->n", U.conj(), C.toarray(), U))
    return float(np.sum(p * w)), float(np.sum(p * c))


def thermal_ed_blocks(n, J, T, pair, delta=1.0):
    """The same thermal averages by Sz blocks (no field), for n up to 16"""
    def bit(s, i): return (s >> (n - 1 - i)) & 1
    E, Cs, ws = [], [], []
    for up in range(n + 1):
        basis = [s for s in range(2 ** n) if bin(s).count("1") == up]
        idx = {s: k for k, s in enumerate(basis)}
        D = len(basis)
        Hb = np.zeros((D, D))
        for k, s in enumerate(basis):
            for r, Jr in enumerate(J, start=1):
                d = delta if r == 1 else 1.0
                for i in range(n - r):
                    a, b = bit(s, i), bit(s, i + r)
                    Hb[k, k] += Jr * d * (0.25 if a == b else -0.25)
                    if a != b:
                        t = s ^ (1 << (n - 1 - i)) ^ (1 << (n - 1 - i - r))
                        Hb[idx[t], k] += Jr * 0.5
        w, U = np.linalg.eigh(Hb)
        cz = np.array([(0.5 - bit(s, pair[0])) * (0.5 - bit(s, pair[1])) for s in basis])
        ws.append(w); Cs.append((U ** 2).T @ cz)
    w = np.concatenate(ws); c = np.concatenate(Cs)
    p = np.exp(-(w - w.min()) / T); p /= p.sum()
    return float(np.sum(p * w)), float(np.sum(p * c))
```

```python
"""The Taylor anneal of Thermal_Spin_Chain against an independent ED, by
generator variant (common_r.py). Args: backend n maxm T delta hz hx
variants(comma) [anneal_method: taylor|default]"""
import sys, io, time, contextlib, warnings
import numpy as np
import common_r as cr
from dmrgpy import thermal

backend = sys.argv[1]
backend = backend if backend == "python" else int(backend)
n, maxm, T = int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
delta, hz, hx = float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
variants = sys.argv[8].split(",")
am = sys.argv[9] if len(sys.argv) > 9 else "taylor"
J = (1.0, 0.5, 0.25)
pair = (0, n // 2)
if n > 12 and hz == 0 and hx == 0:
    e_ed, c_ed = cr.thermal_ed_blocks(n, J, T, pair, delta)
else:
    H = cr.model_matrix(n, J, delta, hz, hx)
    C = cr.site_op(cr.sz, pair[0], n) @ cr.site_op(cr.sz, pair[1], n)
    e_ed, c_ed = cr.thermal_ed(H, T, C)
print("backend=%s n=%d maxm=%d T=%g J=%s delta=%g hz=%g hx=%g anneal_method=%s  ED: E=%.6f <Sz%d Sz%d>=%.6f"
      % (backend, n, maxm, T, J, delta, hz, hx, am, e_ed, pair[0], pair[1], c_ed), flush=True)

_auto = thermal.auto_anneal_method
PICK = {}
def _spy(*a, **k):
    r = _auto(*a, **k); PICK["m"] = r; return r
thermal.auto_anneal_method = _spy

res = {}
for v in variants:
    PICK.clear()
    np.random.seed(1)
    tc = thermal.Thermal_Spin_Chain(["S=1/2"] * n, itensor_version=backend)
    tc.MBChain.maxm, tc.MBChain.nsweeps = maxm, 10
    if am == "taylor":
        tc.anneal_method = "taylor"
    if v == "det":
        tc.MBChain.compress_method = "deterministic"
        cr.set_variant("default")
    else:
        cr.set_variant(v)
    h = cr.model_mo((tc.Sx, tc.Sy, tc.Sz), n, J, delta, hz, hx)
    tc.set_hamiltonian(h)
    tc.T = T
    t0 = time.time()
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = tc.get_gs()
    nrm = np.real(wf.dot(wf))
    e = np.real(tc.MBChain.aMb(wf, h, wf)) / nrm
    c = np.real(tc.MBChain.aMb(wf, tc.Sz[pair[0]] * tc.Sz[pair[1]], wf)) / nrm
    res[v] = (e - e_ed, c - c_ed)
    print("%-10s E-E_ED=%+.4e  C-C_ED=%+.4e  calls=%d passes=%d  picked=%s  %.1fs"
          % (v, e - e_ed, c - c_ed, cr.STATE["calls"], cr.STATE["passes"],
             PICK.get("m", "-"), time.time() - t0), flush=True)

if "det" in res:
    d = res["det"][0]
    print("det E error %.4e" % d)
    fams = {}
    for v, (e, c) in res.items():
        if v == "det": continue
        fams.setdefault(v.split(":")[0], []).append(e)
    for f, es in fams.items():
        es = np.array(es)
        print("%-8s n=%2d  E-E_ED mean %.4e std %.2e min %.4e max %.4e  ratio to det: mean %.3f range %.3f-%.3f  excess over det mean %.3e"
              % (f, len(es), es.mean(), es.std(), es.min(), es.max(), es.mean() / d,
                 es.min() / d, es.max() / d, es.mean() - d))
```

```python
import subprocess, sys
V = ("det,default," + ",".join("fixed:%d" % s for s in range(8)) + ","
     + ",".join("carry:%d" % s for s in range(8)) + ","
     + ",".join("index:%d" % s for s in range(8)) + ",hash")
subprocess.run([sys.executable, "thermal_r.py", "python", "10", "24", "0.05", "1", "0", "0", V], check=True)
```

Observed:

```
backend=python n=10 maxm=24 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=taylor  ED: E=-3.849641 <Sz0 Sz5>=-0.031054
det        E-E_ED=+4.7940e-04  C-C_ED=+2.3759e-04  calls=0 passes=0  picked=-  28.1s
default    E-E_ED=+7.6902e-04  C-C_ED=+3.2257e-04  calls=304 passes=306  picked=-  5.9s
fixed:0    E-E_ED=+7.6902e-04  C-C_ED=+3.2257e-04  calls=304 passes=306  picked=-  5.7s
fixed:1    E-E_ED=+7.1997e-04  C-C_ED=+2.3633e-04  calls=304 passes=306  picked=-  5.9s
fixed:2    E-E_ED=+7.0560e-04  C-C_ED=+2.9744e-04  calls=304 passes=306  picked=-  5.8s
fixed:3    E-E_ED=+8.6766e-04  C-C_ED=+3.2959e-04  calls=304 passes=306  picked=-  5.9s
fixed:4    E-E_ED=+7.3321e-04  C-C_ED=+3.2717e-04  calls=304 passes=306  picked=-  5.8s
fixed:5    E-E_ED=+6.9012e-04  C-C_ED=+3.0831e-04  calls=304 passes=306  picked=-  6.0s
fixed:6    E-E_ED=+7.3485e-04  C-C_ED=+2.7939e-04  calls=304 passes=306  picked=-  6.1s
fixed:7    E-E_ED=+7.9955e-04  C-C_ED=+1.2673e-04  calls=304 passes=306  picked=-  5.7s
carry:0    E-E_ED=+5.0945e-04  C-C_ED=+2.8826e-04  calls=304 passes=306  picked=-  5.6s
carry:1    E-E_ED=+5.0358e-04  C-C_ED=+2.9044e-04  calls=304 passes=306  picked=-  5.9s
carry:2    E-E_ED=+5.0580e-04  C-C_ED=+2.7694e-04  calls=304 passes=306  picked=-  5.9s
carry:3    E-E_ED=+5.1188e-04  C-C_ED=+2.5150e-04  calls=304 passes=306  picked=-  5.9s
carry:4    E-E_ED=+5.0468e-04  C-C_ED=+2.4679e-04  calls=304 passes=306  picked=-  5.9s
carry:5    E-E_ED=+5.0949e-04  C-C_ED=+2.4903e-04  calls=304 passes=306  picked=-  5.9s
carry:6    E-E_ED=+5.0310e-04  C-C_ED=+2.6988e-04  calls=304 passes=306  picked=-  5.9s
carry:7    E-E_ED=+5.0626e-04  C-C_ED=+2.4699e-04  calls=304 passes=306  picked=-  5.8s
index:0    E-E_ED=+5.0597e-04  C-C_ED=+2.7431e-04  calls=304 passes=306  picked=-  5.8s
index:1    E-E_ED=+5.0755e-04  C-C_ED=+3.0974e-04  calls=304 passes=306  picked=-  5.7s
index:2    E-E_ED=+5.0765e-04  C-C_ED=+2.6731e-04  calls=304 passes=306  picked=-  5.7s
index:3    E-E_ED=+5.0733e-04  C-C_ED=+2.8744e-04  calls=304 passes=306  picked=-  5.6s
index:4    E-E_ED=+5.0105e-04  C-C_ED=+2.8924e-04  calls=304 passes=306  picked=-  5.8s
index:5    E-E_ED=+5.1136e-04  C-C_ED=+2.5669e-04  calls=304 passes=306  picked=-  5.6s
index:6    E-E_ED=+5.0187e-04  C-C_ED=+2.6510e-04  calls=304 passes=306  picked=-  5.6s
index:7    E-E_ED=+5.0735e-04  C-C_ED=+2.7190e-04  calls=304 passes=306  picked=-  5.6s
hash       E-E_ED=+5.1153e-04  C-C_ED=+2.7445e-04  calls=304 passes=306  picked=-  5.7s
det E error 4.7940e-04
default  n= 1  E-E_ED mean 7.6902e-04 std 0.00e+00 min 7.6902e-04 max 7.6902e-04  ratio to det: mean 1.604 range 1.604-1.604  excess over det mean 2.896e-04
fixed    n= 8  E-E_ED mean 7.5250e-04 std 5.43e-05 min 6.9012e-04 max 8.6766e-04  ratio to det: mean 1.570 range 1.440-1.810  excess over det mean 2.731e-04
carry    n= 8  E-E_ED mean 5.0678e-04 std 2.96e-06 min 5.0310e-04 max 5.1188e-04  ratio to det: mean 1.057 range 1.049-1.068  excess over det mean 2.737e-05
index    n= 8  E-E_ED mean 5.0627e-04 std 3.13e-06 min 5.0105e-04 max 5.1136e-04  ratio to det: mean 1.056 range 1.045-1.067  excess over det mean 2.686e-05
hash     n= 1  E-E_ED mean 5.1153e-04 std 0.00e+00 min 5.1153e-04 max 5.1153e-04  ratio to det: mean 1.067 range 1.067-1.067  excess over det mean 3.213e-05
```

Another model, and the default path at 10 spins:

```python
import subprocess, sys
V = ("det," + ",".join("fixed:%d" % s for s in range(4)) + ","
     + ",".join("carry:%d" % s for s in range(4)) + "," + ",".join("index:%d" % s for s in range(4)))
# another model: XXZ delta=0.5 on first neighbours, J2, J3 Heisenberg, fields hz=0.2, hx=0.15
subprocess.run([sys.executable, "thermal_r.py", "python", "10", "24", "0.05", "0.5", "0.2", "0.15", V], check=True)
# the default path: anneal_method left at None, default maxm=64
subprocess.run([sys.executable, "thermal_r.py", "python", "10", "64", "0.05", "1", "0", "0",
                "det,default,carry:0,carry:1,index:0", "default"], check=True)
```

```
backend=python n=10 maxm=24 T=0.05 J=(1.0, 0.5, 0.25) delta=0.5 hz=0.2 hx=0.15 anneal_method=taylor  ED: E=-3.182532 <Sz0 Sz5>=-0.016808
det        E-E_ED=+1.1164e-03  C-C_ED=+3.4349e-04  calls=0 passes=0  picked=-  28.2s
fixed:0    E-E_ED=+1.5909e-03  C-C_ED=+3.6618e-04  calls=320 passes=322  picked=-  5.9s
fixed:1    E-E_ED=+1.5404e-03  C-C_ED=+3.8360e-04  calls=320 passes=322  picked=-  6.0s
fixed:2    E-E_ED=+1.3030e-03  C-C_ED=+3.4935e-04  calls=320 passes=322  picked=-  6.1s
fixed:3    E-E_ED=+1.9454e-03  C-C_ED=+5.2617e-04  calls=320 passes=322  picked=-  5.9s
carry:0    E-E_ED=+1.1936e-03  C-C_ED=+3.7725e-04  calls=320 passes=322  picked=-  6.0s
carry:1    E-E_ED=+1.1334e-03  C-C_ED=+3.5086e-04  calls=320 passes=322  picked=-  6.1s
carry:2    E-E_ED=+1.1040e-03  C-C_ED=+3.5231e-04  calls=320 passes=322  picked=-  6.3s
carry:3    E-E_ED=+1.1497e-03  C-C_ED=+3.3966e-04  calls=320 passes=322  picked=-  6.2s
index:0    E-E_ED=+1.1672e-03  C-C_ED=+3.6061e-04  calls=320 passes=322  picked=-  6.3s
index:1    E-E_ED=+1.1489e-03  C-C_ED=+3.3715e-04  calls=320 passes=322  picked=-  6.2s
index:2    E-E_ED=+1.1834e-03  C-C_ED=+3.4210e-04  calls=320 passes=322  picked=-  6.1s
index:3    E-E_ED=+1.1415e-03  C-C_ED=+3.7779e-04  calls=320 passes=322  picked=-  6.1s
det E error 1.1164e-03
fixed    n= 4  E-E_ED mean 1.5949e-03 std 2.30e-04 min 1.3030e-03 max 1.9454e-03  ratio to det: mean 1.429 range 1.167-1.743  excess over det mean 4.785e-04
carry    n= 4  E-E_ED mean 1.1452e-03 std 3.24e-05 min 1.1040e-03 max 1.1936e-03  ratio to det: mean 1.026 range 0.989-1.069  excess over det mean 2.874e-05
index    n= 4  E-E_ED mean 1.1602e-03 std 1.63e-05 min 1.1415e-03 max 1.1834e-03  ratio to det: mean 1.039 range 1.022-1.060  excess over det mean 4.382e-05
backend=python n=10 maxm=64 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-3.849641 <Sz0 Sz5>=-0.031054
det        E-E_ED=+1.5686e-05  C-C_ED=+8.0564e-06  calls=0 passes=0  picked=taylor  190.3s
default    E-E_ED=+2.4961e-05  C-C_ED=+9.0908e-06  calls=304 passes=307  picked=taylor  27.3s
carry:0    E-E_ED=+1.6674e-05  C-C_ED=+8.5387e-06  calls=304 passes=307  picked=taylor  27.0s
carry:1    E-E_ED=+1.6796e-05  C-C_ED=+8.6951e-06  calls=304 passes=307  picked=taylor  27.0s
index:0    E-E_ED=+1.6771e-05  C-C_ED=+8.9864e-06  calls=304 passes=307  picked=taylor  27.0s
det E error 1.5686e-05
default  n= 1  E-E_ED mean 2.4961e-05 std 0.00e+00 min 2.4961e-05 max 2.4961e-05  ratio to det: mean 1.591 range 1.591-1.591  excess over det mean 9.274e-06
carry    n= 2  E-E_ED mean 1.6735e-05 std 6.12e-08 min 1.6674e-05 max 1.6796e-05  ratio to det: mean 1.067 range 1.063-1.071  excess over det mean 1.049e-06
index    n= 1  E-E_ED mean 1.6771e-05 std 0.00e+00 min 1.6771e-05 max 1.6771e-05  ratio to det: mean 1.069 range 1.069-1.069  excess over det mean 1.085e-06
```

14 spins, `maxm=40` (with the block ED checked against the dense one):

```python
import subprocess, sys
import numpy as np
import common_r as cr
# block ED against dense ED at n=10 (sanity)
n, J, T, pair = 10, (1.0, 0.5, 0.25), 0.05, (0, 5)
H = cr.model_matrix(n, J); C = cr.site_op(cr.sz, 0, n) @ cr.site_op(cr.sz, 5, n)
print("ED check dense", cr.thermal_ed(H, T, C), "blocks", cr.thermal_ed_blocks(n, J, T, pair), flush=True)
V = "det,default,fixed:1,fixed:2,fixed:3,carry:0,carry:1,carry:2,index:0,index:1"
subprocess.run([sys.executable, "thermal_r.py", "python", "14", "40", "0.05", "1", "0", "0", V], check=True)
```

```
ED check dense (-3.8496408550017773, -0.03105419455457694) blocks (-3.8496408550017795, -0.031054194554577)
backend=python n=14 maxm=40 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=taylor  ED: E=-5.412411 <Sz0 Sz7>=-0.017265
det        E-E_ED=+5.4279e-04  C-C_ED=-2.2565e-04  calls=0 passes=0  picked=-  183.4s
default    E-E_ED=+9.2305e-04  C-C_ED=-1.1550e-04  calls=440 passes=442  picked=-  26.9s
fixed:1    E-E_ED=+9.2898e-04  C-C_ED=-1.6326e-05  calls=440 passes=442  picked=-  27.0s
fixed:2    E-E_ED=+8.0652e-04  C-C_ED=-1.0865e-04  calls=440 passes=442  picked=-  26.9s
fixed:3    E-E_ED=+8.5698e-04  C-C_ED=-4.1246e-06  calls=440 passes=442  picked=-  27.0s
carry:0    E-E_ED=+5.7398e-04  C-C_ED=-1.0048e-04  calls=440 passes=442  picked=-  26.9s
carry:1    E-E_ED=+5.7803e-04  C-C_ED=-1.1534e-04  calls=440 passes=442  picked=-  27.0s
carry:2    E-E_ED=+5.7845e-04  C-C_ED=-6.8889e-05  calls=440 passes=442  picked=-  26.9s
index:0    E-E_ED=+5.8068e-04  C-C_ED=-1.6550e-04  calls=440 passes=442  picked=-  26.9s
index:1    E-E_ED=+5.8241e-04  C-C_ED=-9.9950e-05  calls=440 passes=442  picked=-  27.0s
det E error 5.4279e-04
default  n= 1  E-E_ED mean 9.2305e-04 std 0.00e+00 min 9.2305e-04 max 9.2305e-04  ratio to det: mean 1.701 range 1.701-1.701  excess over det mean 3.803e-04
fixed    n= 3  E-E_ED mean 8.6416e-04 std 5.03e-05 min 8.0652e-04 max 9.2898e-04  ratio to det: mean 1.592 range 1.486-1.711  excess over det mean 3.214e-04
carry    n= 3  E-E_ED mean 5.7682e-04 std 2.02e-06 min 5.7398e-04 max 5.7845e-04  ratio to det: mean 1.063 range 1.057-1.066  excess over det mean 3.402e-05
index    n= 2  E-E_ED mean 5.8154e-04 std 8.66e-07 min 5.8068e-04 max 5.8241e-04  ratio to det: mean 1.071 range 1.070-1.073  excess over det mean 3.875e-05
```

v3, with the method the default picks:

```python
import subprocess, sys
# v3: what the default anneal_method picks where the hunter forced taylor, and auto against det
for T in ("0.05", "0.02"):
    subprocess.run([sys.executable, "thermal_r.py", "3", "10", "24", T, "1", "0", "0", "default,det", "default"], check=True)
# v3 at 14 spins: maxm 40 taylor, and the defaults (maxm 64, anneal_method None) at T=0.05 and 0.1
subprocess.run([sys.executable, "thermal_r.py", "3", "14", "40", "0.05", "1", "0", "0", "default,det,det"], check=True)
for T in ("0.05", "0.1"):
    subprocess.run([sys.executable, "thermal_r.py", "3", "14", "64", T, "1", "0", "0", "default,det", "default"], check=True)
```

```
backend=3 n=10 maxm=24 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-3.849641 <Sz0 Sz5>=-0.031054
default    E-E_ED=+7.6706e-04  C-C_ED=+1.9691e-04  calls=0 passes=0  picked=taylor  4.1s
det        E-E_ED=+5.2799e-04  C-C_ED=+2.7608e-04  calls=0 passes=0  picked=taylor  18.3s
det E error 5.2799e-04
default  n= 1  E-E_ED mean 7.6706e-04 std 0.00e+00 min 7.6706e-04 max 7.6706e-04  ratio to det: mean 1.453 range 1.453-1.453  excess over det mean 2.391e-04
backend=3 n=10 maxm=24 T=0.02 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-3.849887 <Sz0 Sz5>=-0.031073
default    E-E_ED=+5.0107e-04  C-C_ED=+2.0050e-04  calls=0 passes=0  picked=implicit  19.3s
det        E-E_ED=+5.0078e-04  C-C_ED=+1.9193e-04  calls=0 passes=0  picked=implicit  19.3s
det E error 5.0078e-04
default  n= 1  E-E_ED mean 5.0107e-04 std 0.00e+00 min 5.0107e-04 max 5.0107e-04  ratio to det: mean 1.001 range 1.001-1.001  excess over det mean 2.894e-07
backend=3 n=14 maxm=40 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=taylor  ED: E=-5.412411 <Sz0 Sz7>=-0.017265
default    E-E_ED=+8.4267e-04  C-C_ED=-1.5377e-05  calls=0 passes=0  picked=-  27.3s
det        E-E_ED=+5.4481e-04  C-C_ED=-1.4606e-04  calls=0 passes=0  picked=-  173.8s
det        E-E_ED=+5.3491e-04  C-C_ED=-1.8124e-05  calls=0 passes=0  picked=-  185.4s
det E error 5.3491e-04
default  n= 1  E-E_ED mean 8.4267e-04 std 0.00e+00 min 8.4267e-04 max 8.4267e-04  ratio to det: mean 1.575 range 1.575-1.575  excess over det mean 3.078e-04
backend=3 n=14 maxm=64 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-5.412411 <Sz0 Sz7>=-0.017265
default    E-E_ED=+8.1444e-05  C-C_ED=+6.0412e-06  calls=0 passes=0  picked=implicit  195.6s
det        E-E_ED=+8.1551e-05  C-C_ED=+5.9121e-06  calls=0 passes=0  picked=implicit  197.6s
det E error 8.1551e-05
default  n= 1  E-E_ED mean 8.1444e-05 std 0.00e+00 min 8.1444e-05 max 8.1444e-05  ratio to det: mean 0.999 range 0.999-0.999  excess over det mean -1.072e-07
backend=3 n=14 maxm=64 T=0.1 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-5.371211 <Sz0 Sz7>=-0.015249
default    E-E_ED=+3.9635e-04  C-C_ED=+2.3557e-05  calls=0 passes=0  picked=taylor  43.1s
det        E-E_ED=+3.3517e-04  C-C_ED=+2.4266e-05  calls=0 passes=0  picked=taylor  300.6s
det E error 3.3517e-04
default  n= 1  E-E_ED mean 3.9635e-04 std 0.00e+00 min 3.9635e-04 max 3.9635e-04  ratio to det: mean 1.183 range 1.183-1.183  excess over det mean 6.118e-05
```

"python" at the defaults, 14 spins:

```python
import subprocess, sys
# "python" at the default maxm=64 and anneal_method None, 14 spins: the code against a carried generator
for T in ("0.1", "0.05"):
    subprocess.run([sys.executable, "thermal_r.py", "python", "14", "64", T, "1", "0", "0",
                    "default,carry:0,carry:1,index:0", "default"], check=True)
```

```
backend=python n=14 maxm=64 T=0.1 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-5.371211 <Sz0 Sz7>=-0.015249
default    E-E_ED=+4.3092e-04  C-C_ED=+3.2294e-05  calls=224 passes=227  picked=taylor  37.9s
carry:0    E-E_ED=+3.5296e-04  C-C_ED=+2.4101e-05  calls=224 passes=227  picked=taylor  38.0s
carry:1    E-E_ED=+3.5910e-04  C-C_ED=+2.5033e-05  calls=224 passes=227  picked=taylor  37.9s
index:0    E-E_ED=+3.4795e-04  C-C_ED=+2.4803e-05  calls=224 passes=227  picked=taylor  37.9s
backend=python n=14 maxm=64 T=0.05 J=(1.0, 0.5, 0.25) delta=1 hz=0 hx=0 anneal_method=default  ED: E=-5.412411 <Sz0 Sz7>=-0.017265
default    E-E_ED=+1.4687e-04  C-C_ED=+1.5552e-05  calls=440 passes=443  picked=taylor  73.9s
carry:0    E-E_ED=+1.0125e-04  C-C_ED=+1.1339e-05  calls=440 passes=443  picked=taylor  74.0s
carry:1    E-E_ED=+1.0057e-04  C-C_ED=+1.0759e-05  calls=440 passes=443  picked=taylor  73.9s
index:0    E-E_ED=+1.0154e-04  C-C_ED=+1.1789e-05  calls=440 passes=443  picked=taylor  73.9s
```

**Reviewer (CONFIRMED, NARROWED)**: struck "adds up coherently over
the steps" (the excess falls as the calls grow: code minus carried is
7.5e-5 at 224 calls and 4.6e-5 at 440 on "python" at 14 spins; it is a
larger stationary error, since the imaginary-time steps damp old
errors); struck "same sign over seeds" as evidence (the carried runs
are positive too; what separates them is the size, fixed 6.90e-4 to
8.68e-4 and carried 5.03e-4 to 5.12e-4 with no overlap); struck any
bias of a correlator (a fixed seed only widens the spread of <Sz Sz>,
and seed 0 is sometimes closer to ED than the deterministic route);
struck the v3 point at T = 0.02 (a forced Taylor anneal; the default
picks the implicit route there, equal to the deterministic one to 1e-3);
and narrowed v3 from proof of the mechanism to "consistent with it",
since v3 has no variant with other draws. Read from the code, not
measured: the same shape in the "python" `_apply_mpo(expH)` loops of
`exponential_apply`, `quench` and `evolve_and_measure` (the MPO routes),
v3's `gse_add_basis` (carried within one call, reseeded at each
`TDVP_GSE` step), v3 `mult_mpo` in a loop, and a loop of `A*wf` written
by the user. KPM and BiCGSTAB, which carry their generator, were
measured null by the hunter.

**Suggested fix**: any scheme in which the calls draw differently
removes the bias (one generator carried per call, a counter, a hash of
the inputs: 1.03 to 1.07x). The author picked one generator per public
call: seeded with 0 at the start of a public call and carried over its
operations, so a public call and a script repeat bit for bit and a
single `A*wf` keeps seed 0. The norm readouts of the CLIK certificate
(`combination_norm`, `residual_with`) are not steps of a recursion and
stay at seed 0. A ledger entry is needed, since every sketched anneal
moves.

### 6. `Thermal_Spin_Chain.get_gs()` ignores a `compress_method` set after a purification: the stored state comes back and hides a difference of 2.0e-3 in the thermal energy at `maxm=12`

`bug` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `auto-dispatch`

**Status**: FIXED in 0a7fa113. `purification_key` holds
`compress_method`; `solver_key` does not. NUMBERS CHANGE only for a
caller who switches the method between two `get_gs()` on one object:
the second call purifies again (-2.04916344 becomes -2.05109855 on v3 at
`maxm=12`, on the 8-site J1-J2 chain with J2 = 0.5 of the test)
(`tests/test_audit_2026_12_18b_session.py::test_a_new_compress_method_purifies_again`).

**Where**: `src/dmrgpy/thermal.py:178-191` (`purification_key`, built from
`groundstate.solver_key`).

`purification_key` is built from `groundstate.solver_key`, which leaves
`compress_method` out; that is right for DMRG, which does not read it.
The Taylor anneal reads it in every factor through `apply_operator`, so
setting `tc.MBChain.compress_method` after a purification and calling
`get_gs()` again returns the same object in 0.00 s. A comparison of the
two routes on one object then shows no difference where there is one:
2.0e-3 on v3 and 9.6e-4 on "python" at `maxm=12`, where both routes are
7e-3 to 1e-2 from the exact Boltzmann energy; 1.6e-6 and 8e-7 at
`maxm=48`, below each route's own error. The key dates from 2026-11-21
(finding 10 of that hunt) and the setting from 2026-12-17.
`test_audit_2026_11_21_thermal.py` switches T, the anneal settings, the
mode and `maxm`, never `compress_method`.

**Expected**: "a new solver setting of MBChain (maxm, nsweeps, ...)
purifies again" (the `get_gs` docstring).

Repro (the reviewer's):

```python
"""Review of C1 (a compress_method set on MBChain after a purification) and
a second probe of C2 (the stale session flag on a truncated KPM of a charged
autocorrelator in a sector: does the doubling check still speak?)"""
import sys, time, warnings, contextlib, io
import numpy as np
from dmrgpy import spinchain, thermal, fermionchain

warnings.simplefilter("ignore")
n, T = 8, 0.5


def ham(c):
    h = 0
    for i in range(n-1):
        h = h + c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
    for i in range(n-2):
        h = h + 0.5*(c.Sx[i]*c.Sx[i+2] + c.Sy[i]*c.Sy[i+2] + c.Sz[i]*c.Sz[i+2])
    return h


sc = spinchain.Spin_Chain(["S=1/2"]*n)
sc.set_hamiltonian(ham(sc))
hm = sc.get_ED_obj().get_hamiltonian()
ev = np.linalg.eigvalsh(hm.toarray() if hasattr(hm, "toarray") else hm)
w = np.exp(-(ev-ev.min())/T)
exact = np.sum(ev*w)/np.sum(w)
print("C1: exact thermal energy %.8f" % exact)


def make(version, maxm, method):
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=T, itensor_version=version,
                                    maxm=maxm, compress_method=method)
    tc.anneal_method = "taylor"
    tc.set_hamiltonian(ham(tc))
    return tc


def purify(tc):
    with contextlib.redirect_stdout(io.StringIO()):
        t0 = time.perf_counter()
        wf = tc.get_gs()
        t = time.perf_counter()-t0
    return tc.MBChain.vev(tc.hamiltonian, wf=wf).real, t, wf


for version in (3, "python"):
    for maxm in (12, 48):
        tc = make(version, maxm, "auto")
        e1, t1, wf1 = purify(tc)
        tc.MBChain.compress_method = "deterministic"
        e2, t2, wf2 = purify(tc)
        tc.computed_gs = False  # force the purification the key should have asked for
        e3, t3, _ = purify(tc)
        tc.MBChain.maxm = maxm + 2  # positive control: a setting the key holds
        e4, t4, _ = purify(tc)
        fresh_det = [purify(make(version, maxm, "deterministic"))[0] for _ in range(2)]
        fresh_auto = [e1] + [purify(make(version, maxm, "auto"))[0] for _ in range(2)]
        print("%-6s maxm=%2d auto %.8f (%.2fs, err %.1e) | set det on MBChain: %.8f (%.2fs, same object %s)"
              " | forced re-purify: %.8f (%.2fs) | maxm+2: purifies again in %.2fs"
              % (version, maxm, e1, t1, e1-exact, e2, t2, wf2 is wf1, e3, t3, t4))
        print("        fresh det %s | fresh auto spread %.1e | |forced - stale| %.1e | |mean auto - mean det| %.1e"
              " | err det %.1e err auto %.1e"
              % (" ".join("%.8f" % e for e in fresh_det), np.ptp(fresh_auto), abs(e3-e2),
                 abs(np.mean(fresh_auto)-np.mean(fresh_det)), np.mean(fresh_det)-exact,
                 np.mean(fresh_auto)-exact))
        sys.stdout.flush()

print("C2b: python, t-V chain 10 sites, Nf=5, kpmmaxm 4, charged autocorrelator (C4, Cdag4)")
warnings.resetwarnings()


def tv():
    m = 10
    fc = fermionchain.Fermionic_Chain(m, itensor_version="python")
    hh = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]) for i in range(m-1))
    hh = hh + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(m-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(hh)
    fc.maxm, fc.nsweeps, fc.kpmmaxm = 40, 10, 4
    fc.set_conserved_sector(Nf=5)
    return fc


ES = np.linspace(-2.0, 8.0, 401)
ref = tv()
_, ed = ref.get_dynamical_correlator(mode="ED", name=(ref.C[4], ref.Cdag[4]), es=ES,
                                     delta=0.15, submode="KPM")
ed = np.asarray(ed); peak = np.max(np.abs(ed))
for label in ("fresh", "after truncated KPM, flag reset"):
    fc = tv()
    fc.gs_energy()
    if label != "fresh":
        fc.kpm_energy_truncate = True
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fc.get_dynamical_correlator(name=(fc.N[3], fc.N[3]), es=ES, delta=0.15, submode="KPM")
        fc.kpm_energy_truncate = False
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        _, y = fc.get_dynamical_correlator(name=(fc.C[4], fc.Cdag[4]), es=ES, delta=0.15,
                                           submode="KPM")
    y = np.asarray(y)
    print("  %-34s session flag %-5s | max|y-ED|/peak %.2e | gap %r | warnings %s"
          % (label, fc._session.kpm_energy_truncate, np.max(np.abs(y-ed))/peak,
             getattr(fc._session, "kpm_doubling_gap", "n/a"),
             [str(q.message)[:140] for q in wl] or "none"))
    sys.stdout.flush()
```

Observed:

```
C1: exact thermal energy -2.05835457
3      maxm=12 auto -2.04912523 (0.69s, err 9.2e-03) | set det on MBChain: -2.04912523 (0.00s, same object True) | forced re-purify: -2.05109855 (0.88s) | maxm+2: purifies again in 0.96s
        fresh det -2.05109855 -2.05109855 | fresh auto spread 1.3e-04 | |forced - stale| 2.0e-03 | |mean auto - mean det| 2.0e-03 | err det 7.3e-03 err auto 9.2e-03
3      maxm=48 auto -2.05834636 (1.45s, err 8.2e-06) | set det on MBChain: -2.05834636 (0.00s, same object True) | forced re-purify: -2.05834473 (4.98s) | maxm+2: purifies again in 3.82s
        fresh det -2.05834473 -2.05834473 | fresh auto spread 6.5e-09 | |forced - stale| 1.6e-06 | |mean auto - mean det| 1.6e-06 | err det 9.8e-06 err auto 8.2e-06
python maxm=12 auto -2.04818570 (0.86s, err 1.0e-02) | set det on MBChain: -2.04818570 (0.00s, same object True) | forced re-purify: -2.04914966 (0.94s) | maxm+2: purifies again in 0.99s
        fresh det -2.04938021 -2.04936603 | fresh auto spread 1.5e-05 | |forced - stale| 9.6e-04 | |mean auto - mean det| 1.2e-03 | err det 9.0e-03 err auto 1.0e-02
python maxm=48 auto -2.05834821 (1.20s, err 6.4e-06) | set det on MBChain: -2.05834821 (0.00s, same object True) | forced re-purify: -2.05834740 (2.57s) | maxm+2: purifies again in 2.74s
        fresh det -2.05834740 -2.05834738 | fresh auto spread 6.3e-10 | |forced - stale| 8.1e-07 | |mean auto - mean det| 8.2e-07 | err det 7.2e-06 err auto 6.4e-06
C2b: python, t-V chain 10 sites, Nf=5, kpmmaxm 4, charged autocorrelator (C4, Cdag4)
  fresh                              session flag False | max|y-ED|/peak 6.41e-01 | gap 0.2788071150579209 | warnings ['KPM: the Chebyshev vectors are truncated at kpmmaxm=4, and the moments carry an error of 2.79e-01 of the total weight (the direct and the do', 'KPM: the Chebyshev vectors are truncated at kpmmaxm=4, and the first two moments differ from the exact ones by 1.37e-03 of the total weight ']
  after truncated KPM, flag reset    session flag True  | max|y-ED|/peak 7.77e-01 | gap None | warnings ['KPM: the Chebyshev vectors are truncated at kpmmaxm=4, and the first two moments differ from the exact ones by 1.37e-03 of the total weight ']
```

**Reviewer (CONFIRMED, NARROWED)**: "20 and 9 times the spread over fresh
objects" is struck as a measure of severity; it only shows that the two
routes differ. Changing `maxm` on the same object does purify again. No
other sketched call is on a DMRG path. `dcex._dcex_excited_cache` keys
on `solver_key` too and v3's Gram-Schmidt of excited states sums by the
sketch, but only with `excited_gram_schmidt=True`; it is under "New
leads".

**Suggested fix**: add `compress_method` to `purification_key`, not to
`solver_key`, where it would force useless DMRG solves.

### 7. On v3, `SKETCH_PRODUCT_BOND = 100` sends MPO products of bond product 4 to 81 to `nmultMPO`, 3 to 15 times slower than the sketch with the same answer

`speed` &middot; severity **LOW** &middot; CONFIRMED, NARROWED &middot; lens `auto-dispatch`

**Status**: FIXED in 429b22e3. `SKETCH_PRODUCT_BOND` is 1 on v3 and
stays 100 on "python". NUMBERS CHANGE at rounding only: TDZ with
`tevol_method="MPO"` on a 20-site Heisenberg chain at `maxm=32`, nt 40,
moves by 6e-11 to 9e-11 of the peak (two runs of the old code differ by
1e-11 to 1.6e-10) and takes 3.5 s against 5.1 s; `exponential()` stays
at 2.1 s. Products of bond 1 x 1, 1 x 2 and 5 x 5 agree with the
operators applied in turn to 1e-15 to 3e-14. No test pins a speed.

**Where**: `src/dmrgpy/mpscpp3/chain_session.h` (the constants near line
15281 and `takes_sketch`).

Under `"auto"`, a v3 product below a bond product of 100 takes ITensor's
`nmultMPO`. On v3 that route is 3 to 15 times slower than the sketched
product, which agrees with it to 1e-13 or better; above the threshold
the sketch is still 2.2 to 2.4 times faster. The comment on the
constants gives timings for the apply and the sum only, so 100 was never
measured for v3. On "python" the threshold is right (ratios 0.9 to 1.8).
A whole calculation feels it only where products are formed every step:
`submode="TDZ"` with `tevol_method="MPO"`, not the default, forms H*H
and H*H2 each step and takes 2.45 s against 1.60 s at 20 sites, `nt=40`.
`exponential()` is flat, and the default TD and TDZ form no product.

Repro (the hunter's, timing both routes):

```python
"""(a)/(b) v3 and "python": MPO products below SKETCH_PRODUCT_BOND = 100,
where "auto" takes the deterministic product. Time of both routes,
interleaved, median of 9, and their agreement on random product states.
Then the products the library itself forms: H*H in custom_exp."""
import os, sys, time
import numpy as np
from dmrgpy import spinchain

print("affinity", sorted(os.sched_getaffinity(0)))


def ops(sc, n):
    o = {}
    o["nn"] = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.7*sc.Sz[i]*sc.Sz[i+1]
                  for i in range(n-1)) + sum(0.2*sc.Sz[i] for i in range(n))
    o["j1j2"] = o["nn"] + sum(0.4*(sc.Sx[i]*sc.Sx[i+2] + sc.Sy[i]*sc.Sy[i+2])
                              for i in range(n-2))
    o["r4"] = sum((j-i)**-1.5*(sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] + 0.6*sc.Sz[i]*sc.Sz[j])
                  for i in range(n) for j in range(i+1, min(n, i+5)))
    return o


rng = np.random.default_rng(5)
for version in (3, "python"):
    for n in (12, 30):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        o = ops(sc, n)
        s = sc._session
        M = {k: sc.toMPO(v) for k, v in o.items()}
        X = [s.product_mps([list(rng.normal(size=2) + 1j*rng.normal(size=2)) for _ in range(n)])
             for _ in range(8)]
        Y = [s.product_mps([list(rng.normal(size=2) + 1j*rng.normal(size=2)) for _ in range(n)])
             for _ in range(8)]
        for a, b in (("nn", "nn"), ("nn", "j1j2"), ("j1j2", "j1j2"), ("nn", "r4"),
                     ("j1j2", "r4"), ("r4", "r4")):
            ts = {"deterministic": [], "sketch": []}
            P = {}
            for _ in range(9):
                for m in ("deterministic", "sketch"):
                    sc.compress_method = m
                    t0 = time.perf_counter()
                    P[m] = M[a]*M[b]
                    ts[m].append(time.perf_counter() - t0)
            sc.compress_method = "auto"
            pa = M[a]*M[b]
            vals = {m: np.array([s.overlap_aMb_operator(X[k], P[m].cpp_handle, Y[k])
                                 for k in range(8)]) for m in P}
            va = np.array([s.overlap_aMb_operator(X[k], pa.cpp_handle, Y[k]) for k in range(8)])
            auto_is = [m for m in P if np.array_equal(vals[m], va)]
            d = np.linalg.norm(vals["deterministic"]-vals["sketch"])/np.linalg.norm(vals["sketch"])
            td, tsk = np.median(ts["deterministic"]), np.median(ts["sketch"])
            print("%-6s n=%2d %s*%s  auto takes %s | det %.4fs sketch %.4fs ratio det/sketch %.1f"
                  " | |det-sketch|/|sketch| on product states %.1e"
                  % (version, n, a, b, auto_is, td, tsk, td/tsk, d))
            sys.stdout.flush()
```

```
affinity [10]
3      n=12 nn*nn  auto takes ['deterministic'] | det 0.0042s sketch 0.0010s ratio det/sketch 4.0 | |det-sketch|/|sketch| on product states 6.9e-15
3      n=12 nn*j1j2  auto takes ['deterministic'] | det 0.0075s sketch 0.0018s ratio det/sketch 4.2 | |det-sketch|/|sketch| on product states 1.6e-14
3      n=12 j1j2*j1j2  auto takes ['deterministic'] | det 0.0137s sketch 0.0023s ratio det/sketch 6.1 | |det-sketch|/|sketch| on product states 4.9e-14
3      n=12 nn*r4  auto takes ['deterministic'] | det 0.0589s sketch 0.0087s ratio det/sketch 6.8 | |det-sketch|/|sketch| on product states 4.2e-12
3      n=12 j1j2*r4  auto takes ['deterministic'] | det 0.0904s sketch 0.0156s ratio det/sketch 5.8 | |det-sketch|/|sketch| on product states 3.8e-13
3      n=12 r4*r4  auto takes ['sketch'] | det 0.1941s sketch 0.0807s ratio det/sketch 2.4 | |det-sketch|/|sketch| on product states 8.9e-12
3      n=30 nn*nn  auto takes ['deterministic'] | det 0.0123s sketch 0.0031s ratio det/sketch 4.0 | |det-sketch|/|sketch| on product states 1.4e-14
3      n=30 nn*j1j2  auto takes ['deterministic'] | det 0.0226s sketch 0.0054s ratio det/sketch 4.2 | |det-sketch|/|sketch| on product states 1.2e-13
3      n=30 j1j2*j1j2  auto takes ['deterministic'] | det 0.0379s sketch 0.0069s ratio det/sketch 5.5 | |det-sketch|/|sketch| on product states 5.1e-13
3      n=30 nn*r4  auto takes ['deterministic'] | det 0.2107s sketch 0.0316s ratio det/sketch 6.7 | |det-sketch|/|sketch| on product states 2.6e-12
3      n=30 j1j2*r4  auto takes ['deterministic'] | det 0.3296s sketch 0.0602s ratio det/sketch 5.5 | |det-sketch|/|sketch| on product states 6.3e-12
3      n=30 r4*r4  auto takes ['sketch'] | det 0.8025s sketch 0.3568s ratio det/sketch 2.2 | |det-sketch|/|sketch| on product states 4.1e-10
python n=12 nn*nn  auto takes ['deterministic'] | det 0.0035s sketch 0.0024s ratio det/sketch 1.4 | |det-sketch|/|sketch| on product states 9.5e-15
python n=12 nn*j1j2  auto takes ['deterministic'] | det 0.0049s sketch 0.0029s ratio det/sketch 1.7 | |det-sketch|/|sketch| on product states 2.8e-14
python n=12 j1j2*j1j2  auto takes ['deterministic'] | det 0.0076s sketch 0.0085s ratio det/sketch 0.9 | |det-sketch|/|sketch| on product states 6.7e-15
python n=12 nn*r4  auto takes ['deterministic'] | det 0.0195s sketch 0.0198s ratio det/sketch 1.0 | |det-sketch|/|sketch| on product states 3.7e-12
python n=12 j1j2*r4  auto takes ['deterministic'] | det 0.0303s sketch 0.0277s ratio det/sketch 1.1 | |det-sketch|/|sketch| on product states 1.7e-12
python n=12 r4*r4  auto takes ['sketch'] | det 0.1453s sketch 0.1489s ratio det/sketch 1.0 | |det-sketch|/|sketch| on product states 1.1e-11
python n=30 nn*nn  auto takes ['deterministic'] | det 0.0103s sketch 0.0069s ratio det/sketch 1.5 | |det-sketch|/|sketch| on product states 3.0e-15
python n=30 nn*j1j2  auto takes ['deterministic'] | det 0.0146s sketch 0.0080s ratio det/sketch 1.8 | |det-sketch|/|sketch| on product states 8.0e-15
python n=30 j1j2*j1j2  auto takes ['deterministic'] | det 0.0240s sketch 0.0267s ratio det/sketch 0.9 | |det-sketch|/|sketch| on product states 9.1e-15
python n=30 nn*r4  auto takes ['deterministic'] | det 0.0672s sketch 0.0675s ratio det/sketch 1.0 | |det-sketch|/|sketch| on product states 9.9e-12
python n=30 j1j2*r4  auto takes ['deterministic'] | det 0.1174s sketch 0.1035s ratio det/sketch 1.1 | |det-sketch|/|sketch| on product states 3.3e-12
python n=30 r4*r4  auto takes ['sketch'] | det 0.8508s sketch 0.6862s ratio det/sketch 1.2 | |det-sketch|/|sketch| on product states 1.4e-12
```

The reviewer's whole-run part (`r4_c3_c4_lead.py`, section C4):

```
=== C4: v3, MPO products below 100 and whole calculations that form them
  n=12 field (bond 2) * field (bond 2): det 0.0015 s, sketch 0.0001 s | max|<x|P|x> det - sketch|/max 2.4e-15
  n=12 field (bond 2) * nn (bond 5): det 0.0036 s, sketch 0.0003 s | max|<x|P|x> det - sketch|/max 2.0e-14
  n=12 nn (bond 5) * nn (bond 5): det 0.0042 s, sketch 0.0011 s | max|<x|P|x> det - sketch|/max 8.6e-16
  n=20 field (bond 2) * field (bond 2): det 0.0025 s, sketch 0.0002 s | max|<x|P|x> det - sketch|/max 6.1e-16
  n=20 field (bond 2) * nn (bond 5): det 0.0067 s, sketch 0.0005 s | max|<x|P|x> det - sketch|/max 1.1e-13
  n=20 nn (bond 5) * nn (bond 5): det 0.0080 s, sketch 0.0020 s | max|<x|P|x> det - sketch|/max 6.1e-15
  n=20 TDZ, tevol_method=MPO, nt=40: auto ['2.52', '2.40'] s, sketch ['1.60', '1.60'] s | max|auto-sketch|/max 6.4e-11
  n=20 exponential(-0.2i H), nt=20: auto ['0.92', '0.87'] s, sketch ['0.90', '0.86'] s | max|auto-sketch|/max 2.7e-13
```

**Reviewer (CONFIRMED, NARROWED)**: extended down to a bond product of 4
(3 to 15 times), and the reach narrowed to the non-default TDZ route.

**Suggested fix**: `SKETCH_PRODUCT_BOND = 1` on v3; "python" keeps 100.

## New leads

- **The Gram matrices of `nhlevels._rayleigh_ritz:135`** are formed from
  `H*b` truncated at `maxm`. The ground Ritz residual read 10.6 times low
  at v3 `maxm=8` and 1.9 times high at `maxm=12`; it changed a decision
  only at `maxm=8`, and its public effect is on the `rs` and the Ritz
  `es` of `get_nh_levels()`. Struck from finding 4.
- **The CVM warning** quotes the CG recurrence residual against the
  scale ||A GS|| ||B GS||/(pi eta), and "its peak scale" reads naturally
  as the peak of the curve, against which the error can be twice the
  number quoted. It also quotes the first unconverged frequency, not the
  worst. The candidate itself was refuted: the open item "truncated CVM
  regime, warned" covers it.
- **The product of two MPOs is cut relative to its Frobenius norm**, so
  `<gs|D*D|gs>` with D = H - E comes out -3.4e-5 against a variance of
  1.4e-9 at 18 sites, on every route. Refuted as a new defect, since
  development document section 4.13 states it, but
  `docs/guide/operators.md` shows `hm*hm` with no caveat. One sentence
  there: the product is for traces; for an expectation value small next
  to the norm, apply in turn or use `gs_energy_fluctuation()`.
- **v3's `kpm_dynamical_correlator_truncated`** forms its two start
  vectors with `apply_mpo`, which takes the sketch, while section 4.17
  says the energy truncation keeps the density matrices. It changes a
  number only where `kpmmaxm` already makes the result 2.3 to 2.6 peaks
  off ED.
- **`dcex._dcex_excited_cache`** keys on `solver_key` without
  `compress_method`, the shape of finding 6, on a route taken only with
  `excited_gram_schmidt=True`. Not measured.
- **A sector with `compress_method="sketch"`** runs the deterministic
  route with no warning. The numbers are right; the rule that a fallback
  says so asks for one line.
- **`test_nh_excited_states_repair.py::test_highly_degenerate_level_is_reported`**
  fails on d22 (OpenBLAS) on `95492a59` and after it: the Arnoldi search
  of the 7-fold level with `np.random.seed(0)` emits no "not an
  eigenstate" warning there. It was found by the default suite after
  this hunt, not by a lens, and it is not recorded elsewhere; whether it
  passes with MKL was not checked. The other failure of that run,
  `test_kondo_speedups_task.py::test_a_real_export_gives_the_real_form_and_the_same_curve`,
  is the OpenBLAS rounding recorded in the 2026-12-06 record.
- **The real-time leg of the METTS dynamical correlator**
  (`pyitensor/metts.py`, v = B|phi> evolved by two-site TDVP with no
  expansion) has the omission of finding 2 in its code. With 96
  samples at T = 0.1 on the 8-site spin chain with XY on (i, i+2), k = 0
  is 0.085 off and k = 3 is 0.066 off, both 2 to 3 standard errors, with
  no contrast between the end and the middle. Not measured beyond that.
- **ROOTN on "python" at 12 spins** (the seed hunter's lead: the sketched
  route 2.3 to 2.8 times further from the Lehmann sum than the
  deterministic one) was refuted by the seed reviewer. The sketch is
  not the cause: a sketched apply with pairwise sums matches the
  deterministic route, and one sketched sum matches one density-matrix
  sum. What differs is the one-sum Gram-Schmidt route itself, about 2
  times further at the peak and 3 to 5 times closer at the tail, on both
  backends. No number leaves the bound of the ledger entry of
  2026-12-17. What remains is the sentence of `docs/development.md`
  section 4.17, "the one sum is the more accurate", measured at one
  frequency on v3; it should say that the comparison depends on the
  frequency.

```python
"""ROOTN <Sz_c Sz_c>(omega) against the exact Lehmann sum (Sz=0 block ED,
scipy), separating the apply route from the sum route on "python".
Args: backend n maxm nkry J(comma) variants(comma)
Variants ("python"): auto (the code), det, A (sketched apply, pairwise
sums), B (density-matrix apply, one sketched sum), C (density-matrix apply,
one density-matrix sum); a suffix @carry:s carries one generator."""
import sys, time, itertools
import numpy as np
import scipy.sparse as sp
import common_r as cr
from dmrgpy import spinchain, rootndmrg
import dmrgpy.pyitensor.mpsalgebra as MA
import dmrgpy.pyitensor.chain as PC

backend = sys.argv[1]
backend = backend if backend == "python" else int(backend)
n, maxm, nkry = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
J = tuple(float(x) for x in sys.argv[5].split(","))
variants = sys.argv[6].split(",")
N, delta = 8, 0.2
site = n // 2

# Sz=0 block ED
basis = [s for s in range(2 ** n) if bin(s).count("1") == n // 2]
idx = {s: k for k, s in enumerate(basis)}
D = len(basis)
Hb = np.zeros((D, D))
def bit(s, i): return (s >> (n - 1 - i)) & 1
for k, s in enumerate(basis):
    for r, Jr in enumerate(J, start=1):
        for i in range(n - r):
            a, b = bit(s, i), bit(s, i + r)
            Hb[k, k] += Jr * (0.25 if a == b else -0.25)
            if a != b:
                t = s ^ (1 << (n - 1 - i)) ^ (1 << (n - 1 - i - r))
                Hb[idx[t], k] += Jr * 0.5
w, U = np.linalg.eigh(Hb)
gs = U[:, 0]
szc = np.array([0.5 - bit(s, site) for s in basis])
m = np.abs(U.T @ (szc * gs)) ** 2
grid = np.linspace(0.0, 6.0, 601)
curve = np.array([np.sum(m * delta / np.pi / ((e - (w - w[0])) ** 2 + delta ** 2)) for e in grid])
ip = int(np.argmax(curve))
it = ip + int(np.argmax(curve[ip:] < 0.05 * curve[ip]))
es = np.array([grid[ip], grid[it]])
leh = np.array([np.sum(m * delta / np.pi / ((e - (w - w[0])) ** 2 + delta ** 2)) for e in es])
print("backend=%s n=%d maxm=%d N=%d nkry=%d delta=%g J=%s Sz%d Sz%d; E0(ED)=%.8f" %
      (backend, n, maxm, N, nkry, delta, J, site, site, w[0]))
print("omega  ", " ".join("%10.4f" % e for e in es), "  Lehmann", " ".join("%.6f" % x for x in leh), flush=True)

_one = rootndmrg._one_sum_applies
_am = PC.Chain._apply_method
SSS = MA.SKETCH_SUM_STATES


def setup(v):
    rootndmrg._one_sum_applies = _one
    PC.Chain._apply_method = _am
    MA.SKETCH_SUM_STATES = SSS
    route, _, gen = v.partition("@")
    cr.set_variant(gen or "default")
    if route == "A":
        rootndmrg._one_sum_applies = lambda self: False
    if route in ("B", "C"):
        PC.Chain._apply_method = lambda self, K, x, method=None: method
    if route == "C":
        MA.SKETCH_SUM_STATES = 10 ** 9
    return route


for v in variants:
    route = setup(v)
    np.random.seed(1)
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version=backend)
    sc.maxm, sc.nsweeps = maxm, 12
    h = 0
    for r, Jr in enumerate(J, start=1):
        for i in range(n - r):
            h = h + Jr * (sc.Sx[i] * sc.Sx[i + r] + sc.Sy[i] * sc.Sy[i + r] + sc.Sz[i] * sc.Sz[i + r])
    sc.set_hamiltonian(h)
    e0 = sc.gs_energy()
    if route == "det":
        sc.compress_method = "deterministic"
    t0 = time.time()
    _, g = sc.get_dynamical_correlator(submode="ROOTN", name=(sc.Sz[site], sc.Sz[site]),
                                       es=es, delta=delta, N=N, nkry=nkry)
    err = np.real(g) - leh
    print("%-14s E0-ED %+.2e  G-Leh %s  rel to peak %s  calls=%d  %.1fs" %
          (v, e0 - w[0], " ".join("%+.3e" % x for x in err),
           " ".join("%+.2e" % x for x in err / leh.max()), cr.STATE["calls"], time.time() - t0), flush=True)
```

```
backend=python n=12 maxm=24 N=8 nkry=20 delta=0.2 J=(1.0, 0.5, 0.25) Sz6 Sz6; E0(ED)=-4.63155483
omega       0.9700     2.6400   Lehmann 0.192155 0.009577
det            E0-ED +3.25e-07  G-Leh +6.918e-04 -1.546e-04  rel to peak +3.60e-03 -8.04e-04  calls=0  40.8s
auto           E0-ED +3.25e-07  G-Leh +1.969e-03 -4.965e-05  rel to peak +1.02e-02 -2.58e-04  calls=1656  13.3s
auto@carry:1   E0-ED +3.25e-07  G-Leh +1.658e-03 -6.005e-05  rel to peak +8.63e-03 -3.13e-04  calls=1656  13.3s
auto@carry:2   E0-ED +3.25e-07  G-Leh +1.758e-03 -3.477e-05  rel to peak +9.15e-03 -1.81e-04  calls=1656  13.5s
A              E0-ED +3.25e-07  G-Leh +7.028e-04 -1.316e-04  rel to peak +3.66e-03 -6.85e-04  calls=580  24.8s
A@carry:1      E0-ED +3.25e-07  G-Leh +6.616e-04 -1.323e-04  rel to peak +3.44e-03 -6.88e-04  calls=580  24.9s
B              E0-ED +3.25e-07  G-Leh +1.436e-03 -4.901e-05  rel to peak +7.47e-03 -2.55e-04  calls=1076  30.3s
B@carry:1      E0-ED +3.25e-07  G-Leh +1.309e-03 -5.030e-05  rel to peak +6.81e-03 -2.62e-04  calls=1076  30.4s
C              E0-ED +3.25e-07  G-Leh +1.310e-03 -3.310e-05  rel to peak +6.82e-03 -1.72e-04  calls=0  41.9s
backend=3 n=12 maxm=24 N=8 nkry=20 delta=0.2 J=(1.0, 0.5, 0.25) Sz6 Sz6; E0(ED)=-4.63155483
omega       0.9700     2.6400   Lehmann 0.192155 0.009577
det            E0-ED +3.23e-07  G-Leh +1.170e-03 -1.566e-04  rel to peak +6.09e-03 -8.15e-04  calls=0  33.6s
det            E0-ED +3.23e-07  G-Leh +1.069e-03 -1.638e-04  rel to peak +5.56e-03 -8.52e-04  calls=0  33.8s
auto           E0-ED +3.23e-07  G-Leh +1.741e-03 -5.551e-05  rel to peak +9.06e-03 -2.89e-04  calls=0  8.0s
auto           E0-ED +3.23e-07  G-Leh +1.884e-03 -4.600e-05  rel to peak +9.81e-03 -2.39e-04  calls=0  8.0s
```

Found during the fixes, not reviewed:

- **v3 `Chain::global_subspace_expand` above `maxm`.** When an expanded
  bond passes the session's `maxm`, two `position()` sweeps truncate it,
  and their SVD replaces the zero-weight Krylov directions by an
  arbitrary completion. This is what leaves finding 2 partial on
  v3 at 8 sites. Closed the same day, see the Status of finding 2.
- **`mpsalgebra.applyinverse_dmrg`** does not call
  `warn_session_rejections` after `apply_inverse_sweep`, so a v3
  expansion that its certificate rejects is reported only by the next
  route that reads the counter.
- **`test_audit_2026_12_06_resolvent.py::test_cvmimag_curve_is_at_the_floor_of_the_continuation[v3]`**
  failed once on a first-neighbour chain, where the new gate is off
  (0.117 against the bound 0.1), and passed on the rerun: the spread of
  the random starts of that certificate test.
- **The floor of the NH certificate**, max(1e-4, 5 sqrt(cutoff)), rests on
  a residual of 0.7 to 1.6 sqrt(cutoff) measured from 10 to 30 sites; it
  was not measured at 100 sites. `nhdmrg_generalized` sets no
  `_gs_unconverged`.
- **When both NH routes miss**, the pair of smaller exact backward error
  is kept, and on 10 sites at `maxm=12` the two errors are 1.2% apart
  while the pair kept is 2.0e-6 from ED against 3e-7 for the other: the
  backward error does not order the energies of two unconverged pairs.
- **Streams not opened**: the "python" `TDVP_GSE` expansion still draws
  seed 0 at each step (`gse.py` takes no generator), TDZ on the MPO route
  calls `evolve_taylor_step` once per step, and CLIK-MPS and a loop of
  `A*wf` written by the user take no stream.
- **`julia_live`** was not checked for findings 1 and 2; the
  exact NH certificate reaches it through the shared code and was
  checked by a smoke run only.

## Ruled out

All run on d22, against ED or `"deterministic"`.

- **The crossover at small size.** Single operations at 12 and 20 sites,
  `maxm` 16 to 40: v3 `"auto"` takes 0.21 to 0.79 of the deterministic
  time with errors 0.88 to 1.2 times the deterministic ones; "python" is
  slower only in a corner of milliseconds (an MPO of bond 3 at `maxm=16`,
  a sum of 3 at 12 sites, 1.10 to 1.17 times). KPM against ED at 12 and
  16 sites takes 0.38 to 0.64 of the time at about the same error. The
  Taylor anneal at 8 sites takes 0.25 to 0.9 of the time. BiCGSTAB at 14
  sites takes 1.26 s against 3.13 s on "python" and 0.42 s against
  3.00 s on v3.
- **The callers of `multiply_operators`.** The sketched product keeps a
  cancelling product at least as well as the deterministic one (a
  commutator at eps=1e-3: 4.2e-8 against 2.2e-4 on v3; [H, S^2] of an
  SU(2) chain: 1e-14 on every route). `cliksession.product` never reaches
  the sketch.
- **Fermions and complex states.** Spinless and spinful chains with
  complex hopping of every range and a density interaction agree with ED
  on both backends under all three settings: KPM within its resolution,
  matrix elements through `A*wf` to 2e-9, BiCGSTAB to 1.4e-8.
- **The setting reaches every session.** `setup_cpp(3)`,
  `setup_python()`, `deepcopy` and `clone` carry it, and a value that is
  not a method raises.
- **The seed in other recursions.** ROOTN at 10 spins, `exponential()`
  (where each step is small enough that the sketch is exact), KPM at 12
  spins, BiCGSTAB at 12 spins and the CLIK residuals: seed 0 sits inside
  the spread over seeds, and no bias of one sign appears.
- **The KPM window edge.** Next to the band edge, KPM and the purified
  `get_dos` carry an error common to the deterministic route and the
  sketch.
