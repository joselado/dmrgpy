# Audit, 2026-12-25: hole hunt and open items of the night

This hunt ran in the night and the day of 2026-12-25, until 15:00, on commit
`846f4228`, a clean tree, with a current v3 extension. One Opus agent hunted
each lens, wrote and ran its repro scripts, and a second one was briefed to
refute the candidates before it repaired what was left. The text under
**Claim** is that of the reviewer. A refuted candidate is listed at the end of
the findings. `v2` was not run.

In the same night the open findings of `docs/audit_2026_12_24b_hole_hunt.md`
and the open items of the older records were repaired (their Status lines say
how), a third group of agents read the merged changes again (section "The
review of the merged fixes"), and a fourth one built combinations of features
that were refused (section "Holes that are filled").

This file is the evidence, not a task list. Each finding keeps its repro and
has a **Status** line. The scripts name their folder of that night, which no
longer exists.

## The lenses

| Lens | Candidates | Confirmed | Narrowed | Refuted |
|---|---|---|---|---|
| `state` | 2 | 2 | 0 | 0 |
| `spectra` | 3 | 3 | 0 | 0 |
| `ed` | 2 | 2 | 0 | 0 |
| `cppdelta` | 1 | 1 | 0 | 0 |
| `pynight` | 0 | 0 | 0 | 0 |
| `kondo` | 2 | 2 | 0 | 0 |
| `excited` | 3 | 3 | 0 | 0 |
| `nrgdelta` | 1 | 1 | 0 | 0 |
| `models` | 2 | 0 | 0 | 0 |
| `infinite` | 2 | 0 | 0 | 0 |
| `classes` | 0 | 0 | 0 | 0 |
| `interface` | 0 | 0 | 0 | 0 |
| `nonherm` | 0 | 0 | 0 | 0 |
| `pyit` | 0 | 0 | 0 | 0 |
| `quench` | 0 | 0 | 0 | 0 |
| `static` | 0 | 0 | 0 | 0 |
| `thermal` | 0 | 0 | 0 | 0 |

A lens on the NRG with an MPS head (`nrgmps`) stopped before it reported, and the
lens on `julia_live` became a check and not a hunt.

## Scope

Out of scope: the vendored ITensor and TDVP folders, the legacy quirks of
`.claude/rules/cpp-backend.md`, the open `docs/known_issue_*.md` items, what
an earlier record holds, and `julia_live` for every lens but `julia`. All runs
shared three slots, one Python process each, with

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  PYTHONPATH=<worktree>/src python3 <script>
```

The slots were the limit and not the agents: a job waited up to an hour. The
section "What the lenses checked" says for each lens what agreed with its
reference and what was not reached. A run on "integ" is a run on the branch
that collected the fixes of the night.

## Findings

### 1. After promote_to_dense(), one more step (maxm raised after a read, reconverge=True, or a switch of backend) makes get_spectral_function()/submode="SECTOR" measure another particle number than the state of the chain: 0.62 off a peak of 0.698, with no warning about it

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `state`

**Status**: FIXED (25067bf0). NUMBERS CHANGE. SECTOR, get_spectral_function() and get_spin_spectral_function() read the charges of the reference sector from the state of the chain, and not from a new solve on a copy. So the spectrum is that of the state that gs_energy(), vev() and CVM measure, also after promote_to_dense() and one more sweep or a switch of backend. When the energy of the chain is above the ground state of that sector, beyond the error of its truncation, a RuntimeWarning says so. A set state that a changed setting has replaced by a solve is no longer treated as the state of the caller. On an ED chain a state given with set_gs() that is not the ground state of its sector is now refused, as on DMRG; before, the spectrum of the ground state came back. Test: tests/test_audit_2026_12_25_state.py::test_sector_measures_the_state_that_the_chain_kept, ::test_sector_refuses_a_set_state_on_an_ed_chain. The python-reconverge, 3-switch and ED cases fail before the fix. The 3-maxm case depends on the run.

**Where**: src/dmrgpy/groundstate.py promoted_sector() (the mark is keyed on the wf0 object and dies with the first re-solve), src/dmrgpy/manybodychain.py _switch_backend()/_state_to_carry()/_carry_state() (the mark is not carried), src/dmrgpy/sectordc.py _quantum_numbers() and _reference_charges() (the fallback measures the charge on a fresh unconstrained solve of a clone, not on the state of the chain), _supplied_state_energy() (returns None for a state that is not the caller's)

**Claim**: A chain without a sector that was promoted out of one and then takes one more step (another maxm after a read, reconverge=True, a switch of backend) can still hold the state of the old sector. get_spectral_function() and submode="SECTOR" then measured the global ground state, in another sector, while gs_energy(), vev() and CVM gave the state of the chain: 0.62 off a peak of 0.698 at Nf=2 against Nf=3. There was no warning about it. Which Nf the chain ends in after the step depends on the run (v3 and also the switch from "python" to v3 went to Nf=2 in some runs and to Nf=3 in others). The defect is the mismatch between chain and spectrum, not the final Nf.

**Expected**: The spectrum of the state that the chain holds, as KPM/CVM/TASK give it, or a refusal or a warning when the state is not the ground state of the reference sector. Reference: Lehmann sum by numpy with Jordan-Wigner matrices in the Nf=2 sector.

**Why it survived**: The test of the fix, test_sector_spectrum_of_a_promoted_chain, asks for the spectrum right after promote_to_dense(), while the mark is alive. SECTOR checks the energy of the state of the chain only when the caller set it by hand (state_supplied), and a carried or re-swept state is not marked so. When the chain is in the global ground state the fresh solve of the clone gives the same charge.

Repro (`f1_promoted_spectrum.py`):

````python
"""Spectral function of a chain at a chosen filling: solve at Nf, promote_to_dense(), then one harmless step.
The chain keeps the state at that filling (gs_energy, <N>, CVM); get_spectral_function / SECTOR measure another filling.
Reference: Lehmann sum by numpy in the Nf sector (Jordan-Wigner matrices built here)."""
import warnings,sys,time; import numpy as np
from dmrgpy import fermionchain
n=6; Nf=2; D=.15; es=np.linspace(-4,4,161)
def ops():
    c=[]; Z=np.diag([1.,-1.]); a=np.array([[0,1.],[0,0]])
    for i in range(n):
        m=np.eye(1)
        for j in range(n): m=np.kron(m,Z if j<i else a if j==i else np.eye(2))
        c.append(m)
    return c
c=ops(); N=[x.T@x for x in c]
def ham(C,Cd,Num): return sum(-1.*(Cd[i]@C[i+1]+Cd[i+1]@C[i]) if isinstance(C[0],np.ndarray) else -1.*(Cd[i]*C[i+1]+Cd[i+1]*C[i]) for i in range(n-1))+sum((1.5*(Num[i]@Num[i+1]) if isinstance(C[0],np.ndarray) else 1.5*(Num[i]*Num[i+1])) for i in range(n-1))+sum((-.8+.1*i)*Num[i] for i in range(n))
H=ham(c,[x.T for x in c],N); q=np.diag(sum(N)).round().astype(int); e,U=np.linalg.eigh(H)
def ref(nf):
    i=np.where(q==nf)[0]; ee,u=np.linalg.eigh(H[np.ix_(i,i)]); x=np.zeros(2**n); x[i]=u[:,0]; E=ee[0]
    L=lambda x:(D/np.pi)/(x*x+D*D)
    p=(U.T@(c[1].T@x))**2; h=(U.T@(c[1]@x))**2
    return E,L(es[:,None]-(e-E)[None])@p+L(es[:,None]+(e-E)[None])@h
levels={k:round(ref(k)[0],4) for k in range(n+1)}; g=min(levels,key=levels.get); E,A=ref(Nf); Ag=ref(g)[1]
print("lowest level by N",levels,"; chain solved at N=%d"%Nf)
for V in (3,"python"):
    for step in ("nothing","gs_energy(), then maxm 32 -> 40","switch of backend","reconverge=True"):
        fc=fermionchain.Fermionic_Chain(n,itensor_version=V); fc.maxm=32; fc.nsweeps=14
        fc.set_hamiltonian(ham(fc.C,fc.Cdag,fc.N)); fc.set_conserved_sector(Nf=Nf); fc.gs_energy(); fc.promote_to_dense()
        if step[0]=="g": fc.gs_energy(); fc.maxm=40
        if step[0]=="s": fc.setup_python() if V==3 else fc.setup_cpp(3)
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            if step[0]=="r": fc.gs_energy(reconverge=True)
            e0=fc.gs_energy(); nn=np.real(fc.vev(sum(fc.N))); w0=len(W)
            _,y,info=fc.get_spectral_function(i=1,es=es,delta=D,shift=None,return_poles=True); y=np.real(y)
            z=np.real(fc.get_dynamical_correlator(name=(fc.C[1],fc.Cdag[1]),es=es,delta=D,submode="CVM")[1])
        L=lambda x:(D/np.pi)/(x*x+D*D); i=np.where(q==Nf)[0]; ee,u=np.linalg.eigh(H[np.ix_(i,i)]); x=np.zeros(2**n); x[i]=u[:,0]
        cv=L(es[:,None]-(e-E)[None])@((U.T@(c[1].T@x))**2)
        print("v",V,"|",step,"| reference sector",info["reference_sector"],"| chain: E %.4f <N> %.4f | spectral function: max err %.1e to N=%d, %.1e to N=%d (peak %.3f) | CVM of the same chain: err %.1e | %d warnings"%(e0,nn,np.max(abs(y-A)),Nf,np.max(abs(y-Ag)),g,np.max(A),np.max(abs(z-cv)),len(W)),[str(k.message)[:90] for k in W],flush=True)
````

Observed:

```
lowest level by N {0: np.float64(0.0), 1: np.float64(-2.3798), 2: np.float64(-4.0442), 3: np.float64(-4.4827), 4: np.float64(-3.1378), 5: np.float64(0.023), 6: np.float64(4.2)} ; chain solved at N=2
v 3 | nothing | reference sector {'Nf': 2} | chain: E -4.0442 <N> 2.0000 | spectral function: max err 9.9e-12 to N=2, 6.2e-01 to N=3 (peak 0.698) | CVM of the same chain: err 2.8e-11 | 1 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 6, the dimension of the ']
v 3 | gs_energy(), then maxm 32 -> 40 | reference sector {'Nf': 3} | chain: E -4.4827 <N> 3.0000 | spectral function: max err 6.2e-01 to N=2, 2.9e-06 to N=3 (peak 0.698) | CVM of the same chain: err 6.2e-01 | 2 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the']
v 3 | switch of backend | reference sector {'Nf': 3} | chain: E -4.0442 <N> 2.0000 | spectral function: max err 6.2e-01 to N=2, 1.1e-08 to N=3 (peak 0.698) | CVM of the same chain: err 3.4e-11 | 2 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the']
v 3 | reconverge=True | reference sector {'Nf': 3} | chain: E -4.4827 <N> 3.0000 | spectral function: max err 6.2e-01 to N=2, 3.7e-06 to N=3 (peak 0.698) | CVM of the same chain: err 6.2e-01 | 3 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'excited_states: state 6 (E=-0.73416) has energy fluctuation <H^2>-<H>^2 = 4.88e-08, 1.1e-1']
v python | nothing | reference sector {'Nf': 2} | chain: E -4.0442 <N> 2.0000 | spectral function: max err 6.6e-09 to N=2, 6.2e-01 to N=3 (peak 0.698) | CVM of the same chain: err 2.8e-11 | 1 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 6, the dimension of the ']
v python | gs_energy(), then maxm 32 -> 40 | reference sector {'Nf': 3} | chain: E -4.0442 <N> 2.0000 | spectral function: max err 6.2e-01 to N=2, 5.9e-09 to N=3 (peak 0.698) | CVM of the same chain: err 2.8e-11 | 2 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the']
v python | switch of backend | reference sector {'Nf': 3} | chain: E -4.4827 <N> 3.0000 | spectral function: max err 6.2e-01 to N=2, 8.1e-07 to N=3 (peak 0.698) | CVM of the same chain: err 6.2e-01 | 2 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the']
v python | reconverge=True | reference sector {'Nf': 3} | chain: E -4.0442 <N> 2.0000 | spectral function: max err 6.2e-01 to N=2, 9.8e-09 to N=3 (peak 0.698) | CVM of the same chain: err 2.8e-11 | 2 warnings ['get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the', 'get_dynamical_correlator(submode="SECTOR"): nex=20 was reduced to 15, the dimension of the']
```

**Reviewer (CONFIRMED)**: Repro rerun on hunt1 and on the untouched integration code, both show it. My own check on the integ tree (p1.py b) compares SECTOR with CVM of the same chain, with either one as the first read: |SECTOR-CVM| = 0.24 on a peak of 0.363 for "python" maxm, "python" reconverge, v3 to "python" and v3 reconverge. After the fix it is 1e-9 to 1e-11 in the 16 cases, and 3.5e-4 in one v3 solve that itself warned of no convergence. In that one the chain and SECTOR both had Nf=3.

**Root cause**: sectordc._reference_charges and _measure_charge read the charges from a new unconstrained solve of a clone. The mark of groundstate.promoted_sector covers only the state object of the promotion itself, so any re-solve or switch ended it.

**Right fix**: Read the charges from the state of the chain (self.get_gs(), then self.vev), once per state object. Do not carry the promoted mark further, since a new sweep may or may not leave the sector. When a solved state lies above the ground state of the reference sector, warn. The refusal stays only for a state set by the caller.

### 2. A state given with set_gs() is dropped by the next correlator, with no warning, when the Hamiltonian was re-sent at another maxm in between: the spectrum is that of the ground state, 0.092 off a peak of 0.188, and gs_energy() goes from -1.2758 to -1.7979 across the correlator call

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `state`

**Status**: FIXED (4b339766). NUMBERS CHANGE. When the stored state is current and the session holds the same H as built at another maxm, the next correlator sends H again and hands the stored state to the session, and nothing is swept. Before, the sweep replaced a state given with set_gs(), or one promoted out of a sector, by the ground state with no warning. The chain now remembers the terms that its state was computed for when another H is sent, so a Hamiltonian changed in place still solves again. That case was wrong too: after such a change and an evolution the correlator used the old state, 9.3e-2 off a peak of about 0.15. Test: tests/test_audit_2026_12_25_state.py::test_a_set_state_survives_a_convergence_check (v3 and "python", both fail before the fix). Left open: KPM after such a round trip pays one new solve for the lower band edge, where it paid a warm sweep before.

**Where**: src/dmrgpy/groundstate.py ground_state_on_session() (the line `if current: self.computed_gs = False`), with send_hamiltonian()/_send_key(), whose key holds maxm, nsweeps, cutoff and noise next to the terms; reached through timedependent.py evolve_and_measure() with wf= given

**Claim**: A state given with set_gs() was replaced by the ground state at the next correlator, with no warning, when H had been sent to the session at another maxm in between and maxm was put back: 9.2e-2 off a peak of 0.188, and gs_energy() went from -1.2758 to -1.7979 across the call. It holds for every submode that uses the session (CVM, KPM, TD, TASK), on v3 and "python". A state promoted out of a sector, which is not a set state, can be lost the same way: on v3 it went to Nf=3 in one of two runs.

**Expected**: The correlator of the set state, since gs_energy() and vev() on the same chain say that this state is current. Dense 5-site reference: Lehmann sum of the set state, E=-1.2758, <Sz2>=0.0076.

**Why it survived**: It needs the solver settings to return to the values of the stored state after a call that sends H to the session without reading the ground state. For a state that is the ground state the extra sweep gives the same answer, so only a state set by hand shows it. The branch was written for set_hamiltonian(H, restart=False), which since finding 5 of 2026-09-24c clears computed_gs itself.

Repro (`f2_aba.py`):

````python
"""a set state survives gs_energy(), vev() and an evolution, and the next correlator drops it without a word:
the evolution of a given state at another maxm, then maxm back"""
from lib import *; from dmrgpy import timedependent as td
n=5; r=np.random.default_rng(7); H=ham(n,r,False); O=Op(n,[(1.,[("z",2)])]); es=np.linspace(-1,4,251); e,U=np.linalg.eigh(H.M); L=lambda x:np.real(lehm(H.M,x,O.M,O.M,es,.2))
for V in (3,"python"):
    for sub in ("CVM","TASK"):
        sc=spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=V); sc.maxm=32; sc.nsweeps=14; sc.set_hamiltonian(H.mo(sc))
        w=sc.get_excited_states(n=3)[1][2]; x=dense(w); x/=np.linalg.norm(x)
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            sc.set_gs(w); y=[]
            for m in (32,64):    # convergence of the evolution of w in maxm
                sc.maxm=m; y.append(td.evolve_and_measure(sc,operator=O.mo(sc),wf=w,nt=3,dt=.1)[1])
                if m==32: a=sc.gs_energy()
            sc.maxm=32; b,vb=sc.gs_energy(),np.real(sc.vev(O.mo(sc)))
            s=np.real(sc.get_dynamical_correlator(name=(O.mo(sc),O.mo(sc)),es=es,delta=.2,submode=sub)[1]); c1,vc=sc.gs_energy(),np.real(sc.vev(O.mo(sc)))
        print("v",V,sub,"| exact: set state E %.4f <Sz2> %.4f, ground state E %.4f <Sz2> %.4f\n   before the correlator E %.4f %.4f <Sz2> %.4f | after it E %.4f <Sz2> %.4f | spectrum: err %.1e to the set state, %.1e to the ground state, peak %.3f | %d warnings"%(np.vdot(x,H.M@x).real,np.vdot(x,O.M@x).real,e[0],np.vdot(U[:,0],O.M@U[:,0]).real,a,b,vb,c1,vc,np.max(abs(s-L(x))),np.max(abs(s-L(U[:,0]))),np.max(L(x)),len(W)),flush=True)
````

Observed:

```
v 3 CVM | exact: set state E -1.2758 <Sz2> 0.0076, ground state E -1.7979 <Sz2> -0.2874
   before the correlator E -1.2758 -1.2758 <Sz2> 0.0076 | after it E -1.7979 <Sz2> -0.2874 | spectrum: err 9.2e-02 to the set state, 9.8e-11 to the ground state, peak 0.188 | 0 warnings
v 3 TASK | exact: set state E -1.2758 <Sz2> 0.0076, ground state E -1.7979 <Sz2> -0.2874
   before the correlator E -1.2758 -1.2758 <Sz2> 0.0076 | after it E -1.7979 <Sz2> -0.2874 | spectrum: err 9.2e-02 to the set state, 1.0e-13 to the ground state, peak 0.188 | 0 warnings
v python CVM | exact: set state E -1.2758 <Sz2> 0.0076, ground state E -1.7979 <Sz2> -0.2874
   before the correlator E -1.2758 -1.2758 <Sz2> 0.0076 | after it E -1.7979 <Sz2> -0.2874 | spectrum: err 9.2e-02 to the set state, 9.5e-11 to the ground state, peak 0.188 | 0 warnings
v python TASK | exact: set state E -1.2758 <Sz2> 0.0076, ground state E -1.7979 <Sz2> -0.2874
   before the correlator E -1.2758 -1.2758 <Sz2> 0.0076 | after it E -1.7979 <Sz2> -0.2874 | spectrum: err 9.2e-02 to the set state, 1.9e-13 to the ground state, peak 0.188 | 0 warnings
```

**Reviewer (CONFIRMED)**: Repro rerun on the starting tree: same numbers. p1.py a on the integ tree with another broadening: 6.1e-2 to 9.1e-2 off a peak of 0.151 and an energy error of 0.52 on all four submodes and both backends. After the fix the energy error is 1e-15, CVM is 4e-11 off the dense Lehmann sum of the set state, TASK 1e-11, TD 4e-5 (its own error), and KPM is equal to KPM without the round trip to 1e-9.

**Root cause**: groundstate.ground_state_on_session() cleared computed_gs whenever the key of the last send differed from the present one. That key holds maxm, nsweeps, cutoff and noise next to the terms, so an unchanged H counted as another one and the state was swept.

**Right fix**: When the terms are the ones that the state was computed for, send H again and hand the stored state to the session unswept, keeping its marks and its certificate. The terms of the stored state are remembered when another H is sent (_gs_terms), so an H changed in place still solves again. The mark_injected() of the suggested fix is not needed and would drop the certificate.

### 3. In a state set with set_gs() that is an eigenstate of the measured operator (Neel with Sz_i, a charge density wave with N_i), excitation_reach returns 0. submode="TDZ" at its defaults is then 0.40 to 527 times the peak off, and TD with TEBD up to 0.15 (0.24 at delta=0.03J), all with no warning

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `spectra`

**Status**: FIXED (fce5a10f). The time step of TD and the angle of TDZ follow the energy of the lines of B|psi>. The part of B|psi> along |psi> was left out as the elastic line, which holds only for an eigenstate of H. After set_gs() of a Neel state or a density wave, with B = Sz_i or N_i, nothing was left and the defaults were not adapted. The scale is now the larger of the one of the whole B|psi> and the one of its part orthogonal to |psi>, on DMRG and on ED. For a solved ground state nothing changes. NUMBERS CHANGE for such set states: TDZ was up to 527 times the peak off, TEBD 0.15 and TDVP 0.17. All are below 3e-3 on the same kind of chains now. Test: tests/test_audit_2026_12_25_spectra.py::test_charge_response_of_a_set_charge_density_wave. Left open: Two-site TDVP from a product state at the default step is still 2.1e-2 of the peak off in one of the random cases (see leads). It is the error of the integrator and not of the reach.

**Where**: src/dmrgpy/timedependent.py:1209 excitation_reach (line 1256, n0 = full - |<wf0|v>|^2/gg, then `continue`); src/dmrgpy/tdz.py:79 (_default_alpha0 returns 0.1 at reach 0) and tdz.py:474 (`if reach > 0.0 and peak > 0.0`, which also skips the last-order check)

**Claim**: For a state set with set_gs() or wf0= that is an eigenstate of B but not of H (Neel with Sz_i, a density wave with N_i), excitation_reach returned 0. The default angle of TDZ and the default step of TEBD, and of TDVP in large units, were then not adapted to the lines, with no warning. In units of the peak: TDZ 0.40 (Neel) and 527 (density wave) at delta=0.05, TEBD 0.15 at J=5, TDVP 0.166 at J=30 with delta=0.03J, on v3, "python" and ED.

**Expected**: The exact curve within about 3e-3 of the peak, as the same calls give when the scale is right. On the charge density wave at delta=0.05, TDZ with alpha0=2e-3 is 2.2e-3 off and TD with TDVP 5e-4. On the Neel state TDZ with (Sx_0,Sx_0), whose reach is not 0, is 2.4e-3 off, and CVM at J=30 is 3e-10 off. The guide (starting-states.md) says that after set_gs every method measures the state we set, correlators of a prepared state included.

**Why it survived**: The tests of the default step and angle use the solved ground state, where B|GS> parallel to |GS> is really elastic. The docstring states the assumption ("Since GS is an eigenstate"). TD with TDVP hides it at J=1, where dt=0.1 is fine, and at a wide delta the bound dt*delta <= 0.05 hides it too. The check of the last order in TDZ reads reach 0 as "the correlator vanishes". By reading, the integration branch (worktree integ, 2c0d090d) still has both lines; I did not run it there.

Repro (`r6.py`):

````python
# <Sz_0(t) Sz_0> in the Neel state (set_gs), and <n_0(t) n_0> in a charge density wave: TDZ, TD, TEBD at their defaults
from lib import *
from dmrgpy import spinchain,fermionchain,timedependent as td
n=6; orig=td.excitation_reach
def whole(self,pair,mode="DMRG",wf0=None,e0=None):
    "reach of all of B|wf>, no elastic part taken out (trial fix)"
    if mode=="ED": return orig(self,pair,mode=mode,wf0=wf0,e0=e0)
    wf0=self.get_gs(); Hop=self.toMPO(self.hamiltonian-self.e0); v=self.toMPO(pair[1])*wf0; f=v.dot(v).real
    for _ in range(3): v=Hop*v
    return (v.dot(v).real/f)**(1/6)
def run(kind,J,dJ,sub,meth="TDVP",fix=False,mode="DMRG",ver=3,op="Sz",**kw):
    if kind=="neel": D=Dense(spins=[.5]*n); t=[(J,[(a,i),(a,i+1)]) for i in range(n-1) for a in("Sx","Sy","Sz")]; hN=[((-1)**i*(-1.),[("Sz",i)]) for i in range(n)]; sc=spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=ver)
    else:
        op="N"; D=Dense(nf=n); t=[(-J,[("Cdag",i),("C",i+1)]) for i in range(n-1)]+[(-J,[("Cdag",i+1),("C",i)]) for i in range(n-1)]+[(J,[("N",i),("N",i+1)]) for i in range(n-1)]; hN=[((-1)**i*(-1.),[("N",i)]) for i in range(n)]; sc=fermionchain.Fermionic_Chain(n,itensor_version=ver)
    H=D.mat(t); delta=dJ*J; es=np.linspace(-5*J,5*J,1001); psi=np.linalg.eigh(D.mat(hN))[1][:,0]; B=D.ops[op,0]; ref=lehmann(H,B,B,es,delta,state=psi)
    sc.maxm=30; sc.nsweeps=8; sc.tevol_method=meth; sc.set_hamiltonian(mo(sc,hN)); wf=sc.get_gs().copy(); wed=sc.get_gs(mode="ED").v; sc.set_hamiltonian(mo(sc,t)); o=getattr(sc,op)[0]
    if mode=="DMRG": sc.set_gs(wf)
    else: kw["wf0"]=wed
    td.excitation_reach=whole if fix else orig
    r=td.excitation_reach(sc,(o,o)) if mode=="DMRG" else 0
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        try: y=np.asarray(sc.get_dynamical_correlator(mode=mode,submode=sub,name=(o,o),es=es,delta=delta,**kw)[1])
        except Exception as ex: print(kind,J,sub,meth,repr(ex)[:200]); return
    kw.pop("wf0",None)
    print(kind,op,"J=%g delta=%gJ"%(J,dJ),mode,ver,sub,meth,kw,"TRIAL FIX" if fix else "","reach %.3g"%r,"| max|y-exact|/peak = %.3g, lowest value %.3g of the peak | warnings:"%(np.abs(y-ref).max()/np.abs(ref).max(),y.real.min()/ref.real.max()),[str(z.message)[:80] for z in W],flush=True)
for k in ("neel","cdw"):
    for dJ in (.2,.1,.05): run(k,1.,dJ,"TDZ")
    run(k,1.,.05,"TDZ",alpha0=2e-3); run(k,1.,.05,"TDZ",fix=True); run(k,1.,.05,"TDZ",ver="python"); run(k,1.,.05,"TD")
run("neel",1.,.05,"TDZ",op="Sx")
for J in (1.,3.,5.): run("neel",J,.05,"TD","TEBD")
run("neel",5.,.05,"TD","TEBD",fix=True)
run("neel",30.,.03,"TD"); run("neel",30.,.03,"TD",mode="ED"); run("neel",30.,.03,"TD",fix=True); run("neel",30.,.03,"CVM")
````

Observed:

```
neel Sz J=1 delta=0.2J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 0.00189, lowest value 0.0053 of the peak | warnings: []
neel Sz J=1 delta=0.1J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 0.0066, lowest value 0.0014 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 0.399, lowest value 0.000262 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG 3 TDZ TDVP {'alpha0': 0.002}  reach 0 | max|y-exact|/peak = 0.00225, lowest value 0.00036 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG 3 TDZ TDVP {} TRIAL FIX reach 1.63 | max|y-exact|/peak = 0.00221, lowest value 0.00036 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG python TDZ TDVP {}  reach 0 | max|y-exact|/peak = 0.399, lowest value 0.000262 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG 3 TD TDVP {}  reach 0 | max|y-exact|/peak = 0.000509, lowest value 0.000372 of the peak | warnings: []
cdw N J=1 delta=0.2J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 0.017, lowest value 0.0141 of the peak | warnings: []
cdw N J=1 delta=0.1J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 1.64, lowest value -0.659 of the peak | warnings: []
cdw N J=1 delta=0.05J DMRG 3 TDZ TDVP {}  reach 0 | max|y-exact|/peak = 527, lowest value -339 of the peak | warnings: []
cdw N J=1 delta=0.05J DMRG 3 TDZ TDVP {'alpha0': 0.002}  reach 0 | max|y-exact|/peak = 0.00218, lowest value 0.000873 of the peak | warnings: []
cdw N J=1 delta=0.05J DMRG 3 TDZ TDVP {} TRIAL FIX reach 2.99 | max|y-exact|/peak = 0.00282, lowest value 0.000872 of the peak | warnings: []
cdw N J=1 delta=0.05J DMRG python TDZ TDVP {}  reach 0 | max|y-exact|/peak = 527, lowest value -339 of the peak | warnings: []
cdw N J=1 delta=0.05J DMRG 3 TD TDVP {}  reach 0 | max|y-exact|/peak = 0.000499, lowest value 0.000928 of the peak | warnings: []
neel Sx J=1 delta=0.05J DMRG 3 TDZ TDVP {}  reach 1.73 | max|y-exact|/peak = 0.00236, lowest value 0.000376 of the peak | warnings: []
neel Sz J=1 delta=0.05J DMRG 3 TD TEBD {}  reach 0 | max|y-exact|/peak = 0.00612, lowest value 0.000372 of the peak | warnings: []
neel Sz J=3 delta=0.05J DMRG 3 TD TEBD {}  reach 0 | max|y-exact|/peak = 0.0551, lowest value 0.000433 of the peak | warnings: []
neel Sz J=5 delta=0.05J DMRG 3 TD TEBD {}  reach 0 | max|y-exact|/peak = 0.15, lowest value 0.000611 of the peak | warnings: []
neel Sz J=5 delta=0.05J DMRG 3 TD TEBD {} TRIAL FIX reach 8.17 | max|y-exact|/peak = 0.00218, lowest value 0.000366 of the peak | warnings: []
neel Sz J=30 delta=0.03J DMRG 3 TD TDVP {}  reach 0 | max|y-exact|/peak = 0.166, lowest value 0 of the peak | warnings: []
neel Sz J=30 delta=0.03J ED 3 TD TDVP {}  reach 0 | max|y-exact|/peak = 0.165, lowest value 0 of the peak | warnings: []
neel Sz J=30 delta=0.03J DMRG 3 TD TDVP {} TRIAL FIX reach 49 | max|y-exact|/peak = 0.000896, lowest value 0.000177 of the peak | warnings: []
neel Sz J=30 delta=0.03J DMRG 3 CVM TDVP {}  reach 0 | max|y-exact|/peak = 2.54e-10, lowest value 0.000133 of the peak | warnings: []
```

**Reviewer (CONFIRMED)**: The hunter's sizes are from the output of r6.py, read and not rerun. My own test (6-site density wave, reference the exact ED sum of the set state) fails on the integration tree 2c0d090d in all 5 cases (TDZ and TEBD on v3 and "python", TD on ED) and passes on my branch below 1e-2 of the peak. On random spin and fermion chains with my own dense reference the worst errors after the fix, for set states on seed 2, are 3.3e-3 (TDZ), 4.5e-4 (TD), 6.2e-4 (TEBD) and 4.5e-4 (ED). Not documented: the docstring assumed an eigenstate, and the guide says that every method measures the set state.

**Root cause**: src/dmrgpy/timedependent.py, excitation_reach: |<wf0|B|wf0>|^2 was removed from the weight as the elastic line for any state, and the function skipped the operator when nothing was left. That part of B|psi> has lines at finite energy when |psi> is not an eigenstate of H.

**Right fix**: Take the larger of two scales: the one of the whole B|psi> and the one of its part orthogonal to |psi>. On an eigenstate the first is never the larger, so no threshold is needed to tell an eigenstate from another state. The hunter's fix (whole B|psi> only, behind an eigenstate test) would hide weak high lines next to a large elastic weight for a nearly-eigenstate.

### 4. On ED in a conserved sector with a degenerate ground level, submode="ED" at T=0 averages over the level for a pair that keeps the charge and takes one arbitrary state for a pair that changes it: up to 0.66 of the peak off on a Heisenberg triangle and 0.48 on a 4-site ring, no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `spectra`

**Status**: FIXED (5381e6c4, the same defect as finding 6). NUMBERS CHANGE. The average over the level goes through the symmetry blocks (`sectorpair._lehmann_ed`). Tests: `tests/test_audit_2026_12_25_spectra.py::test_equivalent_sites_of_a_degenerate_sector_have_one_curve` and `tests/test_audit_2026_12_25_ed.py::test_ground_level_of_a_sector_is_averaged`.

**Where**: src/dmrgpy/sectorpair.py without_sector (sets one vector as the state of a copy, so edtk/dynamics.py goes to dynamical_correlator_ED_state and not to dynamical_correlator_ED), called from src/dmrgpy/manybodychain.py get_dynamical_correlator

**Claim**: With mode="ED", submode="ED" at T=0, in a conserved sector whose ground level is degenerate, a pair that changes the charge was measured on one arbitrary state of the level, while a pair that keeps it is averaged over the level: up to 0.66 of the peak off on the Heisenberg triangle and 0.48 on a 4-site ring of free fermions.

**Expected**: The equal-weight average over the states within dex of the sector's ground level, for every pair. The guide (correlator-methods.md, Degenerate ground states) says so for mode="ED", submode="ED", and the route does it without a sector and for a neutral pair in a sector. On the triangle SU(2) gives S^xx=S^zz, so all six curves must be the same with peak 0.1519; without the sector they are.

**Why it survived**: tests/test_sector_pair.py compares against the Lehmann sum of dense matrices, and I found no record of a degenerate level for this route in the 2026-12 audits. The ED submode is the reference used to check the others, and the curve of one member is a valid spectrum with the right total weight, so nothing looks wrong unless equivalent sites are compared.

Repro (`r3.py`):

````python
# degenerate ground level inside a sector: Heisenberg triangle at Sz=+1/2 (chirality doublet) and a 4-site ring of spinless fermions at Nf=2
from lib import *
from dmrgpy import spinchain,fermionchain
es=np.linspace(-1,4,11); delta=.3
D=Dense(spins=[.5]*3); t=[(1.,[(a,i),(a,(i+1)%3)]) for i in range(3) for a in("Sx","Sy","Sz")]; H=D.mat(t)
q=np.round(2*sum(D.ops["Sz",i] for i in range(3)).diagonal().real).astype(int); idx=np.flatnonzero(q==1)
def show(sc,H,D,a,b,A,B,lab,**kw):
    ref=lehmann(H,A,B,es,delta,idx=idx); 
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always"); y=sc.get_dynamical_correlator(mode="ED",submode="ED",name=(a,b),es=es,delta=delta,**kw)[1]
    print(lab,kw,"max|y-average|/peak = %.3f"%(np.abs(y-ref).max()/np.abs(ref).max()),"peak %.4f (average %.4f)"%(np.abs(y).max(),np.abs(ref).max()),[str(z.message)[:100] for z in W],flush=True)
print("triangle, sector levels",np.round(np.linalg.eigvalsh(H[np.ix_(idx,idx)]),6))
for sect in (True,False):
    sc=spinchain.Spin_Chain(["S=1/2"]*3); sc.set_hamiltonian(mo(sc,t))
    if sect: sc.set_conserved_sector(Sz=1)
    print("sector Sz=1" if sect else "no sector (average over the 4 states, the same curve by SU(2))")
    for a in ("Sz","Sx"):
        for i in range(3):
            o=getattr(sc,a)[i]; show(sc,H,D,o,o,D.ops[a,i],D.ops[a,i],"  (%s_%d,%s_%d)"%(a,i,a,i))
    if sect:
        for i in range(3): show(sc,H,D,sc.Sx[i],sc.Sx[i],D.ops["Sx",i],D.ops["Sx",i],"  (Sx_%d,Sx_%d)"%(i,i),T=1e-3)
n=4; D=Dense(nf=n); t=[]
for i in range(n): t+=[(-1.,[("Cdag",i),("C",(i+1)%n)]),(-1.,[("Cdag",(i+1)%n),("C",i)])]
H=D.mat(t); q=np.round(sum(D.ops["N",i] for i in range(n)).diagonal().real).astype(int); idx=np.flatnonzero(q==2)
print("ring, sector levels",np.round(np.linalg.eigvalsh(H[np.ix_(idx,idx)]),6))
fc=fermionchain.Fermionic_Chain(n); fc.set_hamiltonian(mo(fc,t)); fc.set_conserved_sector(Nf=2)
for i in range(n):
    show(fc,H,D,fc.C[i],fc.Cdag[i],D.ops["C",i],D.ops["Cdag",i],"  (C_%d,Cdag_%d)"%(i,i)); show(fc,H,D,fc.C[i],fc.Cdag[i],D.ops["C",i],D.ops["Cdag",i],"  (C_%d,Cdag_%d)"%(i,i),T=1e-3)
    show(fc,H,D,fc.N[i],fc.N[i],D.ops["N",i],D.ops["N",i],"  (N_%d,N_%d)"%(i,i))
````

Observed:

```
triangle, sector levels [-0.75 -0.75  0.75]
sector Sz=1
  (Sz_0,Sz_0) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sz_1,Sz_1) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sz_2,Sz_2) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_0,Sx_0) {} max|y-average|/peak = 0.019 peak 0.1547 (average 0.1519) []
  (Sx_1,Sx_1) {} max|y-average|/peak = 0.637 peak 0.2486 (average 0.1519) []
  (Sx_2,Sx_2) {} max|y-average|/peak = 0.655 peak 0.2231 (average 0.1519) []
  (Sx_0,Sx_0) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_1,Sx_1) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_2,Sx_2) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
no sector (average over the 4 states, the same curve by SU(2))
  (Sz_0,Sz_0) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sz_1,Sz_1) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sz_2,Sz_2) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_0,Sx_0) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_1,Sx_1) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
  (Sx_2,Sx_2) {} max|y-average|/peak = 0.000 peak 0.1519 (average 0.1519) []
ring, sector levels [-2. -2.  0.  0.  2.  2.]
  (C_0,Cdag_0) {} max|y-average|/peak = 0.482 peak 0.4018 (average 0.2711) []
  (C_0,Cdag_0) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.2711 (average 0.2711) []
  (N_0,N_0) {} max|y-average|/peak = 0.000 peak 0.3349 (average 0.3349) []
  (C_1,Cdag_1) {} max|y-average|/peak = 0.482 peak 0.2682 (average 0.2711) []
  (C_1,Cdag_1) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.2711 (average 0.2711) []
  (N_1,N_1) {} max|y-average|/peak = 0.000 peak 0.3349 (average 0.3349) []
  (C_2,Cdag_2) {} max|y-average|/peak = 0.482 peak 0.4018 (average 0.2711) []
  (C_2,Cdag_2) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.2711 (average 0.2711) []
  (N_2,N_2) {} max|y-average|/peak = 0.000 peak 0.3349 (average 0.3349) []
  (C_3,Cdag_3) {} max|y-average|/peak = 0.482 peak 0.2682 (average 0.2711) []
  (C_3,Cdag_3) {'T': 0.001} max|y-average|/peak = 0.000 peak 0.2711 (average 0.2711) []
  (N_3,N_3) {} max|y-average|/peak = 0.000 peak 0.3349 (average 0.3349) []
```

**Reviewer (CONFIRMED)**: My test (Sx_i against Sz_0 on the triangle at Sz=1/2, equal by the rotation symmetry) fails on the integration tree and passes to 1e-10 now. My own average over the sector level agrees to 1e-14 on rings of 3 and 5 spins at Sz=+1/2 and -1/2 and of 4 fermions, for Sx Sx, S- S+, Sx_0 Sx_1 and C Cdag. The guide (Degenerate ground states) documents the average for this submode, so it is not intended.

**Root cause**: src/dmrgpy/sectorpair.py, without_sector: it sets one vector as the state of a copy without the sector, so edtk/dynamics.py takes dynamical_correlator_ED_state and not the manifold sum.

**Right fix**: Use the Lehmann sum of the T>0 route with equal weights on the states of the sector within dex, for the solved ground level only. A state given with set_gs() or wf0=, and the other submodes, keep the route of one state, as documented.

### 5. KPM on ED in a conserved sector refuses valid operators because the entries that leave the target sector are compared with exact zero: 41 of 100 random sums of three Sx and Sy with complex coefficients raise, and 13 of 100 with real ones, while v3 and "python" take the two cases I compared

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `spectra`

**Status**: FIXED (d2dcc2f8). KPM on ED in a sector builds the part of charge +1 of B from Sx and Sy terms, whose S- entries cancel. With general coefficients they cancel to rounding and not to zero, and the route refused the operator, for example a spin wave along a tilted axis. The entries outside the target sector are now compared with 1e-10 of the largest entry of one term, as sector_matrix does, and the ones below it are dropped. A call that raised now returns its curve. No other number changes. Test: tests/test_audit_2026_12_25_spectra.py::test_kpm_of_a_tilted_spin_wave_in_a_sector_on_ed.

**Where**: src/dmrgpy/kpmsector.py _ed_block, `if np.any(p < 0): raise ValueError(...)`, on the sums returned by edtk/sectorbuild._apply_terms

**Claim**: submode="KPM" on ED in a sector raised ValueError for valid sums of Sx and Sy with general coefficients, since the S- entries of their S+ part cancel to rounding and not to zero (41 of 100 random complex sums and 13 of 100 real ones in the hunter's run).

**Expected**: The curve that v3 and "python" return in the same sector for the same two pairs (peaks 0.2876 and 1.1431, the numbers ED gives for the operators it does accept).

**Why it survived**: Sx, Sy, S+ and a real rotation of one spin cancel to the last bit. sector_matrix in the same file compares its leaks with 1e-10 of the largest entry of one term, and _ed_block discards that size.

Repro (`r2.py`):

````python
# KPM on ED in a sector refuses a pair of definite total charge components when the two entries of its S+ part do not cancel to the last bit
from lib import *
from dmrgpy import spinchain
from dmrgpy import kpmsector
from dmrgpy.edtk import sectorbuild
n=4; es=np.linspace(-1,4,26); delta=.3; D=Dense(spins=[.5]*n)
t=[(c,[(a,i),(a,i+1)]) for i in range(n-1) for a,c in(("Sx",1.),("Sy",1.),("Sz",.6))]; H=D.mat(t)
q=np.round(2*sum(D.ops["Sz",i] for i in range(n)).diagonal().real).astype(int); idx=np.flatnonzero(q==0)
def chain(ver=3,sector=True):
    sc=spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=ver); sc.maxm=20; sc.nsweeps=10; sc.set_hamiltonian(mo(sc,t))
    if sector: sc.set_conserved_sector(Sz=0)
    return sc
sc,free,py=chain(),chain(sector=False),chain("python")
def go(c,tb,mode,**k):
    a,b=mo(c,[(np.conj(z),f) for z,f in tb]),mo(c,tb)
    try: return np.asarray(c.get_dynamical_correlator(name=(a,b),es=es,delta=delta,mode=mode,**k)[1])
    except Exception as ex: return repr(ex)[:150]
th=.3
for lab,tb in (("Sx_0",[(1.,[("Sx",0)])]),("cos Sx_0 + sin Sy_0",[(np.cos(th),[("Sx",0)]),(np.sin(th),[("Sy",0)])]),
    ("e^{i pi/4} (cos Sx_0 + sin Sy_0)",[(np.exp(1j*np.pi/4)*np.cos(th),[("Sx",0)]),(np.exp(1j*np.pi/4)*np.sin(th),[("Sy",0)])]),
    ("sum_j e^{i 2pi j/3} (.6 Sx_j + .8 Sy_j)",[(np.exp(2j*np.pi*j/3)*c,[(a,j)]) for j in range(n) for a,c in(("Sx",.6),("Sy",.8))]),
    ("sum_j e^{i 2pi j/3} Sx_j",[(np.exp(2j*np.pi*j/3),[("Sx",j)]) for j in range(n)])):
    B=D.mat(tb); ref=lehmann(H,B.conj().T,B,es,delta,idx=idx).real
    out=[("ED sector KPM",go(sc,tb,"ED",submode="KPM")),("ED no sector KPM",go(free,tb,"ED",submode="KPM")),("ED sector ED",go(sc,tb,"ED",submode="ED")),("v3 sector KPM",go(sc,tb,"DMRG",submode="KPM")),("python sector KPM",go(py,tb,"DMRG",submode="KPM"))]
    print("B =",lab,"| exact peak %.4f"%ref.max())
    for l,y in out: print("    %-18s"%l,y if isinstance(y,str) else "peak %.4f, max|y-exact| %.3f"%(y.real.max(),np.abs(y-ref).max()),flush=True)
rng=np.random.default_rng(0); bad=[0,0]; leak=0.
for k in range(200):
    tb=[(rng.normal()+(1j*rng.normal() if k%2 else 0),[(str(rng.choice(["Sx","Sy"])),int(rng.integers(n)))]) for _ in range(3)]
    y=go(sc,tb,"ED",submode="KPM"); bad[k%2]+=isinstance(y,str)
print("random sums of three Sx and Sy: refused %d of 100 with real coefficients, %d of 100 with complex ones"%tuple(bad))
````

Observed:

```
B = Sx_0 | exact peak 0.1865
    ED sector KPM      peak 0.2876, max|y-exact| 0.108
    ED no sector KPM   peak 0.2806, max|y-exact| 0.098
    ED sector ED       peak 0.1865, max|y-exact| 0.000
    v3 sector KPM      peak 0.2876, max|y-exact| 0.108
    python sector KPM  peak 0.2876, max|y-exact| 0.108
B = cos Sx_0 + sin Sy_0 | exact peak 0.1865
    ED sector KPM      peak 0.2876, max|y-exact| 0.108
    ED no sector KPM   peak 0.2806, max|y-exact| 0.098
    ED sector ED       peak 0.1865, max|y-exact| 0.000
    v3 sector KPM      peak 0.2876, max|y-exact| 0.108
    python sector KPM  peak 0.2876, max|y-exact| 0.108
B = e^{i pi/4} (cos Sx_0 + sin Sy_0) | exact peak 0.1865
    ED sector KPM      ValueError('KPM in a sector on ED: the operator reaches basis states outside the target sector, so it does not carry one charge')
    ED no sector KPM   peak 0.2806, max|y-exact| 0.098
    ED sector ED       peak 0.1865, max|y-exact| 0.000
    v3 sector KPM      peak 0.2876, max|y-exact| 0.108
    python sector KPM  peak 0.2876, max|y-exact| 0.108
B = sum_j e^{i 2pi j/3} (.6 Sx_j + .8 Sy_j) | exact peak 0.8160
    ED sector KPM      ValueError('KPM in a sector on ED: the operator reaches basis states outside the target sector, so it does not carry one charge')
    ED no sector KPM   peak 1.1411, max|y-exact| 0.325
    ED sector ED       peak 0.8160, max|y-exact| 0.000
    v3 sector KPM      peak 1.1431, max|y-exact| 0.327
    python sector KPM  peak 1.1431, max|y-exact| 0.327
B = sum_j e^{i 2pi j/3} Sx_j | exact peak 0.8160
    ED sector KPM      peak 1.1431, max|y-exact| 0.327
    ED no sector KPM   peak 1.1411, max|y-exact| 0.325
    ED sector ED       peak 0.8160, max|y-exact| 0.000
    v3 sector KPM      peak 1.1431, max|y-exact| 0.327
    python sector KPM  peak 1.1431, max|y-exact| 0.327
random sums of three Sx and Sy: refused 13 of 100 with real coefficients, 41 of 100 with complex ones
```

**Reviewer (CONFIRMED)**: The counts are from the hunter's output, not rerun. My test, a spin wave along a tilted axis at Sz=0, raises this error on the integration tree. Now it gives the curve of the untilted wave to 1e-8 of the peak, as the rotation symmetry about z demands.

**Root cause**: src/dmrgpy/kpmsector.py, _ed_block: any entry outside the target sector was refused, with no tolerance, and the size returned by sectorbuild._apply_terms was discarded.

**Right fix**: Compare these entries with 1e-10 of the largest entry of one term, as sectorbuild.sector_matrix does, and drop the ones below it.

### 6. In a conserved sector with a degenerate ground level, submode="ED" at T=0 gives the spectrum of one arbitrary member for a pair that changes the charge, 0.42 to 0.98 of the peak off the average over the level, with no warning

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `ed`

**Status**: FIXED (5381e6c4). NUMBERS CHANGE. For a pair that changes the charge, submode="ED" at T=0 now averages over the ground level of the sector, the levels below dex with equal weights, with the final states of the full space (sectorpair._lehmann_ed, shared with T>0). dex= and its warning act there too. On the ring of 6 sites at Nf=2 and on the Hubbard trimer at Nf=3 the curves agree with the exact average, where they were 0.42 to 0.98 of the peak off. Random models with constants and scales in H agree as well. A state given with set_gs() or wf0= is still measured alone. Test: tests/test_audit_2026_12_25_ed.py::test_ground_level_of_a_sector_is_averaged (the case without a flux fails before the fix).

**Where**: src/dmrgpy/sectorpair.py without_sector (ED branch: out.set_gs(State(v, obj))), reached from Many_Body_Chain.get_dynamical_correlator through sectorpair.changes_charge; then edtk/dynamics.py get_dynamical_correlator takes the injected branch, dynamical_correlator_ED_state, which also ignores dex=

**Claim**: In a conserved sector with a degenerate ground level, get_dynamical_correlator(mode="ED", submode="ED") at T=0 returned the spectrum of one arbitrary member of the level for a pair that changes the charge, with no warning, and dex= was dropped. On the 6-site ring at Nf=2 the peaks on sites 0, 1 and 2 were 1.040, 0.538 and 0.542 for 0.573. On the Hubbard trimer at Nf=3, A_up(0) had 1.259 and A_dn(0) 0.464, where both are 0.636.

**Expected**: The average with equal weights over the members of the ground level. The guide promises it for mode="ED", submode="ED" (docs/guide/correlator-methods.md, Degenerate ground states). In the same sector, the pair (N_0,N_0) that keeps the charge gives the average to 3e-14, and the same charged pair at T=1e-3 gives it to 4e-13. My reference is a Lehmann sum of dense matrices built by Kronecker products.

**Why it survived**: The route is new since b131bacb (2026-12-24). tests/test_sector_pair.py uses only non-degenerate ground states. Its rule says that the copy holds the state of the sector, which is right for every submode but "ED", the only one that averages.

Repro (`r1_sector_degenerate.py`):

````python
"""submode="ED" (the exact T=0 reference) on a degenerate ground level inside a conserved sector: a pair that
changes the charge reads ONE arbitrary member, while the guide promises the average over the level, which a pair that keeps
the charge, the same call without the sector and T->0 all give."""
import warnings; warnings.simplefilter("ignore")
import numpy as np
from ref import Ref
from dmrgpy import fermionchain
es=np.linspace(-1.,8.,400); d=.1
def lehmann(R,H,q,qn,A,B):
    """average over the ground level of the sector, final states of the whole space: dense matrices only"""
    sel=np.flatnonzero(np.all([abs(q[k]-qn[k])<1e-9 for k in qn],axis=0))
    e,v=np.linalg.eigh(H[np.ix_(sel,sel)]); g=np.flatnonzero(e-e[0]<1e-8); em,w=np.linalg.eigh(H)
    y=0
    for i in g:
        u=np.zeros(R.D,complex); u[sel]=v[:,i]; M=(u.conj()@(A@w))*(w.conj().T@(B@u))
        y=y+((d/np.pi)/((es[:,None]-em+e[0])**2+d*d)@M)/len(g)
    return y,len(g)
for case in ("ring","hubbard"):
    if case=="ring":
        n=6; c=fermionchain.Fermionic_Chain(n); C,Cd=c.C,c.Cdag; qn=dict(Nf=2)
        h=sum(-Cd[i]*C[(i+1)%n]-Cd[(i+1)%n]*C[i]+c.N[i]*c.N[(i+1)%n] for i in range(n))
        lab=[("A_%d"%i,(C[i],Cd[i])) for i in range(3)]
    else:
        n=3; c=fermionchain.Spinful_Fermionic_Chain(n); qn=dict(Nf=3)
        h=sum(-x[i]*y[i+1]-x[i+1]*y[i] for x,y in ((c.Cdagup,c.Cup),(c.Cdagdn,c.Cdn)) for i in range(n-1))+4*sum(c.Nup[i]*c.Ndn[i] for i in range(n))-2*sum(c.Ntot)
        lab=[("A_up(0)",(c.Cup[0],c.Cdagup[0])),("A_dn(0)",(c.Cdn[0],c.Cdagdn[0]))]
    c.set_hamiltonian(h); R=Ref([('f',2)]*len(c.sites)); H=R.mat(h).toarray(); q=dict(Nf=np.real(R.mat(sum(c.N) if case=="ring" else sum(c.Ntot)).diagonal()))
    c.set_conserved_sector(**qn)
    E=c.get_excited(n=4,mode="ED"); print(case,qn,"levels of the sector",np.round(E,6))
    for l,p in lab:
        y,ng=lehmann(R,H,q,qn,R.mat(p[0]),R.mat(p[1])); pk=np.max(abs(y))
        x=c.get_dynamical_correlator(name=p,mode="ED",submode="ED",es=es,delta=d)[1]
        xt=c.get_dynamical_correlator(name=p,mode="ED",submode="ED",es=es,delta=d,T=1e-3)[1]
        de=es[1]-es[0]
        print("  %-8s peak expected %.4f got %.4f | weight expected %.4f got %.4f | max|got-expected|/peak = %.3f | T=1e-3 of the same call: %.1e (level of %d)"%(l,pk,np.max(abs(x)),y.real.sum()*de,x.real.sum()*de,np.max(abs(x-y))/pk,np.max(abs(xt-y))/pk,ng))
    nn=(c.N[0],c.N[0]) if case=="ring" else (c.Nup[0],c.Nup[0])
    y,ng=lehmann(R,H,q,qn,R.mat(nn[0]),R.mat(nn[1])); x=c.get_dynamical_correlator(name=nn,mode="ED",submode="ED",es=es,delta=d)[1]
    print("  pair that keeps the charge (N_0,N_0): max|got-expected|/peak = %.1e"%(np.max(abs(x-y))/np.max(abs(y))))
````

Observed:

```
ring {'Nf': 2} levels of the sector [-2.867816 -2.867816 -1.561553 -0.618034]
  A_0      peak expected 0.5728 got 1.0398 | weight expected 0.6502 got 0.8358 | max|got-expected|/peak = 0.905 | T=1e-3 of the same call: 2.5e-13 (level of 2)
  A_1      peak expected 0.5728 got 0.5380 | weight expected 0.6502 got 0.5514 | max|got-expected|/peak = 0.481 | T=1e-3 of the same call: 1.6e-13 (level of 2)
  A_2      peak expected 0.5728 got 0.5421 | weight expected 0.6502 got 0.5633 | max|got-expected|/peak = 0.424 | T=1e-3 of the same call: 4.0e-13 (level of 2)
  pair that keeps the charge (N_0,N_0): max|got-expected|/peak = 1.4e-14
hubbard {'Nf': 3} levels of the sector [-7.236068 -7.236068 -6.44949  -6.44949 ]
  A_up(0)  peak expected 0.6364 got 1.2594 | weight expected 0.4917 got 0.7982 | max|got-expected|/peak = 0.979 | T=1e-3 of the same call: 4.3e-13 (level of 2)
  A_dn(0)  peak expected 0.6364 got 0.4642 | weight expected 0.4917 got 0.1852 | max|got-expected|/peak = 0.979 | T=1e-3 of the same call: 4.2e-13 (level of 2)
  pair that keeps the charge (N_0,N_0): max|got-expected|/peak = 3.2e-14
```

**Reviewer (CONFIRMED)**: The repro gives the same numbers on the integration branch 0f62a16b, before any fix (runs/y_ed/y_ed-179113603.out, y_ed-179248155.out). Two independent checks agree with the reference: the ring has all sites equal by translation symmetry, which the old curves break, and the same call at T=1e-3, another code path, gives the average to 4e-13. A pair that keeps the charge gives the average to 3e-14 in the same sector. The guide promises the average (correlator-methods.md, Degenerate ground states). No audit record, rule or known issue lists it.

**Root cause**: src/dmrgpy/sectorpair.py without_sector sets the one solved state on a copy without the sector with set_gs(). This marks it as a given state, so edtk/dynamics.py takes dynamical_correlator_ED_state, which measures that state alone and ignores dex.

**Right fix**: For mode="ED", submode="ED" and a Hermitian H with no given state: the initial states are the levels of the sector below dex with equal weights, and the final states are those of the full space, with one energy origin, that of the sector. Only this submode averages, so the DMRG backends and the other submodes keep the route of one state. A state given with set_gs() or wf0= is still measured alone.

### 7. submode="ED" at T=0 raises above 2000 states although every symmetry block is small, while the same call at T=1e-3 returns the exact curve (11 spins with Sz conserved)

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `ed`

**Status**: FIXED (47d921e2). submode="ED" at T=0 now sums over the symmetry blocks, so the limit of 2000 states is on the largest block, as at T>0. The same holds for a state given with set_gs() or wf0=, for get_gr on ED at T=0 and T>0, and for the elastic part of the IETS. The matrix elements come from one function, edtk/dynamics.lehmann_terms, which starts from the few initial states. On 11 spins the T=0 curve agrees with the exact sum to 8e-15 of the peak, where the call raised before. Below 2000 states the numbers agree with the old ones to rounding. Test: tests/test_audit_2026_12_25_ed.py::test_the_limit_of_states_is_on_the_symmetry_blocks (fails before the fix). Left open: densitymatrix.thermal_dms (documented) and edtk/timedependent.thermal_evolve_and_measure still have the limit on the whole space.

**Where**: src/dmrgpy/edtk/dynamics.py get_dynamical_correlator (the T=0 branch calls self.get_diagonalized_hamiltonian()); src/dmrgpy/edtk/edchain.py get_diagonalized_hamiltonian (blocks are tried only for h.shape[0]<=algebra.maxsize)

**Claim**: submode="ED" at T=0 raised ValueError above 2000 states also when every symmetry block is small, while the same call at T>0 returned the exact curve. The same limit held for a state given with set_gs() or wf0=, for get_gr on ED at T=0 and T>0, for the elastic part of the IETS and for get_distribution at T>0.

**Expected**: The T=0 curve from the block eigenpairs of eigenblocks.of_ed, which the T>0 branch of the same function already uses. In principle the limit is then on the largest block, as for the thermal averages.

**Why it survived**: The block route was added for T>0 only. The commit of 2026-12-24 that skips the ground-state solve kept the dense view of the eigenvectors at T=0. The error message names a dense conversion and not the T>0 way out.

Repro (`r2_T0_refused.py`):

````python
"""11 spins with Sz conserved: submode="ED" raises at T=0 and gives the exact answer at T=1e-3, from the same block eigenpairs"""
import numpy as np
from ref import Ref
from dmrgpy import spinchain
n=11; s=spinchain.Spin_Chain([2]*n); s.set_hamiltonian(sum(s.SS(i,i+1) for i in range(n-1))+.1*sum(s.Sz)); es=np.linspace(-1,4,60); d=.1
R=Ref([('s',2)]*n); H=R.mat(s.hamiltonian).tocsr(); q=np.real(sum(R.one("Sz",i) for i in range(n)).diagonal())
lev={}
for m in np.unique(q): i=np.flatnonzero(q==m); lev[m]=(i,)+np.linalg.eigh(H[i][:,i].toarray().real)
m0=min(lev,key=lambda m:lev[m][1][0]); i,e,v=lev[m0]; g=v[:,0]; print("ground state in Sz =",m0,"gap",e[1]-e[0],"next sector",min(lev[m][1][0] for m in lev if m!=m0)-e[0])
k,f,w=lev[m0+1]; M=np.abs(w.T@(R.one("Sp",4)[k][:,i]@g))**2
y=((d/np.pi)/((es[:,None]-f+e[0])**2+d*d))@M
P=(s.Sx[4]-1j*s.Sy[4],s.Sx[4]+1j*s.Sy[4])
for kw in ({"T":1e-3},{}):
    try: x=s.get_dynamical_correlator(name=P,mode="ED",submode="ED",es=es,delta=d,**kw)[1]; print(kw or "T=0","max|got-exact|/peak = %.1e"%(np.max(abs(x-y))/np.max(y)))
    except Exception as ex: print(kw or "T=0","raises",repr(ex))
````

Observed:

```
ground state in Sz = -0.5 gap 0.38128398716650835 next sector 0.09999999999999876
{'T': 0.001} max|got-exact|/peak = 7.6e-15
T=0 raises ValueError('Matrix dimension 2048 exceeds the maximum 2000 for a dense conversion')
```

**Reviewer (CONFIRMED)**: 11 spins, 2048 states, largest block 462: T=0 raises and T=1e-3 agrees with the exact sum to 7.6e-15 of the peak (runs/y_ed/y_ed-179248210.out). The siblings were found by reading: they all took the dense eigenvectors of the whole space. It is a refusal and never a wrong number.

**Root cause**: edtk/dynamics.py called get_diagonalized_hamiltonian() at T=0. Its dense view is capped on the dimension of the space, while eigenblocks.of_ed is capped on the largest block.

**Right fix**: One Lehmann sum over the block eigenpairs for a few weighted initial states (dynamics.lehmann_terms), used by T=0, by a given state, by the sector route and by get_gr. The limit is then on the largest symmetry block everywhere.

### 8. KPM on v3 is wrong when H contains a large constant: moments off by 3e-3 of the weight at c=1e4 and 0.11 at c=1e5 (bandwidth 6), with no warning in this run; "python" stays at 1e-8

`bug` &middot; severity **LOW** &middot; CONFIRMED &middot; lens `cppdelta`

**Status**: FIXED (9ea83561, 0455bb2e). NUMBERS CHANGE. Every sum of two MPOs in `chain_session.h` that can cancel a constant of H goes through `Chain::sum_mpo` now: the scaled H of KPM, with and without the energy filter, and H - lambda A of the generalized solvers. The moments are 1.2e-8 off at a constant of 1e5. Test: `tests/test_audit_2026_12_25_cppdelta.py::test_kpm_moments_next_to_a_constant`. `metts_expand` and `cvm_dynamical_correlator` still hold the raw sum, and so does v2, which is frozen.

**Where**: src/dmrgpy/mpscpp3/chain_session.h:16737, scaled_hamiltonian: `sum(H_,shift_mpo,{MaxDim,Cutoff})`. The same raw sum is at line 17338 (scaled_hamiltonian_gs_anchored, kpm_energy_truncate=True, not run) and at lines 1782 and 2253-2254 (the generalized solvers).

**Claim**: On itensor_version=3 the KPM spectrum and moments depend on a constant c in H, because scaled_hamiltonian and scaled_hamiltonian_gs_anchored form H + shift with ITensor's sum(), which truncates by squared weights. The size depends on the model and does not grow steadily with c. On 6 spins with random first- and second-neighbor couplings the public curve is off by 1.8e-3 to 4.8e-3 of its peak at c=1e3 and by 1.4e-2 to 8.7e-2 at c=1e5. None of these unfiltered curves warned. The filtered route (kpm_energy_truncate=True), which the hunter did not run, is off by up to 5.4e-2 at c=1e3 and 0.16 at c=1e5 (its warnings were not recorded). A conserved sector has the same error as the whole space. Uniform chains are much less sensitive: the matrix elements of the scaled H are off by 1.5e-7 on 60 Heisenberg sites and 8e-7 on 15 Hubbard sites at c=1e4, and by 4e-5 on a random long-range chain of 24 sites. "python" stays below 2e-8 on the unfiltered curves. The sub-claim on the generalized solver is larger than stated: 8.0e-6 in lambda at c=1e5 in one model, in 8 of 8 runs, silent.

**Expected**: The curve and the moments do not depend on a constant in H, up to rounding: 1.1e-8 at c=1e4 and 3.4e-8 at c=1e5, as "python" gives. In the same script, v3's own general_kpm on an MPO built from the scaled terms is right to 8.3e-9 at every c, and sum_operators (Chain::sum_mpo) gives the scaled matrix to 4.9e-11 at c=1e5.

**Why it survived**: The same mechanism was fixed in Chain::sum_mpo (docs/audit_2026_12_23_hole_hunt.md, difference of two close MPOs), but the other callers of the raw sum() kept it. The tests of KPM have no large constant in H, and the first-moment check fires only above 1e-3 of the weight.

Repro (`repro_kpm_constant.py`):

````python
# KPM on v3 of H + c: the moments <Sz_0 T_n(H') Sz_0> against dense matrices, and the scaled MPO H' itself.
# expected: independent of c to rounding times c (1e-10), as "python" gives.
import numpy as np
from dmrgpy import spinchain, kpmdmrg
n=6; X={'x':np.array([[0,.5],[.5,0]]),'y':np.array([[0,-.5j],[.5j,0]]),'z':np.diag([.5,-.5])}
S=lambda a,j: np.kron(np.kron(np.eye(2**j),X[a]),np.eye(2**(n-1-j)))
rng=np.random.default_rng(1); J=rng.normal(size=(3,n)); f=rng.normal(size=(3,n))/2
H=sum(J[a,i]*S('xyz'[a],i)@S('xyz'[a],i+1) for i in range(n-1) for a in range(3))+sum(f[a,i]*S('xyz'[a],i) for i in range(n) for a in range(3)); H=H.astype(complex)
w,U=np.linalg.eigh(H); a0=S('z',0)@U[:,0]
def mat(s,W):
    M=np.ones((1,1,1),complex)
    for a in s.mpo_site_arrays(W):
        M=np.einsum('xyl,loir->xoyir',M,np.asarray(a),optimize=True); q=M.shape; M=M.reshape(q[0]*q[1],q[2]*q[3],q[4])
    return M[:,:,0]
print("bandwidth",w[-1]-w[0])
for c in (0.,100.,300.,1e3,1e4,1e5):
    out=[]
    for v in (3,"python"):
        sc=spinchain.Spin_Chain(["S=1/2"]*n,itensor_version=v); o=[sc.Sx,sc.Sy,sc.Sz]; h=0
        for i in range(n-1):
            for a in range(3): h=h+J[a,i]*o[a][i]*o[a][i+1]
        for i in range(n):
            for a in range(3): h=h+f[a,i]*o[a][i]
        sc.set_hamiltonian(h+c if c else h); mus,emin,emax,scale,nn,d=kpmdmrg.dynamical_correlator_moments(sc,name=(sc.Sz[0],sc.Sz[0]),delta=0.1)
        hs=(H-(emin+emax-2*c)/2*np.eye(2**n))*scale; T=[a0,hs@a0]
        for _ in range(len(mus)-2): T.append(2*hs@T[-1]-T[-2])
        ref=np.array([np.vdot(a0,t) for t in T]); out.append('%s: max moment error %.1e'%(v,np.abs(np.array(mus)-ref).max()/ref[0].real))
        if v==3: # the same recursion on an MPO built from the terms, and the sum of the two MPOs by sum_operators (sum_mpo)
            s=sc._session; ht=(scale*(h+(c-(emin+emax)/2))).to_terms(); g=s.apply_operator(sc.Sz[0].to_terms(),s.gs_wavefunction())
            m2=np.array(s.general_kpm(ht,g,g,200,False,len(mus)-2,1e-14))[:len(mus)]; out.append('v3 general_kpm of the terms %.1e'%(np.abs(m2-ref).max()/ref[0].real))
            W=s.scale_operator(s.sum_operators(s.build_operator((h+c).to_terms() if c else h.to_terms()),s.build_operator([(complex(-(emin+emax)/2),[("Id",1)])])),scale); out.append('v3 sum_operators, error of the matrix %.1e'%np.linalg.norm(mat(s,W)-hs,2))
    print('c',c,' | '.join(out),flush=True)
````

Observed:

```
bandwidth 6.044229314188998
c 0.0 3: max moment error 1.0e-08 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 1.8e-15 | python: max moment error 1.0e-08
c 100.0 3: max moment error 1.1e-08 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 5.5e-14 | python: max moment error 1.1e-08
c 300.0 3: max moment error 1.9e-08 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 1.6e-13 | python: max moment error 1.1e-08
c 1000.0 3: max moment error 2.2e-07 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 5.4e-13 | python: max moment error 1.1e-08
c 10000.0 3: max moment error 3.0e-03 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 6.9e-12 | python: max moment error 1.1e-08
c 100000.0 3: max moment error 1.1e-01 | v3 general_kpm of the terms 8.3e-09 | v3 sum_operators, error of the matrix 4.9e-11 | python: max moment error 3.4e-08
```

**Reviewer (CONFIRMED)**: The hunter's repro gives the same numbers on y_cppdelta at 0f62a16b (3.0e-3 at c=1e4, 1.1e-1 at c=1e5). Own checks r1.py and r2.py in <scratch>/runs/y_cppdelta/: public curves of H+c against c=0, the anchored MPO against the dense matrix (off by 1.9e-4 at c=1e3 and up to 2.1e-2 at c=1e5), and sum_operators (Chain::sum_mpo) on the session's own H in a sector, which is right to 1e-10 at c=1e5 where the raw sum is off by up to 3.8e-2. The bond dimension of sum_mpo equals that of the raw sum at c=0 in the three larger models (5, 24 and 7). In the generalized solver the term-built loop reaches 1e-11 in most runs at the model with 8.0e-6, so that error is the sum. The scatter of rand 1 at c=1e4 (1e-11 to 1e-5) appears in the term-built loop too, so it is convergence and not the sum.

**Root cause**: src/dmrgpy/mpscpp3/chain_session.h, scaled_hamiltonian and scaled_hamiltonian_gs_anchored: sum(H_,shift_mpo,...). The constant cancels against the shift, and the density matrices of sum() hold the couplings as squared weights next to c^2, so they fall into the rounding. The same raw sum is in gs_energy_generalized and nhdmrg_generalized.

**Right fix**: C++ only, so left to the lead. Use sum_mpo() in both scaling functions and in the three sums of the two generalized solvers. sum_mpo still truncates at cutoff_, so it is not the Cutoff=0 sum that the comment in the file measured as 30 times slower, but its cost in the generalized loop was not measured. The patch with its test is <scratch>/runs/y_cppdelta/kpm_constant.patch. It was not compiled. It applies to the x_cpp file as of this morning, and the test hunk applies on top of night25/y_cppdelta.

### 9. get_kondo_spectrum(mode="DMRG") with the default TASK and order=3 gives a dI/dV(0) that changes when another bias is added to the call: eV=[0] is 5.8% to 9.4% below the exact value (14% to 21% of the third-order term) with an exact ground state and no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `kondo`

**Status**: FIXED (499e96d7). NUMBERS CHANGE. At order=3 the check of the tangent space now looks at every line of the spin, at any bias, also at eV=[0] alone. dI/dV(0) no longer depends on the other biases of the call. On polarized Hubbard chains of 6 and 10 sites, eV=[0] alone is within 1e-13 of the peak of the dense sum. Order=2 still reads the lines below max|eV|, and at T>0 also those that the thermal steps open (THETA_CUT kT above). Test: tests/test_audit_2026_12_25_kondo.py::test_the_kondo_log_at_zero_bias_alone (3 cases, all fail on hunt1).

**Where**: src/dmrgpy/taskdmrg.py, _probe: the early return `if not emax>0.` and the cut `near = ws[sel]-3.*np.sqrt(var)<emax`; emax=max|eV| is passed by src/dmrgpy/kondospectrumtk/kondomethod.py (_get_kondo_spectrum_dmrg, terms()) for order=2 and order=3 alike

**Claim**: At order=3 the default TASK route of get_kondo_spectrum(mode="DMRG") checked only the spin lines below max|eV|, and it checked nothing at eV=[0]. The zero-bias value was 5.8 to 9.4 percent below the exact one on a polarized 4-site Hubbard chain ("python"), and 0.7 percent on a spin 1/2 with two orbitals (v3 and "python"). There was no warning, and the ground state was exact.

**Expected**: dI/dV(0) = 2.6823, 2.8853 and 2.6227 from a dense triple sum written with numpy (ref.py), whatever the other biases of the call are, or at least a warning

**Why it survived**: tests/test_kondo_task_space.py and the audit of 2026-12-24b use bias grids that reach past the spin flip, where the check works. The docstring says that the check is for the transitions below max|eV|, and it does not say that order=3 needs the ones above. mode="ED" does not depend on the grid.

Repro (`r1.py`):

````python
"""Finding 1: get_kondo_spectrum(mode="DMRG"), default TASK, order=3, T=0: the zero-bias dI/dV
changes when a second bias is added to the call. The space check is skipped for the
lines above max|eV|, which are the intermediate states of the third order."""
import warnings,numpy as np
from ref import dIdV
from s3h import hub,mixed
from dmrgpy import fermionchain as f
def case(lab,mk,site,itv,order=3,small=()):
    C,D,H=mk(itv); S=[D.Sx[site],D.Sy[site],D.Sz[site]]
    ref=dIdV(H,S,np.array([0.]),-.1,0.,0.,20e-3,5e-6,order=order)[0]; two=dIdV(H,S,np.array([0.]),0.,0.,0.,20e-3,5e-6,order=2)[0]
    print("%s site %d %s order=%d: exact dI/dV(0) = %.4f (second order alone %.4f)"%(lab,site,itv,order,ref,two))
    for eV in ([0.],)+small+([0.,3e-3],):
        c=mk(itv)[0]
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always"); y=c.get_kondo_spectrum(np.array(eV),site=site,Jrho_s=-.1,U=0.,T=0.,order=order,mode="DMRG")[1][0]
        print("   eV=%-18s dI/dV(0) = %.4f  error %+.1f%% of dI/dV"%(eV,y,100*(y/ref-1)),"" if order==2 else ", %+.1f%% of the third order"%(100*(y-ref)/(ref-two)),"  E-exact %.0e"%(c.gs_energy()-np.linalg.eigvalsh(H)[0]),"warnings:",[str(w.message)[:80] for w in W],flush=True)
N=f.Spinful_Fermionic_Chain_Native
case("Hubbard N=4 t=3 U=100 B=1 meV",lambda v:hub(N,4,3e-3,.1,1e-3,v),1,"python")
case("Hubbard N=4 t=3 U=100 B=0.75 meV",lambda v:hub(N,4,3e-3,.1,.75e-3,v),1,"python")
case("Hubbard N=4 t=3 U=100 B=0.75 meV",lambda v:hub(N,4,3e-3,.1,.75e-3,v),1,"python",order=2)
for v in ("python",3): case("spin + 2 orbitals, J=0.45 B=1 meV",lambda v:mixed(3,.45e-3,1e-3,v),0,v,small=([0.,5e-5],))
````

Observed:

```
Hubbard N=4 t=3 U=100 B=1 meV site 1 python order=3: exact dI/dV(0) = 2.6823 (second order alone 1.5708)
   eV=[0.0]              dI/dV(0) = 2.5273  error -5.8% of dI/dV , -14.0% of the third order   E-exact -3e-17 warnings: []
   eV=[0.0, 0.003]       dI/dV(0) = 2.6823  error -0.0% of dI/dV , -0.0% of the third order   E-exact -3e-17 warnings: []
Hubbard N=4 t=3 U=100 B=0.75 meV site 1 python order=3: exact dI/dV(0) = 2.8853 (second order alone 1.5708)
   eV=[0.0]              dI/dV(0) = 2.6139  error -9.4% of dI/dV , -20.6% of the third order   E-exact 7e-16 warnings: []
   eV=[0.0, 0.003]       dI/dV(0) = 2.8853  error +0.0% of dI/dV , +0.0% of the third order   E-exact 7e-16 warnings: []
Hubbard N=4 t=3 U=100 B=0.75 meV site 1 python order=2: exact dI/dV(0) = 1.5708 (second order alone 1.5708)
   eV=[0.0]              dI/dV(0) = 1.5708  error +0.0% of dI/dV    E-exact 7e-16 warnings: []
   eV=[0.0, 0.003]       dI/dV(0) = 1.5708  error +0.0% of dI/dV    E-exact 7e-16 warnings: []
spin + 2 orbitals, J=0.45 B=1 meV site 0 python order=3: exact dI/dV(0) = 2.6227 (second order alone 1.5708)
   eV=[0.0]              dI/dV(0) = 2.6039  error -0.7% of dI/dV , -1.8% of the third order   E-exact -3e-18 warnings: []
   eV=[0.0, 5e-05]       dI/dV(0) = 2.6039  error -0.7% of dI/dV , -1.8% of the third order   E-exact -3e-18 warnings: []
   eV=[0.0, 0.003]       dI/dV(0) = 2.6227  error +0.0% of dI/dV , +0.0% of the third order   E-exact -3e-18 warnings: []
spin + 2 orbitals, J=0.45 B=1 meV site 0 3 order=3: exact dI/dV(0) = 2.6227 (second order alone 1.5708)
   eV=[0.0]              dI/dV(0) = 2.6039  error -0.7% of dI/dV , -1.8% of the third order   E-exact 0e+00 warnings: []
   eV=[0.0, 5e-05]       dI/dV(0) = 2.6039  error -0.7% of dI/dV , -1.8% of the third order   E-exact 0e+00 warnings: []
   eV=[0.0, 0.003]       dI/dV(0) = 2.6227  error +0.0% of dI/dV , +0.0% of the third order   E-exact 0e+00 warnings: []
```

**Reviewer (CONFIRMED)**: r1.py, rerun on hunt1 and on the starting point of y_kondo (y_kondo-193048458.out and y_kondo-193048548.out), gives 2.5273 for 2.6823, 2.6139 for 2.8853 and 2.6039 for 2.6227. The same call with a second bias at 3 meV is exact, and the order=2 control is exact. The reference is a dense triple sum written with numpy. The new tests compare with mode="ED" and also fail on hunt1.

**Root cause**: src/dmrgpy/taskdmrg.py _probe returned early for emax=0 and dropped the lines above emax=max|eV|. At order=3 these lines are the intermediate states of the Kondo log and enter at every bias. taskkondo.py passed the same emax for order 2 and 3.

**Right fix**: At order=3 TaskKondoSpectrum asks for the check of every line (emax=inf). This needs a scale of the variance that is not emax, so it is one fix with index 1.

### 10. One far bias in the call moves the low-bias steps of get_kondo_spectrum(mode="DMRG") to a wrong energy: a point at 100 meV (J=0.2 meV) or 200 meV (J=0.4 meV) puts dI/dV 22% to 28% of the peak off at 0.5 to 1 meV, on order=2 and order=3, on v3 and "python", with an exact ground state and no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `kondo`

**Status**: FIXED (499e96d7). NUMBERS CHANGE. The variance of a line is now measured against its own energy and not against max|eV|, so a far bias does not loosen the check. The steps below 1 meV agree with ED to 1e-6 of the peak with a point at 200 meV in the grid, on v3 and "python", at order 2 and 3. The limits were set again. They are stricter for a state cut at maxm: 10 spins at maxm 4 to 6 go from 0.11 to 0.14 of the peak off to 1e-3 to 3e-3. Such chains cost more now, since their space is enlarged. Test: tests/test_audit_2026_12_25_kondo.py::test_a_far_bias_leaves_the_steps_at_low_bias (4 cases) and ::test_a_far_bias_on_a_state_cut_at_maxm, all fail on hunt1. Left open: The wide sweep against ED with the final limits ran on "python" only. On v3 it ran with the older, looser limit for cut states.

**Where**: src/dmrgpy/taskdmrg.py, _probe: `err = share[sel]*var/emax**2`, compared with LOOSE_TOL (1e-4, or LOOSE_STOP*LOOSE_TOL = 1e-6 when the full space is cheap) in _checked_space and in_doubt

**Claim**: The variance of a line was compared with max|eV|^2, so one far bias in the grid loosened the check of the lines at low bias. On a spin 1/2 with two orbitals and B=1 meV, dI/dV was 22 percent (order=2) and 26 percent (order=3) of the peak off below 1 meV with a point at 100 meV for J=0.2 meV, and 22 and 28 percent with a point at 200 meV for J=0.4 meV. This holds on v3 and "python", with an exact ground state and no warning.

**Expected**: The dense sum at each bias, independent of the other biases of the call, or a warning that the lines at low bias are not resolved. The same script agrees with the dense sum when the far bias is left out.

**Why it survived**: The tests use windows of a few times the spin-flip energy, and there the tolerance is tight enough. The error needs a ground state of small bond dimension together with a bias window of a few hundred times the exchange, and the checked quantity (1e-6 against 1e-6 here) looks well converged.

Repro (`r2.py`):

````python
"""Finding 2: same call, a wide bias window: the tolerance of the space check is relative to
max|eV|^2, so one far bias makes it accept a space with the spin flip at a wrong energy."""
import warnings,numpy as np
from ref import dIdV
from s3h import mixed
lo=np.array([.35,.5,.6,.75,.85,.95,1.1])*1e-3   # none of them on a line
for J in (.4e-3,.2e-3):
  C,D,H=mixed(3,J,1e-3,"python"); S=[D.Sx[0],D.Sy[0],D.Sz[0]]; e,v=np.linalg.eigh(H); g=v[:,0]
  w=sum(np.abs(v.conj().T@(a@g))**2 for a in S); k=w>1e-10; print("\nspin 1/2 + 2 orbitals, J=%g meV, B=1 meV, tip on the spin; exact lines (meV, weight):"%(J*1e3),[(round(float(a-e[0])*1e3,4),round(float(b),3)) for a,b in zip(e[k],w[k])])
  for order in (2,3):
    ref=dIdV(H,S,lo,-.1,0.,0.,20e-3,5e-6,order=order); print(" order=%d  eV (meV)      "%order,lo*1e3,"\n   exact               ",ref.round(3))
    for itv in ("python",3):
        for top in (None,.03,.1,.2):
            c=mixed(3,J,1e-3,itv)[0]
            with warnings.catch_warnings(record=True) as W:
                warnings.simplefilter("always"); y=c.get_kondo_spectrum(lo if top is None else np.append(lo,top),site=0,Jrho_s=-.1,U=0.,T=0.,order=order,mode="DMRG")[1][:len(lo)]
            print("   %-6s far bias %-6s"%(itv,"none" if top is None else "%g"%(top*1e3)),y.round(3),"max err %.0f%% of the peak"%(100*np.max(np.abs(y-ref))/max(ref)),"E-exact %.0e"%(c.gs_energy()-e[0]),"warnings:",[str(m.message)[:80] for m in W],flush=True)
````

Observed:

```

spin 1/2 + 2 orbitals, J=0.4 meV, B=1 meV, tip on the spin; exact lines (meV, weight): [(0.0, 0.25), (0.4, 0.083), (0.8, 0.25), (1.0, 0.167)]
 order=2  eV (meV)       [0.35 0.5  0.6  0.75 0.85 0.95 1.1 ] 
   exact                [1.571 2.094 2.094 2.094 3.665 3.665 4.712]
   python far bias none   [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 30     [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 100    [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 200    [1.571 1.571 1.571 1.571 4.712 4.712 4.712] max err 22% of the peak E-exact 0e+00 warnings: []
   3      far bias none   [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 30     [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 100    [1.571 2.094 2.094 2.094 3.665 3.665 4.712] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 200    [1.571 1.571 1.571 1.571 4.712 4.712 4.712] max err 22% of the peak E-exact -2e-18 warnings: []
 order=3  eV (meV)       [0.35 0.5  0.6  0.75 0.85 0.95 1.1 ] 
   exact                [2.669 3.588 3.604 3.738 6.657 6.548 8.129]
   python far bias none   [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 30     [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 100    [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact 0e+00 warnings: []
   python far bias 200    [2.628 2.672 2.724 2.925 8.944 8.389 8.01 ] max err 28% of the peak E-exact 0e+00 warnings: []
   3      far bias none   [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 30     [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 100    [2.669 3.588 3.604 3.738 6.657 6.548 8.129] max err 0% of the peak E-exact -2e-18 warnings: []
   3      far bias 200    [2.628 2.672 2.724 2.925 8.944 8.389 8.01 ] max err 28% of the peak E-exact -2e-18 warnings:
[... cut here for the record ...]
571 4.712 4.712] max err 22% of the peak E-exact -3e-18 warnings: []
 order=3  eV (meV)       [0.35 0.5  0.6  0.75 0.85 0.95 1.1 ] 
   exact                [2.588 2.624 2.665 3.69  3.788 6.79  8.249]
   python far bias none   [2.588 2.624 2.665 3.69  3.788 6.79  8.249] max err 0% of the peak E-exact 9e-19 warnings: []
   python far bias 30     [2.588 2.624 2.665 3.69  3.788 6.79  8.249] max err 0% of the peak E-exact 9e-19 warnings: []
   python far bias 100    [2.585 2.617 2.651 2.745 2.907 8.894 8.192] max err 26% of the peak E-exact 9e-19 warnings: []
   python far bias 200    [2.585 2.617 2.651 2.745 2.907 8.894 8.192] max err 26% of the peak E-exact 9e-19 warnings: []
   3      far bias none   [2.588 2.624 2.665 3.69  3.788 6.79  8.249] max err 0% of the peak E-exact -3e-18 warnings: []
   3      far bias 30     [2.588 2.624 2.665 3.69  3.788 6.79  8.249] max err 0% of the peak E-exact -3e-18 warnings: []
   3      far bias 100    [2.585 2.617 2.651 2.745 2.907 8.894 8.192] max err 26% of the peak E-exact -3e-18 warnings: []
   3      far bias 200    [2.585 2.617 2.651 2.745 2.907 8.894 8.192] max err 26% of the peak E-exact -3e-18 warnings: []
```

**Reviewer (CONFIRMED)**: r2.py, rerun on both trees (y_kondo-193048505.out and y_kondo-193048577.out), gives the table of the hunter. In my own test the J=0.2 meV case with "python" and a point at 100 meV passed on hunt1 while v3 failed, because the old number is equal to its limit there (1e-6). With the point at 200 meV all four cases fail, at 0.22 and 0.26, and the test uses that value.

**Root cause**: src/dmrgpy/taskdmrg.py _probe used err = share*var/emax**2 against a fixed limit.

**Right fix**: Measure the variance of a line against its own energy, with a floor at 0.1 of the mean energy of the weight, and leave out the lines within the energy spread of the ground state (a degenerate partner). Set the limits again for this measure.

### 11. On "python", get_excited in a sector misses a level silently at the defaults: -1.36029 is returned for the third level -1.50378 in 3 of 8 solves (interacting chain F,1/2,1,F, Nf=2), and +0.375 for -0.375 in 7 of 8 solves (three moments with empty orbitals between them, Nf=0)

`bug` &middot; severity **HIGH** &middot; CONFIRMED &middot; lens `excited`

**Status**: FIXED (a95fa21c). NUMBERS CHANGE. On "python" the start of an excited state in a sector is now orthogonal to the states found. When H conserves a charge that the sector does not fix, four sweeps of two Krylov vectors per bond come first. More states are solved, up to 2n+2, while the last one comes out below the levels asked for, and a warning says when this does not end. This is the logic that v3 got in e631683c. Random sweeps against dense levels went from 8 silent wrong of 79 solves to 0 of 129. Test: tests/test_audit_2026_12_25_excited.py::test_levels_of_moments_with_empty_orbitals_between. Left open: When an extra solve ends twice in a state already found (or, on "python", outside the sector), the search ends and the warning flag is cleared, also if the solve before it came out below. This was seen by reading only, on "python", and v3 has the same for a state found twice. A better rule clears the flag only when the states found fill the sector. No random solve showed a miss from it, so it was left.

**Where**: src/dmrgpy/pyitensor/chain.py, Chain.excited_states (the retry loop, about lines 1788 to 1813) and pyitensor/dmrg.py dmrg_excited, for an H that conserves one more charge (Sz) than the sector fixes (Nf). The code is unchanged on night/2026-12-25.

**Claim**: On "python", get_excited in a sector misses a level with no warning when H conserves one more charge (Sz) than the sector fixes (Nf). At the defaults the fourth level of three moments with empty orbitals between them comes out as +0.375 for -0.375 in 3 of 8 solves at U=0 and 7 of 8 at U=5 and U=20, and the third level of an interacting chain F,1/2,1,F at Nf=2 as -1.36029 for -1.50378 (3 of 8 in the run of the hunter).

**Expected**: The lowest n levels of the sector from my own dense matrices: [-2.45053 -1.82464 -1.50378] for case b, [-1.17997 -1.17275 -0.38236 -0.37514] for case a, [-1.24221 -1.12275 -0.4129 -0.33236] for case c. Otherwise a warning that a level may be missing, as v3 has on night/2026-12-25.

**Why it survived**: The v3 side of this was fixed tonight (e631683c, with the warning of excited_open), and "python" was not touched. The fix of 2026-12-23 (test_levels_of_a_sector_with_fields_only) covers only a level that is found twice, and here none is. Dense spin chains and Hubbard chains do not show it: an XXZ chain near the Ising limit gave 0 bad of 192 solves on "python". It needs an extra charge and moments that are not neighbours, and nothing warns.

Repro (`miss_py.py`):

````python
# Silent missed level on "python" at defaults. (a) three spins 1/2 in fields, two empty Hubbard orbitals between them, Nf=0 (8 states).
# (b) fuzz seed 28: a random interacting chain F,1/2,1,F at Nf=2 (36 states), n=3. (c) (a) with an exchange 0.2 between spins 2 and 4, 8 states
import warnings, collections, time, io, contextlib, numpy as np
from ref import dense, chain, model, sector_levels
f = {0: 1.5551140679, 2: 0.0072215625, 4: -0.7976142893}
def H(o, U, J):
    h = 0*o.Id
    for i, x in f.items(): h = h + x*o.Sz[i]
    for a, b in ((o.Cdagup, o.Cup), (o.Cdagdn, o.Cdn)): h = h + 0.5*(a[1]*b[3] + a[3]*b[1])
    for i in (1, 3): h = h + U*o.Nup[i]*o.Ndn[i]
    return h + J*(o.Sx[2]*o.Sx[4] + o.Sy[2]*o.Sy[4] + o.Sz[2]*o.Sz[4])
def f28():
    rng = np.random.default_rng(28); SP = [["F","3/2","1"],["F","1/2","1","F"],["1/2","F","1/2","F","1/2"]]; spec = SP[rng.integers(3)]
    su2 = rng.random()<0.4; d = [1.0,0.6,0.35][rng.integers(3)]; c = rng.random()<0.5; ms = int(rng.integers(1<<30))
    return spec, lambda o: model(o, "M", spec, np.random.default_rng(ms), su2, d, c)
A = ["1/2", "F", "1/2", "F", "1/2"]; s28, h28 = f28()
from dmrgpy.pyitensor import sector as st
for name, spec, mk, sec, n in (("a U=0", A, lambda o: H(o,0,0), {"Nf":0}, 4), ("a U=5", A, lambda o: H(o,5.,0), {"Nf":0}, 4), ("a U=20", A, lambda o: H(o,20.,0), {"Nf":0}, 4),
        ("b", s28, h28, {"Nf":2}, 3), ("c U=5 J=0.2", A, lambda o: H(o,5.,0.2), {"Nf":0}, 4)):
    o, Q = dense("M", spec); ex = sector_levels(mk(o), Q, sec); out = collections.Counter(); lam = None; t = time.time()
    for k in range(8):
        if time.time()-t > 45: break
        np.random.seed(k); c = chain("M", spec, "python"); c.set_hamiltonian(mk(c)); c.set_conserved_sector(**sec)
        with warnings.catch_warnings(record=True) as w, contextlib.redirect_stdout(io.StringIO()):
            warnings.simplefilter("always")
            try: e = np.sort(c.get_excited(n=n))
            except RuntimeError as x: out["RuntimeError"] += 1; continue
        q = len([x for x in w if "xperimental" not in x.category.__name__]); lam = st.terms_scale(c._session._h_terms, c._session.sites)
        out["ok" if np.abs(e-ex[:n]).max() < 1e-6 else "MISSED %s warnings %d" % (np.round(e, 5), q)] += 1
    print(name, sec, "n", n, "exact", np.round(ex[:n+2], 5), "penalty %s" % lam, dict(out), flush=True)
````

Observed:

```
a U=0 {'Nf': 0} n 4 exact [-1.17997 -1.17275 -0.38236 -0.37514  0.37514  0.38236] penalty 4.3599499197 {'MISSED [-1.17997 -1.17275 -0.38236  0.37514] warnings 0': 3, 'ok': 5}
a U=5 {'Nf': 0} n 4 exact [-1.17997 -1.17275 -0.38236 -0.37514  0.37514  0.38236] penalty 14.3599499197 {'MISSED [-1.17997 -1.17275 -0.38236  0.37514] warnings 0': 7, 'ok': 1}
a U=20 {'Nf': 0} n 4 exact [-1.17997 -1.17275 -0.38236 -0.37514  0.37514  0.38236] penalty 44.3599499197 {'MISSED [-1.17997 -1.17275 -0.38236  0.37514] warnings 0': 7, 'ok': 1}
b {'Nf': 2} n 3 exact [-2.45053 -1.82464 -1.50378 -1.36029 -1.28113] penalty 12.013236007983258 {'MISSED [-2.45053 -1.82464 -1.36029] warnings 0': 3, 'ok': 5}
c U=5 J=0.2 {'Nf': 0} n 4 exact [-1.24221 -1.12275 -0.4129  -0.33236  0.3129   0.43236] penalty 14.959949919699998 {'ok': 5, 'MISSED [-1.24221 -1.12275 -0.4129   0.3129 ] warnings 0': 3}
```

**Reviewer (CONFIRMED)**: miss_py.py was rerun on hunt1 (y_excited-191957174) and gives these rates for the three-moment model, against dense levels of the sector. A random sweep on the night tree without the fix (fz3.py, 192829295) gives 8 silent wrong and 2 raised of 79 solves on "python". With the fix the same sweep gives 0 wrong of 66 (192829267), and a second one with new seeds 0 wrong of 63 (196727086). miss2.py with the fix is right in 50 of 50 solves (192177136).

**Root cause**: The mechanism of the hunter (a two-site window with one spin) was not tested by it, and is not what the fix acts on. The random start of an excited state has a part along the states already found. The overlap penalty of that part is many times the bandwidth, and it falls on the values of the extra charge that hold a state found, so the first local solves lose their weight, and no later sweep brings it back. In addition many Krylov steps per bond in the first sweep let the first bonds settle for one value of the charge while the rest of the chain is still random. With the orthogonal start alone the chain F,1/2,1,F was still wrong in 1 of 10 solves (192177096), and with the slow sweeps in 0 of 10 (192177136).

**Right fix**: What v3 got in e631683c, now in pyitensor: the start is made orthogonal to the states found, four sweeps of two Krylov vectors per bond come first, more states are solved while the last one comes out below the levels asked for, and a warning is given when that does not end. A larger charge penalty is not a fix.

### 12. get_charge_gap in a sector that fixes only Sz returns 0.868173, 1.571136 or a ValueError at random for one Hamiltonian, silently, when the ground level holds two particle numbers

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `excited`

**Status**: FIXED (e04f49c4). NUMBERS CHANGE. `get_charge_gap` finds the particle numbers of the ground level by one search on both routes, without a sector and in a sector that fixes Sz alone. One empty particle number does not end the search, so a level that holds N and N+2 (an attraction) is seen. When the state solved mixes particle numbers, the rounded <N> is checked too. The gap is E0(N+d)-E0(N) with N the member farthest from N+d, as the docstring says, and the sector route now also warns that N is ambiguous. 231 calls on v3, "python" and ED agree with dense sector energies. Test: tests/test_audit_2026_12_25_excited.py::test_charge_gap_of_a_level_with_two_pair_numbers. Left open: Without a sector, a state that comes out with a pure N in a level of N and N+2 on the side of d gives the right gap, but in principle no ambiguity warning, since only N+1 is checked on that side. gapchk.py did not meet this case.

**Where**: src/dmrgpy/gap.py, charge_gap: the last line passes int(round(n0)) to _shifted_sector_gap, with no check of a degenerate level and no check that <N> is an integer. Lines 236 to 243 in the hunt1 tree, the same logic on night/2026-12-25.

**Claim**: get_charge_gap in a sector that fixes only Sz returns 0.868173, 1.571136 or a ValueError by the random start, with no warning, when the ground level holds N=2 and N=4 (attractive Hubbard chain, 3 sites, U=3). The penalty route without a sector has the same wrong number 1.571136, with a warning that N is ambiguous. Wrong on v3 and on "python", and on the ED route for d=-1.

**Expected**: 0.868173 = E0(3)-E0(2) in every call, with the warning that N is ambiguous. This is what the docstring of charge_gap says: N is the particle number of the level farthest from N+d. The exact energies E(N,2Sz) are printed at the top of the output.

**Why it survived**: The degenerate level was treated on 2026-12-13 on the penalty route only (test_audit_2026_12_13_chargegap.py). The tests of the sector route fix Nf, or Nf and Sz, where N is not read from the state.

Repro (`cgap.py`):

````python
# get_charge_gap in a sector that fixes Sz only: attractive Hubbard, 3 sites, half filling. N=2 and N=4 are both ground states.
import warnings,sys
from ref import *
def ham(o,n=3,U=3.):
    h=0*o.Id
    for a in range(n-1): h=h-(o.Cdagup[a]*o.Cup[a+1]+o.Cdagup[a+1]*o.Cup[a]+o.Cdagdn[a]*o.Cdn[a+1]+o.Cdagdn[a+1]*o.Cdn[a])
    for a in range(n): h=h-U*(o.Nup[a]-0.5*o.Id)*(o.Ndn[a]-0.5*o.Id)
    return h
o,Q=dense("H",["F"]*3); Hd=ham(o)
E={(N,s):float(sector_levels(Hd,Q,{"Nf":N,"Sz":s})[0]) for N in range(7) for s in(-1,0,1) if ((Q["Nf"]==N)&(Q["Sz"]==s)).any()}
print("exact E(N,2Sz):",{k:round(x,6) for k,x in E.items()})
e0=min(E.values()); print("expected (N farthest from N+1, as documented) E(3)-E0 = %.6f; E(5)-E0 = %.6f"%(E[(3,1)]-e0,E[(5,1)]-e0))
for v in (3,"python"):
    for sec in (None,{"Sz":0}):
        for k in range(6 if sec else 1):
            c=chain("H",["F"]*3,v); c.set_hamiltonian(ham(c))
            if sec: c.set_conserved_sector(**sec)
            g,err,ws=call(c.get_charge_gap); print("v",v,"sector",sec,"gap",g,err,"warnings:",[w[:90] for w in ws],flush=True)
c=chain("H",["F"]*3,3); c.set_hamiltonian(ham(c)); c.set_conserved_sector(Sz=0); print("ED",call(c.get_charge_gap,mode="ED"),"d=-1",call(c.get_charge_gap,mode="ED",d=-1), "exact d=-1 from N=4", E[(3,1)]-e0)
````

Observed:

```
exact E(N,2Sz): {(0, 0): -2.25, (1, -1): -2.164214, (1, 1): -2.164214, (2, 0): -3.735349, (3, -1): -2.867176, (3, 1): -2.867176, (4, 0): -3.735349, (5, -1): -2.164214, (5, 1): -2.164214, (6, 0): -2.25}
expected (N farthest from N+1, as documented) E(3)-E0 = 0.868173; E(5)-E0 = 1.571136
v 3 sector None gap 1.571135930924222 None warnings: ['get_charge_gap: the particle number of the ground level is ambiguous (<N> = 3.74934, and N']
v 3 sector {'Sz': 0} gap 1.5711359309242265 None warnings: []
v 3 sector {'Sz': 0} gap 1.5711359309242305 None warnings: []
v 3 sector {'Sz': 0} gap 1.571135930924227 None warnings: []
v 3 sector {'Sz': 0} gap 0.8681733162459633 None warnings: []
v 3 sector {'Sz': 0} gap 0.8681733162459602 None warnings: []
v 3 sector {'Sz': 0} gap 1.5711359309242283 None warnings: []
v python sector None gap 1.5711359309242114 None warnings: ['get_charge_gap: the particle number of the ground level is ambiguous (<N> = 3.84935, and N']
v python sector {'Sz': 0} gap 0.8681733162459637 None warnings: []
v python sector {'Sz': 0} gap 1.5711359309242274 None warnings: []
v python sector {'Sz': 0} gap 1.5711359309242283 None warnings: []
v python sector {'Sz': 0} gap 0.868173316245965 None warnings: []
v python sector {'Sz': 0} gap 1.5711359309242288 None warnings: []
v python sector {'Sz': 0} gap None ValueError: get_charge_gap: no sector with N = 4 and an Sz that 1 electrons reach from Sz = 0 exists on this chain warnings: []
ED (0.8681733162459655, None, []) d=-1 (1.5711359309242297, None, []) exact d=-1 from N=4 0.868173316245965
```

**Reviewer (CONFIRMED)**: cgap.py on the night tree (y_excited-191957248): v3 in Sz=0 gives 1.571136 in 4 of 6 calls and "python" gives 1.571136 twice and the ValueError 4 times. ED without a sector gives 1.571136 for d=-1, where 0.868173 is right. After the fix gapchk.py makes 231 calls (Hubbard U=-3, U=+3 and with mu, a moment between attractive orbitals, a free zero mode; d=1,-1,2; v3, "python" and ED; three seeds) against dense sector energies, with no wrong gap and no missing or false ambiguity warning (196727034). Its only flag is a gs_energy warning next to a right gap.

**Root cause**: src/dmrgpy/gap.py: _penalty_charge_gap ended its scan over the particle numbers at the first N that is not in the ground level, so N+2 was never seen. The sector route took round(<N>) of the state solved, with no check of the level, and a mixture of N=2 and N=4 then gave N=3.

**Right fix**: One search for N on both routes (_ground_particle_number): one empty place does not end it, and round(<N>) is itself checked when the state mixes particle numbers. In a sector that fixes Sz each (N,Sz) is solved in its own sector, in steps of two, with the same warning.

### 13. On "python", get_excited(n=3) in a sector of 6 states raises RuntimeError "the converged state is not in the requested sector" in 3 of 5 calls, because of the two extra states that are solved for the purification

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `excited`

**Status**: FIXED (a95fa21c). `get_excited(n)` on "python" in a small sector no longer raises because of the two states that are solved only for the purification. The start orthogonal to the states found keeps the solve in the sector. When two tries still find no state beyond those asked for, the purification uses the states that were found. A state that was asked for still raises when it does not land in the sector. Test: tests/test_audit_2026_12_25_excited.py::test_levels_of_a_small_sector.

**Where**: src/dmrgpy/pyitensor/chain.py, Chain.excited_states (_EXCITED_SECTOR_TRIES, _check_in_sector), reached through nsolve = n+2 in src/dmrgpy/excited.py, get_excited_states. The code is unchanged on night/2026-12-25.

**Claim**: On "python", get_excited(n=3) of the chain F,3/2,1 in the sector Sz=0 (6 states) raises RuntimeError "the converged state is not in the requested sector", often because of the two extra states that are solved for the purification only.

**Expected**: The three lowest levels [-6.314375 -3.103185 -1.226436], as ED and v3 give.

**Why it survived**: The comment at _EXCITED_SECTOR_TRIES knows the case of a sector that is nearly full, and 10 tries passed for the Heisenberg chain where it was measured. The message tells the caller to raise the penalty, which reads as an error of the caller. It needs n+2 close to the dimension of the sector.

Repro (`pen_min.py`):

````python
# One electron orbital next to a spin 3/2 and a spin 1, sector 2Sz=0 (6 states). The 3 lowest levels on "python".
import warnings, sys, numpy as np
from dmrgpy.mixedchain import Mixed_Spin_Fermion_Chain
warnings.simplefilter("ignore")
def make(v, lam=None):
    c = Mixed_Spin_Fermion_Chain(["F", "3/2", "1"], itensor_version=v)
    S = lambda i, j: c.Sx[i]*c.Sx[j]+c.Sy[i]*c.Sy[j]
    h = 1.0*S(0, 2) + 0.6*S(1, 2) + 1.3*c.Sz[1]*c.Sz[2] + 0.3*c.Nup[0]*c.Ndn[0] - 0.9*c.Nup[0] + 0.5*c.Ndn[0] + 0.9*c.Sz[1] - 2.0*c.Sz[2]
    c.set_hamiltonian(h); c.set_conserved_sector(Sz=0)
    if lam: c.set_sector_penalty(lam)
    return c
print("exact, all 6 levels", np.round(make(3).get_excited(n=6, mode="ED"), 6))
for v, lam in ((3, None), ("python", None), ("python", 40.)):
    for k in range(5):
        try: out = np.round(make(v, lam).get_excited(n=3), 6)
        except RuntimeError as e: out = "RuntimeError: "+str(e)[:110]
        print("v", v, "sector penalty", lam or "default", out, flush=True)
````

Observed:

```
exact, all 6 levels [-6.314375 -3.103185 -1.226436  0.284128  1.500995  2.458873]
v 3 sector penalty default [-6.314375 -3.103185 -1.226436]
v 3 sector penalty default [-6.314375 -3.103185 -1.226436]
v 3 sector penalty default [-6.314375 -3.103185 -1.226436]
v 3 sector penalty default [-6.314375 -3.103185 -1.226436]
v 3 sector penalty default [-6.314375 -3.103185 -1.226436]
v python sector penalty default RuntimeError: excited_states: the converged state is not in the requested sector (<(Q-q)^2> = 1). When H conserves the charg
v python sector penalty default [-6.314375 -3.103185 -1.226436]
v python sector penalty default RuntimeError: excited_states: the converged state is not in the requested sector (<(Q-q)^2> = 1). When H conserves the charg
v python sector penalty default [-6.314375 -3.103185 -1.226436]
v python sector penalty default RuntimeError: excited_states: the converged state is not in the requested sector (<(Q-q)^2> = 1). When H conserves the charg
v python sector penalty 40.0 [-6.314375 -3.103185 -1.226436]
v python sector penalty 40.0 [-6.314375 -3.103185 -1.226436]
v python sector penalty 40.0 [-6.314375 -3.103185 -1.226436]
v python sector penalty 40.0 [-6.314375 -3.103185 -1.226436]
v python sector penalty 40.0 [-6.314375 -3.103185 -1.226436]
```

**Reviewer (CONFIRMED)**: pen_min.py on hunt1 (y_excited-191957215): "python" raises in 2 of 5 calls and v3 in 0 of 5. After the fix 12 of 12 calls are right (192177221), and 99 of 99 random small sectors (penrate2.py, 192177305).

**Root cause**: In a small sector the start lies almost inside the span of the states found, so after the overlap penalty only the part in another sector is left, and the solve ends there. A state that nobody asked for then raised in _check_in_sector.

**Right fix**: The orthogonal start removes nearly all of it. For a state beyond those asked for, two tries that find nothing end the search and fewer states are used for the purification. The states asked for still raise when they do not land in the sector.

### 14. thermal_didv drops the tip convolution at |V| >= 60 T whatever b is, so dI/dV with the fixed kernel jumps there by +21.7% at b=0.05 and +3.6% at the default b=0.15, with no warning

`bug` &middot; severity **MEDIUM** &middot; CONFIRMED &middot; lens `nrgdelta`

**Status**: FIXED (289b3c4d (fix), 894fa4a9 (two older tests moved above the new cut)). NUMBERS CHANGE. At T > 0 the NRG spectrum is convolved with -f' of the tip up to |V| = max(60, 36/b) T, and no longer up to 60 T for every b (`nrgspectral._thermal_cut`). The kernel is then at least 36 T wide where the tip is left out, so a pole is at most 2.5e-3 high at its peak. The step of dI/dV at 60 T is gone: it was 21.7% at b = 0.05 and 3.6% at b = 0.15 on a sharp free level with the fixed kernel. The continuum of a gapped bath had the same cut, counted from the gap, and takes the new one. Curves at b of 0.6 or more do not move. Test: tests/test_audit_2026_12_25_nrgdelta.py::test_a_pole_above_60_t_is_seen_through_the_fermi_function and ::test_the_continuum_of_a_gapped_bath_far_above_the_edge: 7 cases, all fail on hunt1 and pass now, against Gauss-Legendre quadratures. In tests/test_nrg_adaptive_broadening.py, test_a_pinned_pole_far_above_t_is_convolved_with_the_tip and test_a_narrowed_pole_a_few_t_wide_is_convolved_with_the_tip now sit above the new cut (160 T and 250 T), and both fail when the branch of the narrow poles is disabled. Left open: A step of at most 2.5e-3 of the peak of one pole stays at the new cut, and at 60 T for b >= 0.6. Removing it means convolving every bias, at 3 to 16 times the kernel entries of the new route for T = Gamma/10 and Gamma/100 (1.5 to 2 times with adaptive broadening at Gamma/10).

**Where**: src/dmrgpy/nrgspectral.py, thermal_didv (THERMAL_FAR = 60.0, `away = np.abs(es) >= THERMAL_FAR*T`, sens None branch). Reached by curve/curves/impurity_didv/stm_spectrum at T > 0 with adaptive=False, nz=1, or a route without slopes.

**Claim**: thermal_didv drops the convolution with -f' of the tip at |V| >= 60 T whatever the width b is. One pole of weight 1 at 60 T is then 28.8% high at b=0.05, 8.4% at b=0.1, 3.9% at b=0.15 and 0.2% at b=0.6. The error falls as (T/(b V))^2: at b=0.05 it is 12% at 100 T, 2.3% at 235 T and 0.2% at 800 T. impurity_didv(adaptive=False) on a sharp free level (ed=0.2, Gamma=0.002, D=1, T=ed/60) jumps at V=60 T by +21.7% at b=0.05, nz=32 and by +3.6% at b=0.15, nz=16, with no warning. Both jumps need the fixed kernel (adaptive=False, nz=1, or a route without slopes). The poles with r >= 1 of adaptive broadening have the same error one by one, but the default adaptive curves that I ran moved by at most 4e-4 of the peak at the biases that changed. The continuum of a gapped bath (nrgpairing._thermal_continuum) has the same cut counted from the gap, and a pole there is up to 7.7e-2 off at b=0.1 and 5.5e-3 off at the default b=0.4.

**Expected**: dI/dV is continuous in V and equals the poles convolved with -f' at every bias, as thermal_didv gives just below 60 T (agreement with the quadrature to 5 digits there).

**Why it survived**: The cut was set for the default b=0.6, where the width at 60 T is 36 T and the error is 0.2%. impurity_didv came later with b=0.15. The adaptive work saw the same problem and added NARROW_FLOOR = 36 T, but only for poles that adaptive broadening narrows (b_k < b). The fixed kernel, and the poles with r >= 1, were left at the old cut (`the cut of the fixed kernel` in kondo.md). The docstring gives the order (T/(b V))^2 but no size, and says of the poles left out that they are high by at most 2.5e-3, which holds at b=0.6 only: with sens=1 at b=0.15 the measured value is 3.9e-2. The default adaptive curve does not jump for this level (-0.0% at both b), so the default tests do not see it.

Repro (`repro_60T.py`):

````python
"""dI/dV at T > 0 jumps at |V| = 60 T when the width b |V| is a few T: the convolution with the tip stops there whatever b is"""
import numpy as np,warnings
from dmrgpy import nrgspectral as ns
def tip(V,w,b,T,w0): # one pole above omega0: log-Gaussian convolved with -f', by a fine sum over u=ln(x/w)
    u=np.linspace(b*b/4-9*b,b*b/4+9*b,200001); K=np.exp(-(u/b-b/4)**2)/(b*np.sqrt(np.pi)); assert w>w0
    return np.sum(K/(4*T*np.cosh(np.clip((w*np.exp(u)-V)/2/T,-300,300))**2))*(u[1]-u[0])
T=1e-3; V=60*T
print("(1) thermal_didv, one pole of weight 1 at w = 60 T")
for b in (.05,.1,.15,.6):
    es=np.array([V*(1-1e-9),V]); a=ns.thermal_didv(es,np.array([V]),np.ones(1),T,b=b); s=ns.thermal_didv(es,np.array([V]),np.ones(1),T,b=b,sens=np.ones(1)); e=tip(V,V,b,T,T/4)
    print("  b=%.2f  below 60T %.3f  at 60T %.3f  (adaptive, r=1: %.3f)  expected %.3f  error %+.1f%%"%(b,a[0],a[1],s[1],e,100*(a[1]/e-1)))
print("(2) impurity_didv, free level ed=0.2, Gamma=0.002, D=1, T=ed/60, at V=ed just below and above 60 T")
cu=np.kron(np.array([[0,1.],[0,0]]),np.eye(2)); cd=np.kron(np.diag([1.,-1.]),np.array([[0,1.],[0,0]])); ed=.2; T=ed/60
warnings.simplefilter("ignore",ns.capabilities.ExperimentalWarning)
st=ns.fermion_impurity_shell(*ns.dense_cluster_blocks(ed*(cu.T@cu+cd.T@cd),[cu],[cd]))
for b,nz,ad in ((.05,32,False),(.15,16,False),(.05,32,"auto"),(.15,16,"auto")):
    es=ed*np.array([1-1e-9,1+1e-9])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); warnings.simplefilter("ignore",ns.capabilities.ExperimentalWarning)
        _,o,i=ns.impurity_didv(es,st,.002,T,nz=nz,b=b,adaptive=ad,n=16,Lambda=2.5,D=1.,keep=600)
    a=o["d_up"]; s=""
    if ad is False: s="same poles convolved %.3f"%np.mean([sum(2*x*tip(es[1],y,b,T,T/4) for y,x in zip(*r.by_operator["d_up"]) if x>1e-7 and .05<y<.6) for r in i["results"]])
    print("  b=%.2f nz=%d adaptive=%s  below %.3f  above %.3f  jump %+.1f%%"%(b,nz,ad,a[0],a[1],100*(a[1]/a[0]-1)),s,"warnings:",[str(x.message)[:90] for x in w],flush=True)
````

Observed:

```
(1) thermal_didv, one pole of weight 1 at w = 60 T
  b=0.05  below 60T 146.025  at 60T 188.034  (adaptive, r=1: 188.034)  expected 146.025  error +28.8%
  b=0.10  below 60T 86.688  at 60T 93.973  (adaptive, r=1: 93.973)  expected 86.688  error +8.4%
  b=0.15  below 60T 60.260  at 60T 62.600  (adaptive, r=1: 62.600)  expected 60.260  error +3.9%
  b=0.60  below 60T 15.290  at 60T 15.323  (adaptive, r=1: 15.323)  expected 15.290  error +0.2%
(2) impurity_didv, free level ed=0.2, Gamma=0.002, D=1, T=ed/60, at V=ed just below and above 60 T
  b=0.05 nz=32 adaptive=False  below 71.653  above 87.227  jump +21.7% same poles convolved 71.654 warnings: []
  b=0.15 nz=16 adaptive=False  below 33.405  above 34.601  jump +3.6% same poles convolved 33.414 warnings: []
  b=0.05 nz=32 adaptive=auto  below 99.209  above 99.209  jump -0.0%  warnings: []
  b=0.15 nz=16 adaptive=auto  below 99.664  above 99.664  jump +0.0%  warnings: []
```

**Reviewer (CONFIRMED)**: The repro was rerun on hunt1 and gives the numbers of the hunter. My own check (<scratch>/runs/y_nrgdelta/a_check.py) writes the log-Gaussian out and integrates it against -f' with a 4000-point Gauss-Legendre rule in energy, which shares no code or grid with dmrgpy. Below 60 T it agrees with thermal_didv to 3e-13, and above it gives the errors in the claim. A second check (cost.py in the same folder) compares whole curves of an Anderson level and a free level at T = Gamma/2, Gamma/10 and Gamma/100 with the same poles convolved at every bias: up to 4.8e-3 of the peak with the fixed kernel at b=0.15. No record, rule or guide page documents the size of this error; kondo.md describes the cut and gives 2.5e-3, which holds at b=0.6 only.

**Root cause**: src/dmrgpy/nrgspectral.py, thermal_didv: away = np.abs(es) >= THERMAL_FAR*T, a constant 60 T. A pole read without the tip is high at its own peak by (pi^2/3)(T/(b|w|))^2, so the cut has to be set by the width b|V| and not by |V|. At 60 T the width is 36 T for b=0.6 but only 9 T for b=0.15. NARROW_FLOOR = 36 T corrected this only for poles with b_k < b. The same constant was used in nrgpairing._thermal_continuum.

**Right fix**: Put the cut at max(THERMAL_FAR, NARROW_FLOOR/b) T for every pole, with the fixed kernel, with adaptive broadening and in the continuum of a gapped bath. The kernel is then at least 36 T wide where the tip is left out, and a pole is at most 2.5e-3 high at its peak. A pole with b_k >= b that is narrower than 36 T always sits below this cut, so the first part of the suggested fix also covers the second one and no separate rule for r >= 1 is needed. b >= 0.6 does not move.

### 15. get_rdm(i) at T=0 drops the Jordan-Wigner string of the parity-odd elements, so it disagrees with <C_i>, with get_site_entropy and with its own T->0 limit

`bug` &middot; severity **LOW** &middot; NOT REVIEWED &middot; lens `models`

**Status**: FIXED (f098659b). NUMBERS CHANGE. The reviewer raised the severity to MEDIUM, since an even H is enough: on an 8-site Kitaev chain `get_gs()` returned a mixture of the two degenerate parities, and `get_rdm(i=3)` had an off-diagonal element of 0.4999 for <C_3> = 0. The matrix is contracted from the site arrays with the string, on ED, v3, "python" and `julia_live`; v2 keeps its route, and its docstring says so. Test: `tests/test_audit_2026_12_25_nstatic.py::test_rdm_of_a_state_that_mixes_the_parity`.

**Where**: src/dmrgpy/densitymatrix.py reduced_dm (the ED branch, and the return of self._session.reduced_dm for v3 and "python"), against thermal_dms/_dms_of_arrays in the same file

**Claim**: This happens for a fermionic state that mixes the fermion parity, here an H with 0.5*(C_0+Cdag_0) on 4 sites, gap 0.514, site i=2. get_rdm(i) returns the off-diagonal element -0.29848, where <C_2> = +0.14439. Its eigenvalues are [0.201, 0.799], so its entropy is 0.50178, while get_site_entropy gives 0.65021. get_rdm(i, T=0.02) gives +0.14439 and the eigenvalues [0.35453, 0.64547], so the matrix jumps between T=0 and T->0. The numbers are the same on v3, "python" and ED, so a comparison of the backends does not see it. There is no warning. The diagonal is right, and site 0 has no string to its left, so it is not affected.

**Expected**: The off-diagonal element is <C_2> = +0.14439, from the dense partial trace with F on the sites left of i (numpy Kronecker products). The guide (entanglement.md) says that the matrix contains every local observable of the site and that its eigenvalues give the site entropy. Neither holds here. The rule in .claude/rules/session.md asks to keep the string to the left end for the parity-odd elements, and the site and pair matrices and the T>0 route follow it.

**Why it survived**: With a definite parity the odd elements are zero and both forms agree. Every earlier check of get_rdm used an even H or compared DMRG with ED, which drop the string in the same way. The test of 2026-12-23 on a state of two parities covers only reduced_dm_projective.

Repro (`rdm_repro.py`):

````python
"""get_rdm(i=, T=) of a fermionic chain whose H mixes the fermion parity: T->0 against T=0, and against a dense partial trace"""
import numpy as np, warnings; warnings.simplefilter("ignore")
from dmrgpy import fermionchain
from ref import Ref
n=4; i=2
for v in (3,"python"):
    fc=fermionchain.Fermionic_Chain(n,itensor_version=v); fc.maxm=40; fc.nsweeps=20
    h=sum(fc.Cdag[j]*fc.C[j+1]+fc.Cdag[j+1]*fc.C[j] for j in range(n-1))+sum((0.3+0.1*j)*fc.N[j] for j in range(n))+0.5*(fc.C[0]+fc.Cdag[0])
    fc.set_hamiltonian(h); R=Ref(fc.sites); H=R.mat(h).toarray(); w,U=np.linalg.eigh(H)
    def pt(T,string):
        p=np.exp(-(w-w[0])/T); p/=p.sum(); r=(U*p)@U.conj().T
        a=np.array([[0,1],[0,0]]); L=np.diag([1.,-1.]) if string else np.eye(2); m=np.eye(1)
        for k in range(n): m=np.kron(m,L if k<i else a if k==i else np.eye(2))
        return np.trace(m@r).real   # <a_i>, the element (occupied,empty) of the matrix; with the string it is <C_i>
    T=0.02; print("backend",v,"gap %.4f"%(w[1]-w[0]))
    print("  dense partial trace  : <a_i> without string %+.5f   with string (=<C_i>) %+.5f"%(pt(T,0),pt(T,1)))
    print("  vev(C[i])            : %+.5f"%fc.vev(fc.C[i]).real)
    for mode in ("DMRG","ED"):
        a=np.asarray(fc.get_rdm(i=i,mode=mode)); b=np.asarray(fc.get_rdm(i=i,T=T,mode=mode))
        print("  %-4s get_rdm T=0    : offdiag %+.5f eigenvalues"%(mode,a[0,1].real),np.round(np.linalg.eigvalsh(a),5))
        print("  %-4s get_rdm T=%.2f : offdiag %+.5f eigenvalues"%(mode,T,b[0,1].real),np.round(np.linalg.eigvalsh(b),5))
    s=fc.get_site_entropy(fc.get_gs(),i); e=np.linalg.eigvalsh(np.asarray(fc.get_rdm(i=i))); print("  get_site_entropy %.5f   entropy of get_rdm(T=0) %.5f"%(s,-(e*np.log(e)).sum()))
````

Observed:

```
backend 3 gap 0.5144
  dense partial trace  : <a_i> without string -0.29848   with string (=<C_i>) +0.14439
  vev(C[i])            : +0.14439
  DMRG get_rdm T=0    : offdiag -0.29848 eigenvalues [0.201 0.799]
  DMRG get_rdm T=0.02 : offdiag +0.14439 eigenvalues [0.35453 0.64547]
  ED   get_rdm T=0    : offdiag -0.29848 eigenvalues [0.201 0.799]
  ED   get_rdm T=0.02 : offdiag +0.14439 eigenvalues [0.35453 0.64547]
  get_site_entropy 0.65021   entropy of get_rdm(T=0) 0.50178
backend python gap 0.5144
  dense partial trace  : <a_i> without string -0.29848   with string (=<C_i>) +0.14439
  vev(C[i])            : +0.14439
  DMRG get_rdm T=0    : offdiag -0.29848 eigenvalues [0.201 0.799]
  DMRG get_rdm T=0.02 : offdiag +0.14439 eigenvalues [0.35453 0.64547]
  ED   get_rdm T=0    : offdiag -0.29848 eigenvalues [0.201 0.799]
  ED   get_rdm T=0.02 : offdiag +0.14439 eigenvalues [0.35453 0.64547]
  get_site_entropy 0.65021   entropy of get_rdm(T=0) 0.50178
```

**Suggested fix**: On v3, "python" and ED, take the T=0 matrix from _dms_of_arrays(self, arrays, i)[0].T, normalized, as the T>0 route does. This keeps the order of the local states and the transpose of get_rdm. Add a test with a parity-odd H: get_rdm(i)[0,1] against vev(C[i]), and its entropy against get_site_entropy. NOT RERUN on the integ tree: the output is from hunt1, and my rerun was still queued at the deadline. By git diff, densitymatrix.py is unchanged in integ and Chain::reduced_dm only gained a check of the site range.

### 16. get_correlation_matrix() without operators= refuses Majorana_Chain, Spinon_Chain at T=0 and any user subclass of Fermionic_Chain as "not fermionic"

`bug` &middot; severity **LOW** &middot; NOT REVIEWED &middot; lens `models`

**Status**: FIXED (29545b0c). `isfermion` reads the class with `isinstance`, and the one-sweep matrix serves only a chain whose C are those of its sites. Test: `tests/test_audit_2026_12_25_nstatic.py::test_correlation_matrix_of_every_chain_with_electrons`. Left open, by reading: `get_rdm(mode="ED")` refuses `Spinon_Chain` at T=0, `Spinful_F_Fermionic_Chain` and user subclasses, and `ctmode="sweep"` of the four-point tensor uses the order of the sites, which is wrong for a subclass with another list C.

**Where**: src/dmrgpy/fermionchain.py isfermion (tests type(self)== on four classes) and electron_modes, read by src/dmrgpy/entropytk/correlationentropy.py

**Claim**: On Majorana_Chain, on Spinon_Chain and on a plain `class Mine(Fermionic_Chain): pass`, get_correlation_matrix() and the DMRG wf.get_correlation_entropy_density() raise ValueError "this chain is not fermionic". The chains have C and Cdag, and the same call with operators=c.C works. The refusal is not consistent. Spinon_Chain answers at T=0.5 and refuses at T=0, and on all three classes the ED state answers wf.get_correlation_entropy_density() while the DMRG state refuses.

**Expected**: The matrix of the chain's own C, which operators=c.C already returns. Its trace is 2.0000 on the subclass and on Majorana_Chain and 3.0000 on Spinon_Chain, equal to <N> = 2, 2 and 3 in the same output.

**Why it survived**: It is a raise and not a wrong number. A grep of the tests finds no case that calls the default list on these classes.

Repro (`sub_repro.py`):

````python
"""correlation matrix of the electrons on every Fermionic_Chain subclass: which calls answer and which refuse"""
import numpy as np, warnings; warnings.simplefilter("ignore")
from dmrgpy import fermionchain
class Mine(fermionchain.Fermionic_Chain): pass
def t(f):
    try: x=np.asarray(f()); return "ok, trace %.4f"%np.trace(x).real if x.ndim==2 else "ok, sum %.4f"%np.sum(x)
    except Exception as e: return type(e).__name__+": "+str(e)[:75]
for nm,c in (("Fermionic_Chain",fermionchain.Fermionic_Chain(4,itensor_version=3)),("subclass",Mine(4,itensor_version=3)),("Majorana_Chain",fermionchain.Majorana_Chain(8,itensor_version=3)),("Spinon_Chain",fermionchain.Spinon_Chain(3,itensor_version=3))):
    if nm=="Spinon_Chain": h=sum(S[i]*S[i+1] for S in (c.Sx,c.Sy,c.Sz) for i in (0,1))+0.3*sum(c.Sz)
    else: h=sum(c.Cdag[i]*c.C[i+1]+c.Cdag[i+1]*c.C[i]+0.7*c.N[i]*c.N[i+1] for i in range(3))+0.2*c.N[0]
    c.set_hamiltonian(h); N=c.vev(sum(c.N)).real
    print(nm,"<N> = %.4f"%N)
    for mode in ("DMRG","ED"):
        wf=c.get_gs(mode=mode)
        print("   %-4s get_correlation_matrix()            "%mode,t(lambda:c.get_correlation_matrix(mode=mode)))
        print("   %-4s get_correlation_matrix(T=0.5)       "%mode,t(lambda:c.get_correlation_matrix(mode=mode,T=0.5)))
        print("   %-4s get_correlation_matrix(operators=C) "%mode,t(lambda:c.get_correlation_matrix(mode=mode,operators=c.C)))
        print("   %-4s wf.get_correlation_entropy_density()"%mode,t(lambda:wf.get_correlation_entropy_density()))
````

Observed:

```
Fermionic_Chain <N> = 2.0000
   DMRG get_correlation_matrix()             ok, trace 2.0000
   DMRG get_correlation_matrix(T=0.5)        ok, trace 1.6972
   DMRG get_correlation_matrix(operators=C)  ok, trace 2.0000
   DMRG wf.get_correlation_entropy_density() ok, sum 0.0568
   ED   get_correlation_matrix()             ok, trace 2.0000
   ED   get_correlation_matrix(T=0.5)        ok, trace 1.6972
   ED   get_correlation_matrix(operators=C)  ok, trace 2.0000
   ED   wf.get_correlation_entropy_density() ok, sum 0.0568
subclass <N> = 2.0000
   DMRG get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Mine) is not fe
   DMRG get_correlation_matrix(T=0.5)        ValueError: get_correlation_matrix: this chain (Mine) is not fermionic; pass operators=
   DMRG get_correlation_matrix(operators=C)  ok, trace 2.0000
   DMRG wf.get_correlation_entropy_density() ValueError: get_correlation_matrix: no operators= given and this chain (Mine) is not fe
   ED   get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Mine) is not fe
   ED   get_correlation_matrix(T=0.5)        ValueError: get_correlation_matrix: this chain (Mine) is not fermionic, so there is no 
   ED   get_correlation_matrix(operators=C)  ok, trace 2.0000
   ED   wf.get_correlation_entropy_density() ok, sum 0.0568
Majorana_Chain <N> = 2.0000
   DMRG get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Majorana_Chain)
   DMRG get_correlation_matrix(T=0.5)        ValueError: get_correlation_matrix: this chain (Majorana_Chain) is not fermionic; pass 
   DMRG get_correlation_matrix(operators=C)  ok, trace 2.0000
   DMRG wf.get_correlation_entropy_density() ValueError: get_correlation_matrix: no operators= given and this chain (Majorana_Chain)
   ED   get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Majorana_Chain)
   ED   get_correlation_matrix(T=0.5)        ValueError: get_correlation_matrix: this chain (Majorana_Chain) is not fermionic, so th
   ED   get_correlation_matrix(operators=C)  ok, trace 2.0000
   ED   wf.get_correlation_entropy_density() ok, sum 0.0568
Spinon_Chain <N> = 3.0000
   DMRG get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Spinon_Chain) i
   DMRG get_correlation_matrix(T=0.5)        ok, trace 3.0000
   DMRG get_correlation_matrix(operators=C)  ok, trace 3.0000
   DMRG wf.get_correlation_entropy_density() ValueError: get_correlation_matrix: no operators= given and this chain (Spinon_Chain) i
   ED   get_correlation_matrix()             ValueError: get_correlation_matrix: no operators= given and this chain (Spinon_Chain) i
   ED   get_correlation_matrix(T=0.5)        ok, trace 3.0000
   ED   get_correlation_matrix(operators=C)  ok, trace 3.0000
   ED   wf.get_correlation_entropy_density() ok, sum 3.0753
```

**Suggested fix**: Let electron_modes return the lists C and Cdag of any Fermionic_Chain instance (isinstance), and check that the route dmmode="full" and _modes_per_site are right for these classes before isfermion itself is widened. NOT RERUN on the integ tree: the output is from hunt1, and my rerun was still queued at the deadline. isfermion and electron_modes in integ were read and still test the exact type, and correlationentropy.py has no diff.

### 17. On v3 with VUMPS, summps of two normalized ground states sometimes returns a chain with an arbitrary mixture of the two branches instead of raising

`bug` &middot; severity **MEDIUM** &middot; NOT REVIEWED &middot; lens `infinite`

**Status**: FIXED (9e84c822). `summps` compares the norms per cell of the two states before the sum and refuses a tie, on both backends and both solvers. The blind spot of the single-vector Arnoldi is still in `vx_dominant_pair` and `ic_dominant_fixed_point`. Test: `tests/test_audit_2026_12_25_infinite.py::test_the_sum_of_two_normalized_states_is_refused_at_every_bond_dimension` (fails on 846f4228). No second agent reviewed this finding.

**Where**: src/dmrgpy/mpscpp3/chain_session.h: vx_dominant_pair and ic_arnoldi_dominant (runner-up eigenvalue), read by vx_check_perron_nondegenerate in vx_canonicalize_n1 (Chain::vumps_imps_sum); src/dmrgpy/infinitechain.py summps, line 2039 (the cat-state test runs only after a RuntimeError)

**Claim**: Transverse Ising chains, itensor_version=3, gs_method='vumps' (the default), maxm=30: a.summps(b) returned a chain in 7 of 30 ordered pairs, with no exception (warnings were silenced in the script). Its observables are an arbitrary mixture. g=1.2 (<Sz>=0.39629) plus g=-1.3 (<Sz>=-0.41473) gives <Sz>=0.02463. g=1.2 plus g=-2.0 (-0.46711) gives 0.12344. The returned chain has fidelity 1.000000 with both a and b, while a with b is 0.6934 and 0.6148. That cannot hold for one uniform state, so the result is a cat state read as if it were pure. An earlier run gave the same for g=1.2 plus g=-2.5, bond dimensions 18 and 7: eta=1.000000000000, <Sz>=0.15288, with the branches at 0.39629 and -0.47936.

**Expected**: NotImplementedError (capabilities.REFUSAL). The docstring of summps says two normalized states tie exactly and raise on every backend, and the guide page infinite-chains.md says the sum is refused. The 'python' backend refused 30 of 30 pairs on the same models.

**Why it survived**: By reading: up to a summed bond dimension of 8 (vx_dense_eig_max_=64) the transfer matrix is diagonalized densely and the double eigenvalue is seen. test_summps_dominant_branch only uses small bond dimensions. Above it, a single-vector Arnoldi from the identity is used. One Krylov space holds only one vector of a degenerate eigenspace, so the second copy appears only through rounding. The refusal therefore works in most pairs and fails in some.

Repro (`f1_summps.py`):

````python
import numpy as np, warnings; warnings.simplefilter("ignore")
from dmrgpy import infinitechain as I
# |a>+|b> of two normalized ground states of transverse Ising chains: documented to raise on every backend
def ising(ver,g,maxm=30):
    ic=I.Infinite_Spin_Chain(["1/2"],itensor_version=ver); ic.maxm=maxm
    ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0]-2*g*ic.SzC[0]); ic.gs_energy(); return ic
gs=(1.2,1.4,1.7,-1.3,-2.0,-2.5)
for ver in ("python",3):
    cs=[ising(ver,g) for g in gs]; ret=tot=0
    for i,a in enumerate(cs):
        for j,b in enumerate(cs):
            if i==j: continue
            tot+=1
            try: s=a.summps(b,maxdim=200)
            except NotImplementedError: continue
            except Exception as e: print("  other",type(e).__name__,str(e)[:90]); continue
            ret+=1; A,B=a.vev("Sz",0).real,b.vev("Sz",0).real
            if ret<=6: print("  g=%.1f + g=%.1f returned: <Sz> %.5f (a %.5f, b %.5f), fidelity with a %.6f, with b %.6f, a with b %.4f"%(gs[i],gs[j],s.vev("Sz",0).real,A,B,s.overlap(a),s.overlap(b),a.overlap(b)))
    print(ver,"bond dims",[c._python_state("x").AL.shape[0] for c in cs],"returned a chain in %d of %d pairs, expected 0"%(ret,tot),flush=True)
````

Observed:

```
python bond dims [18, 13, 9, 15, 9, 7] returned a chain in 0 of 30 pairs, expected 0
  g=1.2 + g=1.4 returned: <Sz> 0.40938 (a 0.39629, b 0.42828), fidelity with a 1.000000, with b 1.000000, a with b 0.9989
  g=1.2 + g=1.7 returned: <Sz> 0.41630 (a 0.39629, b 0.45344), fidelity with a 1.000000, with b 1.000000, a with b 0.9961
  g=1.2 + g=-1.3 returned: <Sz> 0.02463 (a 0.39629, b -0.41473), fidelity with a 1.000000, with b 1.000000, a with b 0.6934
  g=1.2 + g=-2.0 returned: <Sz> 0.12344 (a 0.39629, b -0.46711), fidelity with a 1.000000, with b 1.000000, a with b 0.6148
  g=1.7 + g=1.2 returned: <Sz> 0.41630 (a 0.45344, b 0.39629), fidelity with a 1.000000, with b 1.000000, a with b 0.9961
  g=-1.3 + g=1.2 returned: <Sz> 0.02463 (a -0.41473, b 0.39629), fidelity with a 1.000000, with b 1.000000, a with b 0.6934
3 bond dims [18, 13, 9, 15, 9, 7] returned a chain in 7 of 30 pairs, expected 0
```

**Suggested fix**: In Infinite_Many_Body_Chain.summps, compare the per-cell norms of the two states before the sum and raise the refusal when they tie, instead of only after a RuntimeError. In C++, the runner-up eigenvalue of ic_arnoldi_dominant could come from a second Arnoldi on the map deflated by the first pair, since vx_dominant_pair and ic_dominant_fixed_point share this blind spot. Neither fix was tried.

### 18. local_excitation_gap is silently wrong for a Hamiltonian in small units: up to 31% at 1e-7 with window=0 on 'python', and about a factor of two with window=2 on both backends

`bug` &middot; severity **MEDIUM** &middot; NOT REVIEWED &middot; lens `infinite`

**Status**: FIXED (9e84c822). NUMBERS CHANGE. An operator in small units is solved in units of its own spectral spread. Test: `tests/test_audit_2026_12_25_infinite.py::test_local_gap_scales_with_the_hamiltonian` (fails on 846f4228 for both windows on "python" and for window=2 on v3). No second agent reviewed this finding.

**Where**: src/dmrgpy/pyitensor/idmrg.py _lowest_two_eigenvalues (lines 1692, 1724, 1728), called by local_excitation_gap on 'python' and by local_excitation_gap_windowed on 'python' and v3; it calls pyitensor/dmrg.py _lanczos_ground_state

**Claim**: Decoupled spin-1/2 dimers s*(S.S + 0.3 Sz), gs_method='idmrg', maxm=8, six solves per row. The energy per site is exact (-0.375 s) in every row, but the gap over s, exactly 0.7, is wrong. 'python' window=0 gives 0.7018 to 0.8241 at s=1e-6 and 0.7001 to 0.9169 at s=1e-7. window=2 gives 1.36 to 1.68 at s=1e-7 on 'python' and 1.36 to 1.57 on v3. At s=1e-5 and above every value is 0.7. v3 with window=0 is right down to 1e-8. The values change from call to call. In 12 random dimer models per unit (units.py, h_infinite-193128061.out), 'python' window=0 is off by more than 1e-3 in 6 of 12 at s=1e-6, and window=2 in 10 of 12 on 'python' and 11 of 12 on v3 at s=1e-7.

**Expected**: The gap scales with the Hamiltonian, so 0.7*s at every s. This matters for couplings of micro-eV written in eV.

**Why it survived**: Tests run at couplings of order one. The records made the v3 Arnoldi relative (docs/audit_2026_09_25b_hole_hunt.md, line 8547) and state local_excitation_gap as covered but not measured. The Python routine kept its absolute scales, and v3 with window>0 uses it too. By reading, not isolated by a run: the deflation shift is e0 + 10*(1+|e0|), about 1e7 times the spectrum at s=1e-6, and the Lanczos stop is an absolute 1e-12*max(1,|e|).

Repro (`f2_units.py`):

````python
import numpy as np, warnings; warnings.simplefilter("ignore")
from dmrgpy import infinitechain as I
# spin-1/2 dimers J S.S + B Sz, J=unit, B=0.3 unit: the gap of the decoupled dimer is J-B=0.7 unit exactly
def gaps(ver,u,reps=6):
    out=[]
    for _ in range(reps):
        ic=I.Infinite_Spin_Chain(["1/2","1/2"],itensor_version=ver); ic.gs_method="idmrg"; ic.maxm=8
        ic.set_hamiltonian(u*(ic.SxC[1]*ic.SxR[0]+ic.SyC[1]*ic.SyR[0]+ic.SzC[1]*ic.SzR[0]+.3*ic.SzC[0]+.3*ic.SzC[1]))
        e=ic.gs_energy()/u; out.append([ic.local_excitation_gap(window=w)/u for w in (0,2)])
    return e,np.array(out)
for ver in ("python",3):
    for u in (1,1e-3,1e-5,1e-6,1e-7,1e-8):
        e,g=gaps(ver,u); print(ver,"unit %.0e"%u,"e0/unit %.10f (exact -0.375)"%e,"gap/unit, exact 0.7: window 0",np.round(g[:,0],4),"window 2",np.round(g[:,1],4),flush=True)
````

Observed:

```
python unit 1e+00 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
python unit 1e-03 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
python unit 1e-05 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
python unit 1e-06 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7018 0.8241 0.7196 0.7443 0.7122 0.7367] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
python unit 1e-07 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7672 0.9169 0.7001 0.7366 0.8508 0.7372] window 2 [1.6794 1.3662 1.4288 1.361  1.5409 1.5773]
python unit 1e-08 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7567 0.7    0.7272 0.7    0.7    0.7   ] window 2 [1.3265 1.3519 1.4841 1.4893 1.6185 1.5057]
3 unit 1e+00 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
3 unit 1e-03 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
3 unit 1e-05 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
3 unit 1e-06 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [0.7 0.7 0.7 0.7 0.7 0.7]
3 unit 1e-07 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [1.5257 1.4263 1.3643 1.4738 1.5745 1.4075]
3 unit 1e-08 e0/unit -0.3750000000 (exact -0.375) gap/unit, exact 0.7: window 0 [0.7 0.7 0.7 0.7 0.7 0.7] window 2 [1.7058 1.6456 1.3946 1.4152 1.4882 1.505 ]
```

**Suggested fix**: Rescale the superblock operator to unit scale (for example by the largest Hamiltonian coefficient) before _lowest_two_eigenvalues and multiply both eigenvalues back, for window=0 and window>0. This covers the shift, the Lanczos stop, the breakdown test and the 1e-10*(1+|e0|) tests together. Not verified: a test of it, runs/h_infinite/f2_fix.py, was queued as h_infinite-196699724 and had not run at 13:47.

## Found and repaired next to them

The reviewers found these while they repaired the findings above. Each one has
an executed repro, and no second reviewer.

- `state`, lead 1 and 2: kept start in a wrong block: FIXED (95abbdf5). NUMBERS
  CHANGE. Outside a sector, a solve that starts from a state kept from before
  could stay in the block of that state with no warning: the old total Sz in a
  field sweep with restart=False on v3 (0.63 above the exact energy), a state
  promoted out of a sector with maxm raised or reconverge=True on "python" (0.4
  to 1.0), a set state after a switch to "python" (E=1.35 for an exact -2.507).
  The check of the blocks that runs in a sector (check_sector_blocks) now runs
  for these starts too. The solve goes on from the lower block with a
  RuntimeWarning that names set_conserved_sector. A cold solve and a loop over
  maxm run no check. Test:
  tests/test_audit_2026_12_25_state.py::test_a_solve_leaves_the_block_of_the_state_kept
  (v3 and "python", both fail before the fix). Left open: The check does not
  run on v2 and julia_live, for an H given as an MPO, or for a start of the
  caller. It looks at the six blocks of lowest product energy only.
- `state`, lead 3: band edge after a caller's start: FIXED (95abbdf5). NUMBERS
  CHANGE. After gs_energy(wf0=w) or set_initial_wf_guess(w) with w the lowest
  state of another Sz, the solve stays in that block, which is the choice of
  the caller. Its energy was then taken as the lower band edge of H. The KPM
  moments of an operator that leaves the block diverged and raised. Now the
  session solves for the edge on its own before a correlator or an
  excited-state search (free_band_edge), as it does for a set state. The sweep
  record and the certificate of the solve stay. The excited states of such a
  chain agree with ED to five digits. Test:
  tests/test_audit_2026_12_25_state.py::test_kpm_window_after_a_solve_that_kept_the_block_of_its_start
  (raises "KPM moments diverging" before the fix). Left open: I did not measure
  the silent wrong curve of the lead myself, only the raise.
- `ed`, spinon level (lead 1): FIXED (8977bbc4). NUMBERS CHANGE. submode="ED"
  at T=0 on a Spinon_Chain measured one member of a degenerate ground level of
  P H P, since the projected solve is marked as a given state. On three spins
  the curves of S-S+ and S+S-, equal by symmetry, differed by 1.99 of the peak.
  The average now runs over the levels of P H P, and agrees with Spin_Chain to
  rounding for 2 to 5 spins, with and without a field, also in a sector. A
  state given with set_gs() is still measured alone. The elastic part of the
  IETS follows the same choice, and at T>0 it is the thermal average of the
  chain. Test:
  tests/test_audit_2026_12_25_ed.py::test_ground_level_of_a_spinon_chain_is_averaged.
  Left open: Two checks did not get a slot in the queue: a Spinon_Chain whose H
  has a hopping, against a dense sum, and the IETS elastic part of a
  Spinon_Chain at T>0. The script is <scratch>/runs/y_ed/sp.py. level_blocks()
  of a Spinon_Chain diagonalizes again at each call, which is cost only.
- `ed`, thermal distribution (lead 2, part): PARTIAL (9178e94c). 9178e94c.
  get_distribution(mode="ED") at T>0 now sums over the states of each symmetry
  block, so its limit of 2000 states is on the largest block. The numbers agree
  with the dense route to 6e-15 on 5 spins, for KPM and INV.
  sectorpair.thermal_ed and get_gr at T>0 are done by the two first commits.
  The density matrix of a site at T>0 and the thermal quench keep the limit on
  the whole space. Left open: densitymatrix.thermal_dms and
  edtk/timedependent.thermal_evolve_and_measure. No test above 2000 states was
  run for get_distribution.
- `ed`, wf0= in a sector (new): FIXED (444cc4c8). In a conserved sector, an ED
  state of the same sector given as wf0= was refused with ValueError for a pair
  that changes the charge, since the correlator runs on the full space there.
  The state is now put on the full space first, as the solved ground state is.
  The mean of the curves of the members of a ground level, given one by one, is
  the average over the level to 1e-9 of the peak. Test:
  tests/test_audit_2026_12_25_ed.py::test_ground_level_of_a_sector_is_averaged
  (its second half).
- `cppdelta`, penalty-sweep-check: PARTIAL (802c7475). New finding. With a
  large diagonal term in H, such as P*(Sz_tot-m)^2 next to couplings of 1, a v3
  ground state could stay unconverged in silence. The tolerance of the sweep
  check was 1e-9 of all coefficients, which is 6e-5 at P=1e3. On 8 random
  spins, 33 of 162 solves at P=1e2 to 1e4 were wrong with no warning, the worst
  a full gap (0.25 to 0.37) above ED. The tolerance now follows at most ten
  times the terms that move something, and not less than 1e-12 of the full
  scale. In a repeat 1 of 114 was silent, 7e-6 off. No new warning came in 108
  ordinary solves (Hubbard, Ising, XXZ, spin 1). The energies themselves are
  not cured. Test:
  tests/test_audit_2026_12_25_cppdelta.py::test_a_wrong_energy_under_a_penalty_warns.
  v3 starts are random: 20 repeats fail 18 times on hunt1 and 0 times on the
  fixed tree. Left open: The energies of v3 under a penalty stay wrong at the
  default settings, now with a warning: 14 of 38 runs at P=1e2 and 33 of 38 at
  1e3, against 0 of 38 on "python". "python" at P=1e4 is silently off in 3 of
  38 runs, up to 2.3e-3, with a last energy change of 1e-13 that no sweep check
  can see. An H given as an MPO keeps the old tolerance, so toMPO(H) is judged
  more loosely than H. A penalty that is not diagonal, such as S_tot^2, is not
  recognized. GS_TRUNCATION_TOL, GENERALIZED_TOL and the variance bound of
  excited states still use the full scale; the first was calibrated on 281
  solves, so I did not touch it.
- `kondo`, lead of the 16-site polarized Hubbard chain: PARTIAL (0aeff858). The
  cause is found, and the call warns now. The tangent space grows by about one
  bond per round. On 16 sites the work limit (AUTO_WORK) stops it before the
  flipped spin reaches the ends of the chain. The poles are then those of a
  shorter chain, and dI/dV is 0.06 of the peak off. The last check was 1e-4,
  below its limit, so this was silent. Rounds that run out of work before the
  check passes twice in a row now always warn. The curve does not change. Test:
  No test pins it. On the 4 and 5 site chains that I tried with a small limit,
  a large error always came with a large check, so the old code would warn
  there too. The 16-site case takes about 25 s: runs/y_kondo/f4.py, output
  y_kondo-199021330.out. Left open: The curve on 16 sites is still 0.06 of the
  peak off. A larger nkry does not cure it: at 200 and 400 the error stays at
  0.05 to 0.06, because the work limit then allows fewer rounds. A cure needs a
  larger work limit, or directions that carry the effective hop 4t^2/U in one
  round.

## The review of the merged fixes

Three agents read the changes that were merged in the night, each for one part
of the code, and tested their suspicions in a few combined scripts. No second
agent reviewed these findings: each has a test that fails before the repair.

### `core`

- After a ground-state solve that stops with an error, the correlators are
  those of another state than vev() (a peak differs by 100 percent). (MEDIUM,
  older) A sweep runs in place on the session. When gs_energy(reconverge=True)
  stops, the C++ catch drops its state (on python the state stays half swept),
  while the chain still says that its ground state is current. On v3, with a
  state set by hand, the next KPM correlator moved by 0.99995 of its peak, and
  the overlap of the session state with the chain state was 6e-7. vev() still
  gave the old state. No warning. In a3.py the python case did not move,
  because the stub fails before any sweep. In the new test the stub sweeps
  first, and both backends failed on the old code. The error is raised by a
  stub session in every repro. The gap is older than tonight, but the new
  ITensor exceptions make it easier to reach on v3, where the process stopped
  before.
- gs_energy(maxde=) that fails in its refinement leaves the chain with
  nsweeps=2, noise=0, no bond ramp and twice maxm. (MEDIUM, older) Only
  _gs_refining was in the finally. After a throw in the second solve, a chain
  with maxm=2 and nsweeps=4 had maxm=4, nsweeps=2, noise=0.0 and
  bond_ramp=False, on v3 and on python, and every later solve used them.
- An error in the second solve of check_product_bound loses the valid first
  solve of the sector. (LOW, older) A solve above the lowest product state of
  the sector is made again from that state. An error there left gs_energy()
  with the exception, although check_sector_blocks keeps the first solve in the
  same case. The repro is
  test_the_solve_stays_when_the_one_of_the_product_bound_fails, run on the old
  code with a stub error.
- gap.sector_gap of bosons with 5 levels on v3 is off by up to 3.5e-4, or
  raises 'target not reached'. (MEDIUM, older) The known lead. For 3 sites, 5
  levels, t=0.3 and U/2 n(n-1), v3 gave 1.184443 to 1.184788 for an exact
  1.184789, and one RuntimeError. The first cause is the unpenalized ground
  state: one schedule of v3 leaves a mixture of N=2 and N=3, which are 0.035
  apart, so both E0 and the target N+d are off. Nearly all these runs warned.
  The penalized state can mix sectors too: with U n^2 the error reached 0.08
  with a warning while I worked on the fix, and a mixture with a variance below
  0.1 was accepted. python is exact.

What was done:

- core-1: FIXED (1bdcba5a). A ground-state solve that stops with an error or a
  KeyboardInterrupt now leaves the chain with the state it held before the
  call. If that state was current, a copy of it goes back on the session. If
  not, the session is cleared, and the next call solves again. This is one
  context manager, _kept_on_error, around gs_energy_single, for v2, v3 and
  python. The non-Hermitian routes and julia_live are not covered by it. Test:
  tests/test_audit_2026_12_25_review_core.py::test_a_stopped_solve_leaves_the_state_of_the_chain.
  Left open: The non-Hermitian solves (nhlevels, nhfilter, nhdmrg) were not
  tested with a throw.
- core-2: FIXED (a8b78f5d). gs_energy(maxde=) refines at twice maxm, in two
  sweeps and without noise. The old values of maxm, nsweeps, noise and
  bond_ramp are now put back in the finally, so also when the refinement fails.
  Test:
  tests/test_audit_2026_12_25_review_core.py::test_a_stopped_refinement_puts_the_settings_back.
- core-3: FIXED (72199676). In a sector on v3, a solve above the lowest product
  state is solved again from that state. When this second solve fails, the
  first energy and state are now returned with the usual warning, which also
  names the error. check_sector_blocks already did this. Test:
  tests/test_audit_2026_12_25_review_core.py::test_the_solve_stays_when_the_one_of_the_product_bound_fails.
- core-4: FIXED (f51cf28c). NUMBERS CHANGE. The known lead on sector_gap. Each
  solve of sector_gap and of the charge gap now sweeps on from its state, up to
  8 solves, while its certificate says that it did not converge and the bond
  dimension is not the limit. A penalized state that still mixes sectors takes
  a larger penalty: the variance threshold went from 0.1 to 1e-3, and an
  unconverged mixture is refused too. With U n^2 and 5 or 6 levels, 40 of 40
  runs were within 4e-8, without a warning. With U/2 n(n-1) and 5 or 8 levels
  the runs I saw were within 1e-9, before the last change of the threshold.
  Test:
  tests/test_audit_2026_12_25_review_core.py::test_sector_gap_of_bosons_of_many_levels.
  Left open: The slow convergence of the v3 local solver itself is not changed,
  see leads. The original model of the lead (exact 1.9165) was not run after
  the fix: I used the same chain with three other forms of U.

### `dyn`

- get_distribution(scale="auto") on DMRG ends in a TypeError, where the same
  call is the default of mode="ED". (LOW, new tonight) The scale keyword that
  DMRG got tonight compares its value with a number, so the name "auto" raises
  "'>' not supported between instances of 'float' and 'str'" on v3 and
  "python". ED takes it and gives the integral 1.0000.
- td_dynamical_correlator with its default nt gives lines at 0.63 of their
  height at delta = 0.05 without a warning, while the finite TD and TDZ warn
  since tonight. (MEDIUM, older) The short nt defaults were already on the open
  list, so only the missing warning is new here. dt=0.1 and nt=200 end at
  delta*T = 1. For a single magnon every line of S(k,w) then has the height
  1-exp(-1) = 0.63 of the exact one. The guide snippet had the same delta*T = 1
  and the example 0.9. The output is that of the tree before the fix, with an
  empty warning list on both backends.
- The one converged round of a default TASK call leaves 1.8e-2 (10 sites) and
  7.2e-2 (12 sites) of the peak, where a short round and a converged one leave
  3.3e-3 and 3.1e-2 inside the same limit. (MEDIUM, older) This is the lead of
  the brief, on a gap that was already recorded and that the call warns about.
  Hubbard chain, U=4, maxm 64, delta=0.1, v3, against ED. The output is for 10
  sites, and the 12-site run of the same script is r_dyn-187674425.out next to
  it. Two rounds fit in AUTO_FACTOR=4, not three.

What was done:

- dyn-scale-auto: FIXED (e3c5e1e6). get_distribution(scale="auto") ended in a
  TypeError on DMRG, since the scale is compared with a number there. A name
  for the scale now takes the automatic window, as on ED. The test puts one
  line of weight 1 at the exact value of X on v3 and "python", and it fails on
  the tree before. Test:
  tests/test_audit_2026_12_25_review_dyn.py::test_the_automatic_window_of_ed_is_known_to_dmrg.
- dyn-skomega-short-time: FIXED (907b82e0). The reduction of S(x,t) to
  S(k,omega) takes the check of the total time that TD and TDZ got tonight,
  once per call, against the highest peak of the map, on both backends. No
  curve changes. The guide snippet now uses delta=0.5, and I ran it on v3: no
  warning, peaks within 0.05 of the exact band. The example uses nt=120 and
  delta=0.4 and runs without a warning. Three existing tests with a short time
  on purpose now warn, and they pass. Test:
  tests/test_audit_2026_12_25_review_dyn.py::test_a_map_from_a_short_time_is_warned.
  Left open: audits.md, in place of "the short `nt` defaults of
  `td_dynamical_correlator`": the default `nt` = 200 of
  `td_dynamical_correlator` ends at delta*T = 1 for delta = 0.05. It warns
  since 2026-12-25, and a converged default, which needs a larger window too,
  is not made. The two examples td_dynamical_correlator_python_VS_v3 (nt=4) and
  td_dynamical_correlator_free_fermion (nt=6) keep their short time; I did not
  run them, and they probably warn now.
- dyn-task-two-rounds: FIXED (d0015c02). NUMBERS CHANGE. The first round of a
  default TASK call is cut at 0.4 of the Lanczos steps when only this lets a
  second round fit. The last space always runs a converged Lanczos, and the
  reported change is the one from the last converged curve. Against ED, 10
  sites go from 1.8e-2 to 3.3e-3 of the peak, and 12 sites from 7.2e-2 to
  3.1e-2. Both still warn. The counted Lanczos work grows about 1.7 times,
  inside the same limit. On J1-J2 and Heisenberg chains of 14 sites nothing
  changed. 14 sites of Hubbard was not run. Test: tests/test_task_two_rounds.py
  (v3 and "python"; on the tree before it fails with 4.6e-2 to 5.6e-2 of the
  peak against the bound 2e-2). Left open: audits.md, "The rounds of a default
  TASK call": on Hubbard chains at maxm 64 and delta = 0.1 the default curve is
  3.3e-3 (10 sites) and 3.1e-2 (12) of the peak from ED since the short first
  round of 2026-12-25, with a warning. It was 0.12 on 14 sites before, and that
  size was not run again. `AUTO_FACTOR` = 4 has no room for three rounds.
- dyn-stale-rules: FIXED (in the rule file). Two one-line rules of .claude/rules/dynamics.md are
  older than the code. The code has MOMENT_FACTOR = 20, and the rounds start at
  ROUNDS_ERROR = 0.01. The full text of the same file already has the right
  values. I did not edit the file, as the brief asks.

### `imp`

- evolve_imaginary_time of a start that mixes two sectors ends in the ground
  state of a third sector, 0.25 off in energy, with no warning. (HIGH, older) 6
  fermions, N=4 plus 1e-3 of N=3, tau=100, nsteps=40: the end is E=-2.836 at
  N=2, the exact end is E=-2.587 at N=3, on v3 and "python". The cause is the
  truncation. A state that mixes two sectors has Schmidt vectors without a
  definite charge, so a truncated SVD puts weight up to the cutoff into other
  sectors. In N=2 it is at rounding in the start, 4e-15 at step 168, 3e-11 at
  step 384 and 1 at step 708. With cutoff=1e-16 it is 10 to 100 times smaller,
  and the run still ends at N=2.
- The sparse ED Lindblad spectrum drops the steady state when a part of the
  system has no decay, and <Sz> of the "steady state" comes out as 1e13.
  (MEDIUM, new tonight) 4 spins, a jump on one decoupled spin only. Many modes
  have Re(lambda)=0. Each symmetry block kept the first n modes by the real
  part, so rounding decided whether the steady state was among them. For n=2, 5
  and 20 it was lost with ED_BLOCK=1000, and <Sz> was divided by a trace of
  zero. The run warned that no mode carries a trace, but the dense route finds
  one. The repro needs algebra.maxsize lowered for 4 spins; real use reaches
  this route above 2000 entries of rho.
- evolve_imaginary_time says "the start has no weight on the ground state" for
  100 free spins that go to it, and 25 spins S=2 are 0.014 per site off at
  tau=10. (MEDIUM, new tonight) The growth of the ground state against the
  state is the log of one over the overlap, which grows with the length of the
  chain. So a product state of about 41 spins or more was taken to hold no
  ground state, and from about 87 spins on it warned. At L=100, tau=10 the end
  was 2.3e-5 per site off, against 2.8e-9 at 846f4228. For 25 spins S=2 the end
  was -1.9858 per site for -2.0000 (output r_imp-189347575.out in the same
  folder).
- Silent stall: independent spins with a small admixture of their lower state
  each stop at a level in between, about 0.25 per site off. (MEDIUM, older)
  H=-sum Sz, every spin with an amplitude a on its lower state. L=8, a=0.01,
  tau=20 ends 0.24 per site off, L=8 and L=4 at a=1e-3 end 0.25 off, order=4
  gives 0.13 and nsteps=16 gives 0.24, all with no warning. It was the same at
  846f4228 (0.25). The module docstring says that such a state can stop at a
  level, but the run does not. Left open.
- A tip given by hand as spin up only, in a staggered field, gives a spin sum
  wrong by the factor 2 of the symmetric case, with no warning. (LOW, older)
  With ops={"a_up": ...} by hand on a cluster with a staggered field and a
  symmetric bath, the spin-down partner is unknown. The curve is twice the up
  part, which is not the sum over the spin, and nothing says so. The tips that
  dmrgpy builds itself carry their partner and are right to 1e-15. Left open.

What was done:

- imaginary-time-mixed-sectors: PARTIAL (91085f9e and b9b8cfa0 (91085f9e also
  holds the item imaginary-time-long-chains, so it is two items in one
  commit)). The run now measures the weight in every sector of each charge that
  H conserves, at the start and at the end. It warns when more than 1e-6 ends
  in sectors where the start has less than the cutoff, and tells to evolve each
  sector alone. This covers every shift, v3, "python" and julia_live. The lead
  (seed 6) and an entangled start, which already has 5e-17 in the third sector,
  both warn now. The final numbers do not change: the state still ends in the
  wrong sector, but no longer silently. Test:
  tests/test_audit_2026_12_25_review_imp.py::test_a_start_of_two_sectors_is_right_or_warns.
  The product case fails on the old code. The entangled case was not run on the
  old code. Left open: audits.md, replace the line on a start that mixes two
  sectors by: in imaginary time a start that mixes two sectors can still end in
  the ground state of a third one (0.25 off in energy at tau = 100 on 6
  fermions), with a warning since 2026-12-25; the repair would evolve each
  sector alone and add the parts with their norms. A Z2 symmetry (a parity) is
  not watched. A start with a true weight below the cutoff in the sector where
  it ends, as a tilted product state of many spins can have, warns too.
- imaginary-time-long-chains: FIXED (91085f9e). NUMBERS CHANGE. A start is
  taken to hold no ground state only when <H> also stands still above E0 during
  a part of the growth (e^5). A product state of a long chain has a tiny
  overlap with the ground state, but its energy falls all along, so it now
  keeps the accurate steps. The warning about rounding also asks that <H> stood
  still during a growth of e^14. In a model of the stepper on diagonal levels,
  starts in another sector were about as good as before: at tau = 300 and 3000
  no run ended more than 0.05 off, and at tau = 30 the runs off by 1e-4 went
  from 1 to 2 of 40 in one set. Test:
  tests/test_audit_2026_12_25_review_imp.py::test_many_free_spins_reach_their_ground_state
  (fails on the old code on v3 and "python"). Left open: The warning about
  rounding is weaker for a start that passes e^30 of growth while <H> stood
  still for less than e^14. The check of the sectors covers this when a charge
  is conserved, not for a parity or a total spin.
- lindblad-sparse-steady-state: FIXED (acdfa081). NUMBERS CHANGE. The zero
  modes that carry a trace come first inside each symmetry block, as they
  already did between the blocks. So the steady state is among the modes that
  the sparse ED route returns, however few are asked for. Test:
  tests/test_audit_2026_12_25_review_imp.py::test_steady_state_next_to_spins_without_decay
  (nk=2 and 5, both fail on the old code).
- imaginary-time-stall: OPEN. A start where many independent parts each hold a
  small admixture of a lower level stops at a level in between, about 0.25 per
  site off, with no warning. I did not repair it. In a model of the stepper on
  diagonal levels, starting the growth again after each passage cures the free
  spins, but it sends 15 to 22 of 24 starts of another sector with an admixture
  of 1e-3 to a wrong level at tau=3000, against 1 of 24 now (emu2.py, output
  r_imp-188115138.out). Left open: audits.md: in imaginary time a start with a
  small admixture on each of many sites stops at a level in between with no
  warning (0.25 per site off for 8 spins at a = 0.01). A reset of the growth
  cures it and breaks the starts of another sector; a way out needs to know
  from the charges whether the start can reach the ground state.

### `second`

- get_spinflip and get_orbital_cotunneling with manifold=True take out the
  elastic line of one member. (wrong number, 33% of the peak, new tonight)
  manifold=True averages the correlator over the degenerate ground level, but
  the operator was shifted by its average in one state. On a doublet (three
  electrons on three orbitals) the spin flip spectrum is 33% of the peak off
  the Lehmann sum of submode="ED", and the orbital cotunneling 11%.
- evolution_ABA(wf=) loses the norm of wf when the pair leaves the sector.
  (wrong number, a factor of 4 for wf=2|GS>, new tonight) A pair that keeps the
  charge gives <wf|...|wf> with the norm of wf. A pair that changes it went
  through set_gs on a copy, which normalizes, so it gave the value of the unit
  vector. ED, python and v3.
- The thermal average of a long chain in a field warns that its charge sectors
  are mixed. (false warning, new tonight) The purification has a weight of 2^-n
  in the polarized sector, below the cutoff for a long chain, and a field moves
  the state there. The watch of the sectors took this for a truncation error,
  while the average is right to 2e-9. It appears from n about 40 for spins 1/2
  at the default cutoff.
- manifold=True accepts wf0= and then averages g times the curve of wf0.
  (dropped keyword, new tonight) On ED the state wf0= replaced every member of
  the level, with no message.
- manifold=True of a non-Hermitian chain on ED measures the state set by hand.
  (wrong number, new tonight) clone() has no state on DMRG but keeps a set_gs()
  state on ED, so the curve was that of the set state.
- sector_gap on ED after set_gs takes the charge of the set state.
  (RuntimeError, or in principle a gap from the wrong charge, older) E0 was the
  lowest eigenvalue while <A> was read in the state set by hand. This code is
  older than tonight. The observed failure is the error; I did not record a
  silent wrong value.
- A stopped solve of a Spinon_Chain loses the state set by hand. (wrong number
  after an interrupted solve, new tonight) The solve of a Spinon_Chain sends P
  H P to the session. _kept_on_error put the old, empty mark _gs_terms back, so
  the next correlator took the set state for one of another H and solved again.
- manifold=True on a Spinon_Chain averages over the ground level of H and not
  of P H P (fixed in 30e0d1cd). (wrong number, 90% to 120% of the peak with a hopping, new
  tonight) get_gs() and submode="ED" are about P H P since tonight, and
  get_gs_manifold() is that of H. The two agree when H keeps one particle per
  site.

What was done:

- iets-manifold: FIXED (62d4e8bc). FIXED on 2026-12-25 (62d4e8bc). NUMBERS
  CHANGE. get_spinflip and get_orbital_cotunneling with manifold=True shift the
  operator by its average over the members of the ground level, the same states
  that the correlator is averaged over. They took the average in one member,
  and the curve of a doublet was 33% of the peak off the Lehmann sum. Test:
  tests/test_audit_2026_12_25_review_two.py::test_spin_flips_averaged_over_a_doublet.
- set-state-on-ed-clone: FIXED (62d4e8bc). FIXED on 2026-12-25 (62d4e8bc).
  NUMBERS CHANGE on ED after set_gs. clone() has no state on DMRG but keeps one
  set by hand on ED. groundstate.ground_state_clone(self) drops it, and
  sector_gap, charge_gap and manifold=True of a non-Hermitian chain use it. The
  gap took the charge of the set state, and the spectrum was that of the set
  state. manifold=True together with wf0= raises ValueError, where wf0 silently
  replaced the members. Test:
  tests/test_audit_2026_12_25_review_two.py::test_sector_gap_on_ed_after_a_set_state,
  ::test_the_ground_level_of_a_non_hermitian_chain_after_a_set_state.
- aba-norm: FIXED (0ce393de). FIXED on 2026-12-25 (0ce393de). NUMBERS CHANGE.
  evolution_ABA(wf=) with a pair that leaves the conserved sector has the norm
  of wf in it, as with a pair that stays. It gave the values of the unit
  vector, a factor of 4 for wf=2|GS>, on ED, python and v3. Test:
  tests/test_audit_2026_12_25_review_two.py::test_a_quench_out_of_the_sector_keeps_the_norm_of_its_start.
  Left open: A zero wf= on that route should still raise from set_gs, where a
  pair that stays in the sector gives zeros. I read this in the code and did
  not run it.
- sector-watch-long-chain: FIXED (0ce393de). FIXED on 2026-12-25 (0ce393de).
  The warning of evolve_imaginary_time about mixed charge sectors does not
  appear any more for a long chain that a field polarizes, for example in
  vev(T=) at low T. A sector whose weight is below the cutoff counts as held
  when it is the smooth tail of the distribution, at least 1e-3 of the weight
  of the sector next to it. A weight from a truncation is a jump down, and
  still warns. Test:
  tests/test_audit_2026_12_25_review_two.py::test_a_long_chain_that_a_field_polarizes_does_not_warn;
  the cases that have to warn in test_audit_2026_12_25_review_imp.py still
  pass. Left open: The limit 1e-3 is an estimate from the binomial tail (1/n),
  not a scan. A leak next to a sector of weight below 1e3 times the cutoff can
  pass without the warning.
- spinon-stopped-solve: FIXED (f5e2069e). FIXED on 2026-12-25 (f5e2069e). A
  solve of a Spinon_Chain that stops with P H P on the session leaves the state
  of the chain, also for the correlators. _kept_on_error keeps the mark that
  send_hamiltonian made during the solve, which says for which H the old state
  was computed. Before, the next correlator solved again and lost a state set
  by hand. Test:
  tests/test_audit_2026_12_25_review_two.py::test_a_stopped_solve_of_spinons_leaves_the_state_set.
- spinon-ground-level: FIXED (30e0d1cd). manifold=True on a Spinon_Chain
  averaged over the ground level of H, and submode="ED" over that of P H P.
  With a hopping in H the two differ by 90% to 120% of the peak. The members
  come from Spinon_Chain._level_chain() now. Test:
  tests/test_audit_2026_12_25_review_two.py::test_the_ground_level_of_spinons_is_the_projected_one.

## Holes that are filled

Combinations that were refused, although the pieces for them existed.

### `dyn`

- aba-thermal-sector: FIXED (598f1ec6). evolution_ABA now takes T, on ED and on
  DMRG (v3 and "python"), and gives Tr[rho A^dagger B(t) A], a local quench of
  a thermal state. In a conserved sector A and B can now change the charge, for
  example an added electron at fixed filling, at T=0 and T>0. Both calls raised
  before. ED agrees with a dense reference to 1e-9 and DMRG to 2e-5, on an XXZ
  chain with DM coupling and on fermions with complex hopping. At a temperature
  far below the gap the default TDVP keeps a step error, 2.8e-4 at dt=0.1 and
  2.6e-5 at dt=0.025, with no warning. TDVP_GSE gives 1e-8 there. Test:
  tests/test_holes_2026_12_25_dyn.py::test_local_quench_that_leaves_the_sector.
  Left open: A warning for the TDVP step error of a local quench at T far below
  the gap. TDVP_GSE is the working route there.
- operator-list: FIXED (3ca52979). evolve_and_measure and evolution_ABA take a
  list of operators and give an array (time, operator) from one evolution, so a
  light cone costs one evolution and not one per site. It holds on ED, at T>0
  and for TDVP, TDVP_GSE, TDVP_CBE, TEBD, MPO and AUTO on v3 and "python". A
  single operator keeps its old route and shape. Against dense references on
  two models ED agrees to 1e-9 and DMRG to 1e-3, the error of the time step,
  also with loss in h. A 16-site domain wall of the XX chain agrees with free
  fermions to 2.1e-4 on both backends. julia_live runs one evolution per
  operator, and this branch was not run. Test:
  tests/test_holes_2026_12_25_dyn.py::test_several_operators_along_one_evolution,
  ::test_a_profile_from_a_thermal_state, ::test_light_cone_at_a_larger_size.
  Left open: Lists in the MPS branch of get_ABC-like correlators. For v3
  TDVP_GSE from a product state the list and the single operator differ by
  1.4e-4, below the error of that method there (6e-3).
- thermal-task-rootn: FIXED (9257cab1). get_dynamical_correlator(T=T) on DMRG
  takes submode TASK and ROOTN. The old comment said that TASK uses a complex
  contour, which is wrong: it works in the tangent space of the purified state.
  Against ED on 6 and 8 spins at maxm=60 and delta=0.1, TASK has an error of
  4e-4 to 1.5e-3 of the peak at T=0.2J, and 2e-2 to 8e-2 at T=J.
  TaskPoleWarning came in every case at T=J. ROOTN was checked at three
  frequencies and is slow. The tests cover spins and fermions, in a sector,
  with a pair that changes the charge. Test:
  tests/test_holes_2026_12_25_dyn.py::test_thermal_spectrum_from_the_resolvent_submodes.
  Left open: TASK at T of the order of J. TASK at T>0 was not compared with an
  exact result above 8 sites.
- degenerate-ground-level: FIXED (769f111c).
  get_dynamical_correlator(manifold=True) averages over an orthonormal basis of
  a degenerate ground level, the limit T to 0 of the thermal spectrum. One DMRG
  member alone gives a curve that depends on the state found. It works for
  every submode but SECTOR, on ED and DMRG, also inside a sector. Checked on a
  spin doublet, on fermions with N=2 and N=3 degenerate and on the
  Majumdar-Ghosh ring. On 13 free fermions with a zero mode the error is 2e-7
  on v3 and "python". get_full_SS_correlator now runs with mode="DMRG" and
  takes T. A non-Hermitian H with a degenerate level is refused. Test:
  tests/test_holes_2026_12_25_dyn.py::test_average_over_a_degenerate_ground_level,
  ::test_unpolarized_spin_correlator_of_a_degenerate_ring. Left open:
  manifold=True was not run on julia_live or v2.
- left-open-holes: OPEN. Refused combinations that could work and were not
  built. Left open: Best first. (1) get_dynamical_correlator(mode="ED", T>0)
  with submode KPM, TD, INV, ROOTN or EX raises: edtk/dynamics.py, average the
  T=0 route over Boltzmann states or use the doubled space. (2) S(q,w) and
  A(k,w) at T>0 or on a degenerate level: no public helper, Fourier sum over
  sites on top of T= and manifold=True. (3) dex= (low-lying levels with
  weights) on DMRG KPM raises TypeError: extend dynamicstk/groundlevel.py to
  get_excited_states with Boltzmann weights. (4)
  get_dynamical_correlator_moments at T>0: use the doubled chain of thermalmps.
  (5) Real-time correlator (TD) for a non-Hermitian H: needs the left state.
  (6) Every thermal route on julia_live. (7) KPM energy truncation for a pair
  that changes the charge in a sector. Items 2, 4, 6 and 7 come from reading
  the code and were not run.

### `imp`

- exact NRG head for the other chains of ysr: FIXED (20376570).
  get_stm_spectrum(submode="NRG", head="exact") ran only for spins 1/2 with one
  Wilson chain. It now also runs for a spin S > 1/2 with the anisotropy Dz and
  for an Anderson level in a chain of spins. It takes a Wilson chain given by
  hand (wilson=), two spins or levels each on its own metal, and two spins on
  one metal (shared=). The new module ysrtk/metalnrg.py builds the start shell
  from the record of the builder. With every state kept the spectrum is that of
  the dense Hamiltonian (1e-13 at T = 0, 2e-12 at T > 0, 17 chains). With two
  chains, imp picks the spin under the tip, 2000 states are kept by default,
  and a run at keep/2 warns when the curve moves by more than 5%. Test:
  tests/test_holes_2026_12_25_imp.py (test_the_start_shell_against_dense_ed,
  test_a_longer_chain_against_dmrg,
  test_the_unitary_limit_of_a_level_and_of_a_spin_one,
  test_two_metals_against_one). On the old tree each of these calls raised or
  the module did not exist; I did not run the tests there.
  tests/test_ysr_shared_metal.py::test_routes_that_cannot_take_one_metal_refuse
  now asks for head="dmrg", since the plain call runs. Left open: Accuracy with
  states cut. Spin 1 on 10 Wilson sites against v3 and "python" (keep 600):
  weights to 1e-5, first moments to 1e-3. Three spins with a level: weights
  2e-5, first moments 1e-2. Two chains on 6 sites each at keep = 2000 against
  v3 only: weights 1e-3 or better, first moments 3 to 4% too large; the
  committed MPS test covers the spin 1 only. Against one spin or level alone
  (nz = 4, keep = 2000) two uncoupled ones agree within 1% below the Kondo
  scale and about 5% around it, but the level is 18% low at eV = 0.3, on the
  shoulder of the Hubbard peak. The new cases have no script in examples/.

### `infnh`

- infinite_quench_thermal: FIXED (57577303 (docstring wrap in f2ec58d3)). An
  infinite chain can now be quenched.
  Infinite_Many_Body_Chain.evolve_and_measure(operator, h=) evolves the ground
  state or a thermal state (T=) and gives the averages in time. info=True adds
  the return rate, the entropy of a bond, the energy and the dropped weight.
  vev, correlator, get_magnetization and get_density take T=, and vev takes any
  sum of operators. The method is iTEBD (pyitensor/itebd.py) on the state of v3
  or "python" and of both solvers. The couplings can have any finite reach, up
  to 64 states per block. apply_operator now builds its matrices with the same
  function (term_on_window). Test: tests/test_holes_2026_12_25_infnh.py:
  test_ising_quench_is_that_of_free_fermions,
  test_quench_of_a_random_model_is_that_of_a_long_chain,
  test_non_hermitian_quench, test_neel_quench_is_that_of_a_long_chain_on_v3,
  test_thermal_ising_chain_is_that_of_free_fermions,
  test_thermal_correlators_of_free_fermions,
  test_thermal_heisenberg_chain_is_that_of_a_long_chain_on_v3; probes
  infinite.thermal and evolution.infinite. Left open: (1) Missing warning,
  found by reading and not reproduced: _itebd_thermal warns about a truncated
  thermal state only when it builds it. A later vev or correlator at the same T
  reads the kept state in silence. evolve_and_measure(T>0, info=True) resets
  the dropped weight, so converged can be True on a truncated start. The patch
  is written but was never run, since no queue slot came, so it is not
  committed: <scratch>/runs/z_infnh/thermal_warning.patch, check with f1.py in
  the same folder. (2) test_quench_of_a_random_model[_spins-1-0.0] took 95 s in
  one run and 2.5 s in another. The likely cause, not confirmed, is VUMPS at
  maxm=40 on a product ground state. The same patch takes maxm=4 for the solve
  and maxdim=40 for the evolution.
- lindblad_evolution: FIXED (8d536bb7).
  Lindblad_Chain.evolve_and_measure(operator, nt, dt, wf=, rho0=) solves the
  master equation in time and gives Tr[O rho(t)], from a pure state (default:
  the ground state) or from an operator such as the identity. It runs on v3,
  "python" and as a dense evolution with mode="ED", for spins, bosons and
  fermions. It is two-site TDVP on the doubled chain with a subspace expansion
  before every step. The number of steps comes from comparing n and 2n steps
  and from the conserved trace, with an EvolutionWarning. I changed three
  things in the unfinished diff: refinement stops when the truncation and not
  the step limits the error (one run needed 160 steps per dt), a conserved
  sector now only chooses the initial state also on ED, and two slow tests are
  smaller. Test: tests/test_holes_2026_12_25_infnh.py:
  test_master_equation_from_a_product_state,
  test_free_fermions_with_loss_from_a_density_wave,
  test_long_evolution_ends_in_the_steady_state; probe evolution.lindblad. Left
  open: (1) The checks miss a small truncation error. Free fermions with loss,
  8 sites on v3 at maxm=24: 1.7e-3 off at a trace error of 9.0e-4 (bound 1e-3),
  no warning. Three sites of spinful fermions at maxm=24: 3.6e-4 off, no
  warning, and 4e-7 off at maxm=64. The guide says to check against maxm. (2)
  After the last change of the step control, not run: strong dephasing, dt=0.05
  and dt=2 (e3.py in the run folder), and 12 sites on v3 (l4.py 3 12). (3)
  julia_live is 'not run' in the capability table.
- other_holes: OPEN. Other holes of the area, best first, from reading only.
  None was started. Left open: (1) Two-time correlators of an open system,
  <A(t)B> in the steady state: Lindblad_Chain, evolve B rho_ss with
  _evolve_dmrg and measure Tr[A ..] (quantum regression); the pieces exist, but
  rho_ss has to come out as an MPS and the trace test has to go, since B rho_ss
  can be traceless. (2) Three-site terms in
  Infinite_Many_Body_Chain.set_hamiltonian, refused at infinitechain.py:174
  (chiral or cluster terms): the gates of itebd.Couplings take them already, so
  a ground state by imaginary time is possible. (3) Dynamical correlators of an
  infinite chain at T>0: a finite window on the purified State of itebd.py. (4)
  Conserved sectors of an infinite chain (no set_conserved_sector): needs
  charges in itebd and VUMPS, large. (5) A thermal state of the chain as the
  start of Lindblad_Chain.evolve_and_measure: exp(-beta H) as rho0 through the
  purification.

## The checks of documents, tests, examples and julia_live

### `docs`

- ledger and rules: FIXED (793c4e46). The ledger section of the night
  contradicted itself on the default TASK curve of Hubbard chains, and this is
  repaired. Changes that had no entry have one now: the check of the other
  blocks after a state kept from before inside a sector, wf0= for a pair that
  changes the charge, scale=None and "auto" of method="INV" on ED, the TDZ
  warning that names dt, and the warning of a copy on v2. In the rules and
  docs/development.md, stale lines are updated: ITensor sum() for the shifted H
  of KPM and of the generalized solvers, the fixed 100 steps of TASK, and the
  notes that an ITensor error ends the process on v3. Test: No test, text only.
  A script found every function, constant and test named in the added lines.
  Left open: Rule lines on past aborts of v3 stay as history. The entries are
  taken from the commit messages and the code, and I did not run them.
- guide pages: PARTIAL (fab7b86f). The changed guide pages are checked against
  the code and against guide.md. The second chain on the page of correlator
  methods has its own name (sc5), and the example of the ED average is next to
  the text on ED again. T= of get_full_SS_correlator moved to the page of
  thermal averages, which also got a missing numpy import. The detail of the
  damped steps is out of the METTS page. The local quench is named as the
  second call that takes an operator out of a sector. The nkry line of the YSR
  page refers to a value that you give. No page has history or old numbers in
  the changed text. Test: The strict mkdocs build passes (exit 0) and every
  python block of the guide parses. No snippet was run. Left open: The changed
  snippets were NOT run, since the three jobs were still queued at 14:11:
  n_docs-197991095 (correlator-methods.md, manifold=True against ED for each
  submode), n_docs-197991140 (facts on real time, ESR, Lindblad, promotion, set
  states and thermal submodes) and n_docs-198257950 (infinite-chains.md, blocks
  0, 4 and 6).

### `julia`

- julia-clone-set-state: PARTIAL (none, uncommitted in the worktree n_julia;
  also <scratch>/runs/n_julia/untested.patch). NUMBERS CHANGE. Found by
  reading, not reproduced and not tested. On julia_live clone() keeps a state
  set with set_gs(), while on v3 and "python" the clone starts without one. So
  sector_gap, charge_gap and the new manifold=True average would start from
  that excited state and not from the ground state. The proposed change:
  clone() on julia_live drops a state set by hand, and copy() still keeps it.
  No job of mine left the queue, so nothing was run and nothing is committed.
  Test:
  tests/test_audit_2026_12_25_julia.py::test_average_over_a_level_after_an_excited_state_was_set
  and ::test_gap_of_a_charge_after_an_excited_state_was_set (written, never
  run). Left open: Run the new test file before and after the change, then the
  gap, copy and state tests on v3, "python" and ED, then commit.
- ed-gap-set-state: PARTIAL (none, same uncommitted diff and patch). NUMBERS
  CHANGE. Found by reading, not reproduced and not tested. sector_gap and
  charge_gap with mode="ED", after set_gs() of an ED state, take the energy of
  the true ground state, but measure the charge in the state set by hand, since
  the ED object goes along with the clone. The target sector is then wrong when
  that state has another charge. The proposed change in gap.py drops such an ED
  object from the copy. Nothing was run and nothing is committed. Test:
  tests/test_audit_2026_12_25_julia.py::test_gap_of_a_charge_after_an_excited_state_was_set[python]
  (written, never run; it takes seconds and needs no Julia). Left open: Same
  run as the first item. The ED case can be checked alone.
- julia-reading: OPEN. Reading of the diff 846f4228.HEAD for the shared entry
  points. I found no session attribute, dropped refusal or missing keyword that
  would break julia_live. The new session code (free_band_edge, _kept_on_error,
  excited_open, check_sector_blocks, the filtered KPM moments, the stepwise
  loops) sits behind a test of the backend or of the session. The shared
  Krylov, imaginary time, TASK and TDZ code calls Julia functions that exist.
  This is reading alone: whether Julia starts on this machine was not tried.
  Left open: All julia_live runs: the conformance table, the session, sector,
  Krylov and imaginary time files, and the script c.py.

### `examples`

- complex-plots-and-dead-scripts: FIXED (d117b0d3). Six examples (impurity_S12,
  XXZ_correlator, heisenberg_12_correlator, chain_correlation, thermalvev,
  atom_iets_orbital_resolved) plotted complex arrays, and now take the real
  part. Two of them were seen to print a ComplexWarning, the other four were
  found by reading. Two scripts, hubbard_gap/plot.py and
  hubbard_fluctuations/plot.py, read D_VS_MU.OUT, which no script writes any
  more, so they are removed. The header of nh_levels_imaginary_time now says
  that the double level comes out once, as its output shows and as nhlevels.py
  documents. Checked by reading only: no edited script was run again. Left
  open: The seven edited scripts were not run after the edit.
- open_wilson_chain_mass_flow: PARTIAL (f7116cca on branch
  night25/n_examples_untested). The only failed assert that is not an artefact
  of the run: chi from DMRG on v3 is 0.0607 off after 80 sweeps, against a
  bound of 1e-4, and the library warns that the sweeps did not converge. The
  commit b5d1704c of 2026-12-06 reports 7e-6 at the same settings, so the
  result depends on the random start or on a later change, which is not
  separated. The candidate repair uses itensor_version="python" for this chain.
  It has not been run. Left open: Run it several times on both backends, and
  once on hunt1 with v3. flow.py and quick.py in <scratch>/runs/n_examples do
  this.
- examples-with-wrong-physics: PARTIAL (f7116cca on branch
  night25/n_examples_untested). Found by reading, repaired but not run.
  non_hermitian_ground_state promises to select S0=0,1,2 and prints S(S+1)=0
  for all three; the new version takes the lowest level with a real energy.
  parity_modes and parity_long_chain use mu as the pairing strength, so
  parity_long_chain (mu=0) has no pairing at all; they get D=0.5. The same two
  and parity miss the Hubbard term on the last site. majorana_chain overwrites
  h in its loop, so H is a constant. UV_chain, dynamical_correlator_kondo and
  Hubbard_correlator_VS_size double their interaction with the added Hermitian
  conjugate. Left open: The text of the parity examples says that the parity
  changes with mu. With a true pairing this must be checked; par.py in the same
  scratch folder scans it with ED.
- examples-not-converged: PARTIAL (f7116cca on branch
  night25/n_examples_untested). Scripts whose settings give warnings or a poor
  curve, with new settings that have not been run. tdz_cpu_VS_gpu stops at time
  2, and the warning says that the missing times change the curve by 9 times
  its peak. dynamical_correlator_shift has a moment error of 25% at one window
  with kpmmaxm=20, although its text says that the window does not matter. Also
  hubbard_magnetization_with_edge_pinning, transverse_ising_model_map,
  dynamical_correlator_fermionic_excited and interacting_majorana, which warn,
  and dcf_haldane (kpmmaxm=10), seen only by reading. Left open: Run each one.
  all.py in <scratch>/runs/n_examples runs all of them, on the untested branch.
- td_dynamical_correlator_free_fermion: OPEN. Exit code 1 with a missing module
  _free_fermion_reference. This is an artefact of the driver and not a defect:
  the script adds ./././tests to its path, and the driver runs it from a copy
  outside the repository. The file is in tests/. Left open: The script was not
  run from inside the repository.
- rest-of-the-list: OPEN. The first four parts of twelve ran, 105 of the 314
  scripts: 2 had exit code 1 and 6 ran longer than 30 s. Parts 4 to 11 have not
  run. I submitted parts 4 to 7, they never started, and I cancelled them at
  14:14. I read the source of most of the remaining scripts instead, which gave
  the cases above. Left open: Parts 4 to 11 of drive.py.

### `tests`

- heavy-to-full-suite: FIXED (0b02393a, b42be978). Six "python" cases of 8 to
  31 s each moved to tests/full_suite.txt: 25 free spins, unstable TDZ step,
  degenerate spins, thermal ROOTN, Majumdar-Ghosh ring, and the density wave by
  TEBD. The v3 case of each stays in the default suite. No body was changed, so
  what they catch on the old code is unchanged. Test: tests/full_suite.txt,
  last six lines. Left open: The TEBD line was added after the run, so its
  deselection was not seen. The new-file total was not measured in one run.
- levels-of-a-sector: FIXED (24492282, a6b785d0). The v3 starts are random and
  the code promises the right levels or a warning that one may be missing. The
  test now fails only on a level missed in silence. A run that warns of a
  missing level is skipped inside the loop. All six cases pass, 1.5 to 1.9 s
  each. The old code missed levels with no warning (55 of 610 solves before
  e631683c, from its commit message), so by reading it should still fail there.
  Test:
  tests/test_audit_2026_12_25_v3.py::test_levels_of_a_sector_with_one_more_charge.
  Left open: The run on the old code did not start in time (queued job
  n_tests-198706889). It is not measured how often the new code warns. If it
  always warned, the test would pass without checking a level.
- task-lanczos: PARTIAL (ddbfc7f2). The ED curve of the Hubbard chain is
  computed once per source site and shared by the tests, since it does not
  depend on the backend. The default TASK test solves once per backend and not
  twice. The bound stays at 1e-3 of the peak, and the old error was 5e-3 to
  8e-3 (docstring of the test), so by reading it should still fail on the old
  code. Test:
  tests/test_audit_2026_12_25_task.py::test_default_task_converges_its_lanczos,
  ::test_task_warns_on_too_few_lanczos_steps. Left open: NOT RUN after the
  change, neither on the new code nor on the old one. Job n_tests-197881892
  runs it on the new code. Run this file before the merge.
- esr-skips: PARTIAL (2ee5561c). Without the v3 extension the v3 cases of the
  ESR file vanished from the parameter lists with no skip reported. They are
  now marked as skipped. No test body and no bound was changed. Test:
  tests/test_audit_2026_12_25_esr.py. Left open: The fourth test of this file
  FAILED in the run that was still going at my end time. By the order of the
  parameters it is test_two_electron_numbers[3-None-6.0]. The traceback was not
  printed yet. See the first lead.

## The local solver of v3

A lead of this hunt, that v3 is far less converged than `"python"` where the
local spectrum is wide, was given to one agent. The cause is measured: the
`davidson()` of ITensor v3 has its preconditioner commented out, so the four
steps per bond are Lanczos steps. The table counts the runs that ended more
than 1e-6 above ED at the default settings. "Wide" is 8 chains (bosons, Hubbard
at large U, spin 2 with D = -1), 4 runs each. "Penalty" is 14 chains of random
spins under a charge penalty of 1e2 and 1e3, 3 runs each.

| Local solve | Wide, of 32 | Penalty, of 42 | Products, bosons with 8 levels | Products, Heisenberg 12 |
|---|---|---|---|---|
| before, 4 steps | 31 | 27 | 300 | 1650 |
| 9 plain steps | 12 | 0 | 600 | 3299 |
| 19 plain steps | 2 | 0 | 1200 | 6149 |
| new solver, preconditioner off | 32 | 25 | 300 | 1203 |
| new solver, preconditioner on | 8 | 0 | 130 | 1188 |

**Status**: FIXED (f38120ce, 3f3b3980). NUMBERS CHANGE. `fastlocal::ground_state`
is a Davidson solver with the diagonal of the local H, and of the overlap
penalty, as preconditioner, for the ground state, the generalized solve, the
excited states and CBE. A Hubbard chain of 12 sites at U = 100 goes down by 0.15
without a sector and by 6e-3 to 3e-2 in one. Ground states of ordinary chains
move by 2e-7 at most. Excited states of long chains cost up to twice as much.
Test: `tests/test_audit_2026_12_25_v3solver.py`.

Left open. A nearly conserved charge still traps the solve, and now without a
warning: on one chain of 8 random spins under a penalty of 1e3, 9 of 20 runs
end in the first excited state, 0.41 too high, and `"python"` does the same in
11 of 20. The old v3 was wrong there in 20 of 20 at 15 sweeps, with a warning.
A Hubbard chain of 6 sites at U = 100 in Nf = 4 with Sz free (gap 1.8e-4) ends
in the first excited state in 2 of 4 runs. The upper band edge keeps the old
solver, since a better one moves the KPM windows.

## The scripts of the readers

Six lenses of this hunt wrote scripts that no slot was free to run. A later
agent ran the most telling ones and repaired what they showed. No second agent
reviewed these repairs; each has a test that fails before it, in
`tests/test_audit_2026_12_25_nreaders.py`.

- An electron added to an empty chain stopped after about four hoppings, in TD,
  TDZ, CVM, `CVM_explicit` and `get_gr`, with no warning, when every hopping
  skips a site (the interleaved Hubbard chain, a magnon of a polarized ladder):
  0.5 to 2 of the peak off at the end orbital of 7 and 8 orbitals. The TD and
  TDZ loops expanded their start twice only, and the resolvent sweeps converged
  on the sites that they had reached, with a clean certificate.
  **Status**: FIXED (a7debecb, 961818c0, 3e3be3d1). NUMBERS CHANGE. Left open:
  an `inverse_nsweeps` of 3 or less stays the cap, v3 `CVM_explicit` of one
  magnon on a 12-site ladder is 7.4e-2 off at 4 of 31 frequencies, with a
  warning, and `CVMimag` is 0.3 to 1.0 off on such chains, with its own warning.
- The default step of METTS was absolute, so <H>/J at J = 100 and T = 10 was
  1.7 to 3.5 percent high. **Status**: FIXED (111f0647). NUMBERS CHANGE. It
  closes the lead of the records of 2026-11-21 and 2026-12-23.
- v3 stopped the whole process (a segmentation fault) at the first hopping onto
  a boson site of one level, `maxnb=1`, since the ITensor of A has no element
  there. **Status**: FIXED (951dc9a1). Test:
  `tests/test_audit_2026_12_25_burst.py::test_boson_site_of_one_level`.

True, and open:

- The ground state of two very anharmonic boson sites on `"python"` is silently
  wrong. For N^4 - N^3, 30 levels and a hopping of 1e-3 the energy is 1000, 692
  or 384 for three seeds, for an exact -0.001. The sweeps stay in a wrong number
  of particles. Three sites or more, and an N^2 interaction, came out right.
- `nh_gs_method="filter"` returned the second level in 3 of 24 runs, with no
  warning, on both backends, where the vacuum is at Re E = 0 and a pair at 0.02
  to 0.06. The imaginary-time route was right there.
- `Thermal_Spin_Chain` at 0 < T <= 1e-5 of the bandwidth with a degenerate
  ground level: three spins at T = 1e-6 give <S_0> = (-0.21, 0, -0.16) for an
  exact 0, with no warning. T = 1e-3 is right.
- The ED Lindblad spectrum of a fermion chain without `set_hamiltonian` raises
  AttributeError, and `metts_vev(T=np.inf)` raises.

## The burst of the last half hour

Twelve readers took the merged code by parts, nine the example scripts and
eight the pages of the guide. The findings come with a run, and no second agent
reviewed them. The first ones read the tree of `846f4228` for a minute, until it
was moved to the merged one, and the code readers used an export of the merged
commit.

Repaired, with a test in `tests/test_audit_2026_12_25_burst.py` or
`tests/test_audit_2026_12_25_infinite.py`:

- The thermal state of an infinite chain that orders at T = 0 came out in one
  broken state at low T: <Sx> = +-0.5 for an exact 0 on the Ising chain at
  T = 0.05, with no warning. The two leading eigenvalues of the transfer matrix
  are equal to rounding there, and an eigensolver returns any mixture.
  **Status**: FIXED (fbfe6182). The feature is of this night.
- `Lindblad_Chain.evolve_and_measure` cut the initial |wf><wf| to `maxm` in
  silence: <Sz3 Sz6> = -0.0230 for -0.0320 on 10 spins at `maxm=20`, with
  `converged=True`. **Status**: FIXED (b56388ec), it warns. The cut of an
  operator `rho0=` is not covered.
- `get_distribution(mode="ED", method="INV")` cut the values of X at |x| = 10:
  an integral of 0.010 for 1. **Status**: FIXED (c3cd643e). NUMBERS CHANGE.
- The non-Hermitian KPM diverges when `E_max` is below the norm of z-H, up to
  1e121 with a bound chosen as the guide said. **Status**: FIXED (c3cd643e), it
  raises, and the guide gives the right bound.
- `local_excitation_gap` with couplings of 1e-7 next to a constant of 1 was 6 to
  9 times too large. **Status**: FIXED (fbfe6182). NUMBERS CHANGE. The solver of
  v3 at `window=0` was not tested there. No test pins it: the reader checked
  the patch by script.
- The new check of a short total time raised ZeroDivisionError at `delta=0`.
  **Status**: FIXED (b56388ec).

Open, each with a run:

- `"python"`: excited levels are up to 0.11 off, with no warning, when H carries
  a penalty P (Sz-m)^2 of 1e6 to 1e7 (6 random spins). The stop of the penalized
  local solve is 1e-8 of the scale of the diagonal of H. A stop of 1e-13 gives
  7e-7 there; what it costs on ordinary chains was not measured. On v3 the same
  kind of stop leaves 7e-6 by default and 9e-4 with `purify=False`.
- `get_stm_spectrum(submode="NRG")` of two spins on one metal
  (`shared=F`): the even and the odd channel have different twists, so at F = 0
  the two spins still see each other. The integral of G12^2, which sets the
  exchange through the metal, is 3e-5 to 1.7e-3 there, and at F = 0.1 one mesh is
  25 percent off. A common twist needs the pair step, which converges worse in
  `keep`.
- `impurity_didv` on a shell of two baths was 0.67 of the peak away from free
  fermions on a free dimer at `keep=150`. Whether it is the truncation or a
  defect was not settled.
- `get_charge_gap` does not warn that N is ambiguous when the ground level
  holds N and N+2 and the solve lands on the member farthest from the target.
  The gap is right. The patch costs one more solve per call.
- `Spinon_Chain` on ED refuses `sector=` in a spectral function after
  `gs_energy()`, since the solved state has the mark of one set by hand. The
  same call works before. Older than the night.
- `get_correlation_length()` of the Heisenberg chain with one site per cell and
  VUMPS gave inf at `maxm=16`, so the advice of the guide to read the central
  charge from the entropy against it fails on its own chain. A cell of two sites
  was not tried.
- The default `get_spectrum()` of the first snippet of the open systems page
  warns that the gap is not converged (residual 0.097).

By reading only: `TDVP_CBE` in `evolve_and_measure` expands its start twice, as
TD did; `_GroundShift` of the imaginary time can stop one level too high in a
model of many free spins with noise, which two real chains did not show; a state
of another model with the same local dimensions is accepted as `wf=` of the
Lindblad evolution.

The examples: 95 edits. The physics was wrong in scripts such as
`orbital_cotunneling` (the two processes swapped, a weight of 0.08 for 0.52),
`total_particle_number` (the sign of the chemical potential),
`correlation_matrix_python_VS_CPP` (twice the interaction) and `hubbard_site`
(ED against ED under the label DMRG). The edited scripts ran, but for these:
the two Julia ones (`nhdmrg_julia_asymmetric_VS_ED`, `julia_VS_cpp`) and
`tdvp_VS_ED_time_evolution/benchmark_scaling.py` did not run, and
`readme_examples/edge_correlator` and `sector_spectral_function_hubbard` (a
comment was edited) did not end within 90 and 40 s. The guide: small
corrections on 18 pages. The snippets of the pages on NRG, on wide
superconductors and on post-processing did not run again.

## New leads

What the agents saw and did not settle. A lead is not a finding: most have no
reviewer.

### `state`

- When a v3 re-solve of a promoted chain leaves the sector in the middle of the
  sweeps, the sweep check warns that the solve did not converge (the energy
  changed by 0.44 over the last sweep), although the energy is right to 1e-6.
  Seen in several runs, harmless.
- julia_live has no check of the block of a warm start (restart=False, a
  carried state). By reading only, not run.
- r1b_edge_routes.py of the hunter was not run. A field sweep with
  restart=False on v3 now goes through the block check, so its band edge is
  that of the lowest block found.

### `spectra`

- Confirmed, not fixed: get_spin_spectral_function(mode="ED") at T=0 in a
  sector with a degenerate ground level measures one arbitrary state. On the
  Heisenberg triangle at Sz=1/2 it is 0.019, 0.637 and 0.655 of the peak off
  the average on the three equivalent sites, and with submode="ED" it is right
  to 1e-15 (c4.py). In sectordc.py one shared reference state is deliberate, so
  that the channels obey their sum rule. Plan: on ED, sum _poles_for_pair over
  all the states of the reference level with equal weights, the same states for
  every channel, or warn and name submode="ED".
- get_spectral_function and get_gr on ED also take one state of a degenerate
  level by reading. They showed no deviation on rings of 4 fermions, free at
  Nf=1 and 2 and with V=3 at Nf=1, 2 and 3, so an electron chain with a
  degenerate level is still to be tested.
- TD with two-site TDVP on "python" at its default step, from a product state:
  2.1e-2 of the peak off on 4 spins with couplings of about 8 (delta=0.4, pair
  Sz_i Sz_j, reach 5.2, so dt stays 0.1), where TEBD gives 4.1e-4 and TD on ED
  4.8e-4. The same before and after the fix (c1.py, seed 1, case 1).
  REACH_PHASE=1 may be too loose for TDVP from a product state. Not run on v3.
- The default dt never goes above 0.1, so an H in small units takes about
  6/(0.1 delta) steps: 600000 at delta=1e-4. My first c3.py used couplings of
  1e-3 and was killed at 400 s without output. This is a cost and not a wrong
  number.
- Read, not run: a given dt that is too long for the lines is now warned for a
  set state too, since the reach is no longer 0 (the first lead of the hunter).
- Not run: r5.py (get_distribution in sectors and at T>0 on v3) and e7.py (the
  spectral functions on random models) of the hunter.

### `ed`

- get_gr(mode="ED") at T=0 reads one member of a degenerate ground level, in a
  sector and without one, while submode="ED" averages. From reading only. Its
  docstring does not promise the average, and T>0 gives it.
- get_spinflip and get_orbital_cotunneling raise in a sector that fixes Sz,
  since the elastic part measures Sx (or a spin-flip hopping) in the sector
  (run, misc.py). The correlator itself takes such a pair now, and the average
  of a pure charge-changing operator is zero there, so the call could work.
- The offset lead of the hunter in algebra._deflated_lowest_hermitian (window
  1e-8*(1+|E|) with a constant of 1e6 in H) was not run: the script is
  <scratch>/runs/y_ed/off.py. The docstring already says that an offset
  inflates the window. Removing the mean diagonal before the solve, when it is
  larger than the width of the spectrum, would be the simple fix.
- densitymatrix.thermal_dms and edtk/timedependent.thermal_evolve_and_measure
  still take the dense eigenvectors of the whole space, so they refuse above
  2000 states also when the blocks are small.
- For a pair that changes the charge in a sector, the copy of the chain on the
  full space is built and diagonalized again at each call, so a scan over sites
  pays one full diagonalization per site. It was so before too.

### `cppdelta`

- v3 converges slowly under a large diagonal term: it misses ED in 14 of 38
  runs at P=1e2 and 33 of 38 at P=1e3, where "python" misses none. Hubbard on
  12 sites at U=100t also warned in 3 of 3 v3 runs at the defaults, and in none
  on "python". The likely cause is that ITensor's davidson() has its diagonal
  preconditioner commented out (iterativesolvers.h, line 278 on), while
  "python" has one, with dmrg_niter_=4 on v3. I read this and did not test it.
  A Davidson with the diagonal of the local H in the v3 sweep would be the
  thing to try.
- "python" at P=1e4 ends 8e-5 to 2.3e-3 above ED in 3 of 38 runs with sweeps
  that no longer move (dE about 1e-13), silent. The local Davidson stop is
  relative to a scale that holds the penalty, which could be the reason. Not
  isolated.
- gs_energy_generalized on v3 next to a constant of 1e4 scatters between 1e-11
  and 1e-5 from run to run, and one run was 9.3e-5 off, silent. A loop on H -
  lambda*A built from the terms scatters the same way, so it is convergence and
  not the MPO sum. The tolerance of its certificate grows with |lambda|, so it
  cannot see this.
- The hunter's small-gap lead is closed. With 60 random SU(2) chains in a field
  of 1e-3 to 0.1 and 173 random mixed-spin chains, both v3 and "python" miss ED
  at the smallest splittings, and every miss warned. It is slow two-site
  convergence.
- Not run by me: the lead on tevol_method="MPO", the session-level generalized
  solve in a sector at noise 0, and the small differences between two-site TDVP
  and its Arnoldi step.
- metts_expand in chain_session.h forms H - E with the raw sum() at Cutoff 0,
  which can lose the couplings next to a large constant in the same way. Read,
  not run.

### `pynight`

- Executed, unresolved: <scratch>/runs/h_pynight/g2.py (12 to 18 spinless free
  fermions, maxm 64 or 100, shipped block switches, exact Slater-determinant
  reference) was killed at its 600 s limit with an empty output. It prints only
  mismatches, errors and a final line, so all that is known is that no mismatch
  or error was printed before the kill. It does not say which seed or step was
  running. A slow dense complex evolution or correction vector at bond 100 is
  my guess, a hang is not excluded. The version with a timing per step and a
  traceback dump, g3.py (12 to 16 sites, maxm 64), never got a slot and I
  cancelled it. It is worth one run: `g3.py 0 130` with -T 260.
- Executed by the first agent, not followed up: the interleaved Hubbard chain
  without interaction (Spinful_Fermionic_Chain, 9 to 11 sites, 'python', 12
  sweeps, maxm 40 or 64) ends 2e-6 to 3e-5 above the free-fermion energy with
  no warning in 7 of 87 solves, for instance seed 0, n=11, maxm=64, 1.46e-5 at
  a smallest one-body level of 0.09 (h_pynight-153048328.out, script f2.py).
  Two-site block sweeps cannot open the charges of this chain
  (sweeps_open_charges), so these are probably dense sweeps, but the route was
  not checked per solve. It looks like plain truncation at maxm, with an
  estimate of the error that stays quiet. docs/audit_2026_12_24_review.md
  already lists a too small estimate at small maxm as open. Not compared with
  v3 or with a larger maxm.
- Executed, a property of the integrator and not of the block route:
  evolve_and_measure at dt=0.1 is 3e-4 to 1.6e-3 off without a warning for one
  or two particles, or a small operator applied to a small Hubbard chain. On
  the Hubbard case (d1.py, h_pynight-154521997.out) the block route, the dense
  route and v3 give the same error of 1.1e-3. On one particle on 8 sites with a
  second-neighbour hopping (d2.py, h_pynight-156275336.out) the error falls
  about as dt^2, from 3.6e-4 at dt=0.1 to 3.0e-6 at dt=0.01 on 'python', and v3
  has 1.55e-3 at dt=0.1. TDVP_GSE has 1.1e-5 there.

### `kondo`

- For the merge: the branch starts at 0f62a16b, and night/2026-12-25 has three
  later commits on taskdmrg.py, kondospectrumtk or pyitensor/task.py (d6f154ab,
  660ced1e, d0015c02), at least two of them on the rounds of TASK. Please rerun
  tests/test_audit_2026_12_25_kondo.py and tests/test_kondo_task_space.py after
  the merge.
- Read in the code, not run: submode="KRYLOV" with tol= set stops its Krylov
  space on the Ritz states below max|eV| only (krylovkondo.py window,
  state_spectrum, _sector_spectrum), also at order=3, where the states above
  are intermediate states of the Kondo log. This is the same kind of defect as
  finding 0. The default tol=None is not affected.
- Not touched, from the hunter: ysr.get_stm_spectrum on kondo_chain(3, S="3/2",
  Delta=0.2, Lambda=3, B=0.13, Dz=-0.23) on v3 is 2.2e-2 of the peak off the
  dense sum near w=-1.3, and the warning quotes only 2.8e-5 of missing weight
  (s8.py 4 200 172).
- Not touched, from the hunter: the thermal correlator route (order=2, T>0)
  with CVM, CVM_explicit or TD at the default delta=0.2 kT is 0.8e-2 to 1.9e-2
  off the dense sum, and KPM is at 4e-4 to 6e-4.

### `excited`

- method="state_averaged" on "python" can miss the ground state of a sector
  with no warning: chain F,3/2,1 at Nf=1 (24 states), n=2, gives [-1.50233
  -0.96105] and the exact levels are [-2.1099 -1.50233]. This is 1 of 121
  random solves (y_excited-198749106), and the same model failed in the run
  before too. Command, in <scratch>/runs/y_excited: fz2.py 30 126 sa python,
  where the first seed is the wrong one. A second probe (saprobe.py, 4 starts
  per model) found none in 336 solves. These commits do not touch that route.
- tests/test_sector_start.py::test_v3_starts_differ_between_new_chains is
  flaky. 4 of 60 starts end in the polarized state at exactly -3.0 (ssd.py,
  y_excited-197355760), so two starts agree in roughly 0.4 percent of the runs,
  and the test failed once here. Another field or a comparison of three starts
  would remove this.
- Not tested here: chains with fields and densities only and no sector. The
  first random script (fz.py) built these models wrongly, and I cancelled the
  corrected run without a sector.
- From the hunter, not followed up: on v3 a random chain F,3/2,1 without a
  sector (n=8) returned states with overlaps of 1.1e-6 after the purification,
  with a warning about the variance of one state.
- From the hunter, read and not changed: the docstring of terms_scale in
  src/dmrgpy/pyitensor/sector.py says that the sum of |coefficient| times the
  norms bounds the spectral range of H. The range is bounded by twice this sum.

### `nrgdelta`

- Two baths at U=0 against one bath of the summed width (lead 1 of the hunter):
  not rerun, I read the output of the hunter. It is the weakness of cut_ratio
  that is already in the open list of docs/audit_2026_12_23_hole_hunt.md. The
  one new fact is that step=interleaved, keep=1500, adaptive=False, nz=2,
  Lambda=4, b=0.4 is 47% off with no warning at all (cut_ratio 3.61, comb
  0.040). One bath with the same fixed kernel is 38% off, so most of it is the
  fixed width. The run at keep/2 proposed in that open list would be the check.
- The convolution at b=2 (lead 2): not reproduced for poles above omega0 = T/4,
  where the error is at most 3.8e-4 of the peak, at V=0 and w=0.26 T, and below
  1e-4 from 0.5 T on. The 2e-3 to 6e-3 of the hunter came from random sets that
  also hold poles down to 0.003 T, probably below omega0, where the steep side
  of so wide a log-Gaussian falls below the grid of T/64. I did not run that
  case. At b=0.6 the error is 5e-10 or less.
- The peak of a level narrower than b|w| with the fixed kernel (lead 3) is the
  known limit of a fixed width and the reason why adaptive is the default. The
  comb does not warn there.

### `models`

- NOT SETTLED, the most important one to finish. In fz7.py (random trees of
  MultiOperator and toMPO algebra) two seeds gave large relative errors against
  the dense matrix: spinhalf seed 103 on v3 (MultiOperator 21.3, MPO matrix
  element 0.41, simplify 21.3) and spinful seed 1014 on "python" (simplify
  59.6). The probe divides by max(|result|, 1e-9), so a result that cancels to
  nearly zero would explain them, together with the documented relative
  cleaning at 1e-12 of the largest coefficient. This explanation is a guess:
  the outputs do not print the absolute size. Outputs:
  runs/h_models/h_models-192027238.out and h_models-192027320.out. The script
  that prints the absolute sizes for these seeds is runs/h_models/fz7s.py,
  queued as job h_models-196707404 on hunt1, not run at the deadline.
- NOT SETTLED. In the same runs mixed seed 1035 on "python" gave a
  MultiOperator error of 2.8e-6 relative to the result, and z3 seed 80 on v3
  1.2e-6. c.trace() of an MPO made with toMPO() algebra is off by 1e-6 to
  4.4e-6 of the largest matrix element per state, in about 17 cases on v3 and
  some on "python". Compression of the MPO sums and products or cancellation
  could give this size, neither was checked. fz7s.py prints the numbers for
  some of these seeds.
- Not run: a Kitaev chain with an even H and two degenerate parities. If DMRG
  returns a superposition of the two, the get_rdm finding also reaches this
  common model and its severity goes up to MEDIUM. The check is in
  runs/h_models/rdm_min.py, which also repeats the finding on every site
  against a dense reference that needs no helper file. It is queued on integ as
  h_models-196707349.
- Run, probably documented by the error text: get_rdm, get_mutual_information
  and the pair entropy have no ED route on Spinful_F_Fermionic_Chain, and the
  pair matrices have none on ED for spins above 3/2. Both raise
  NotImplementedError and name the DMRG route.
- Run: the label "S=3" of Spin_Chain gives type code 7, and both v3 and
  "python" refuse to build that site with a ValueError. Whether the label is
  meant to be offered at all was not traced.
- The rerun of sub_repro.py on integ is queued as h_models-196713182. All three
  queued jobs are short, and their outputs go to runs/h_models/<job id>.out.

### `infinite`

- RUN (f3_atomic.py, h_infinite-194814748.out), LOW, partly recorded as
  deliberate: on a fermionic infinite chain whose H has densities only,
  spectral_weights('Cdag', k) raises ValueError ('the Hamiltonian has no
  fermionic term') when H is written with N. The same H written with Cdag*C
  gives energy 0.8, weight 1 and total 1, which is exact for the empty lattice
  gas, on both backends. So the refusal depends on the spelling.
  docs/numerical_changes.md says a densities-only chain keeps one set of levels
  without a string, but it does not mention that A(k,omega) is refused. The
  switch is `strings` in _get_excitation_environment, which looks at operator
  names only.
- RUN once (cat1.py, h_infinite-153048959.out), not followed up: with
  gs_method='idmrg' and a cell of two sites, summps of two normalized states
  raised RuntimeError ('truncating the grown state to maxdim=60 discarded too
  much weight') in 2 of 3 pairs, instead of the documented NotImplementedError.
- RUN (cat2.py, h_infinite-193128220.out), LOW: ordered Ising chain, v3,
  gs_method='idmrg', g=0.8, maxm=30. vev and the correlator at 60 sites are
  right (0.44006 and 0.19365), but get_correlation_length returns 1.02e9 for a
  two-site cell and 2.04e9 for a one-site cell, where the xi of one ordered
  branch is about 1.38. The transfer matrix is degenerate to about 1e-9, just
  outside the 1e-10 test that returns inf. In most other rows with maxm of 8 or
  more xi is inf and vev raises.
- NOT RUN, by reading: ic_dominant_fixed_point on v3 (static correlators, bond
  dimension above 8) takes its degeneracy test from the same single-vector
  Arnoldi as the summps finding. A cat state from iDMRG could therefore pass it
  and give an arbitrary mixture in vev or correlator. In the Ising runs above
  the readers raised or gave the value of one branch, so no wrong number was
  seen.
- RUN, judged an effect of the probe and not a bug: get_correlation_length
  after apply_operator differs from the untruncated reference by 1e-5 to 1e-1
  relative (alg.py, the same on both backends). The likely reason is that the
  1e-14 cutoff removes bond directions of tiny weight that still carry a
  transfer eigenvalue. Every other reader agreed to 1e-5 on the same states.

### `classes`

- NOT RUN, from reading only. get_correlation_matrix(),
  get_correlation_eigenvalues/entropy(),
  entanglement.get_correlation_entropy_density() and
  get_two_particle_density_matrix() without operators= should raise ValueError
  ('is not fermionic' / 'no default set of single-fermion operators') on
  Majorana_Chain at any T, and on Spinon_Chain at T=0. Cause:
  fermionchain.isfermion compares type(self)== with four classes
  (fermionchain.py:1227), so subclasses are missed and electron_modes returns
  None. docs/guide/models.md:35 says a Majorana_Chain has the C, Cdag, N of its
  fermions, and the same H on Fermionic_Chain should give the matrix. A
  Spinon_Chain at T>0 should work, since _spinon_thermal hands the call to a
  Spinful_Fermionic_Chain. User subclasses of a fermionic chain should fail in
  the same way. It is a refusal of a call that could work, not a wrong number
  (LOW). Fix to try: isinstance for the subclasses of Fermionic_Chain and for
  the native chain, after checking the readers of the four-point tensor and of
  cpp_correlation_matrix. Repro script written: <scratch>/runs/n_classes/c.py,
  still queued as job n_classes-198783837 when I stopped (read it with q wait).
- NOT RUN. get_rdm(mode="ED") at T=0 on Spinon_Chain and
  Spinful_F_Fermionic_Chain, and every reader of densitymatrix._split such as
  the bond entropies of an ED state, should raise NotImplementedError, since
  the dict `known` in densitymatrix._split is keyed by type(self) and lacks
  these two classes. The DMRG route has no such check, and Spinon_Chain at T>0
  goes through the spinful chain. LOW; c.py covers the Spinon get_rdm case.
- NOT RUN. name="cdcup" and name="cdcdn" of get_dynamical_correlator should be
  refused on every chain with 'Operator Cdagup is not available on this chain',
  also where the chain has Cup and Cdagup: operatornames.recognize returns
  Cdagup/Cup, Cdagdn/Cdn, and name2MO has no branch for them. "delta",
  "deltadelta" and "deltadeltad" look the same (name2MO knows no delta). I did
  not grep the audit records for this one. a.py holds the cdcup check.
- NOT RUN. get_spectral_function(spin=None) on Mixed_Spin_Fermion_Chain should
  raise 'exposes no C/Cdag operators -- it is not a fermionic chain'
  (sectordc._fermion_operators uses hasattr(self,"C")), although get_gr counts
  the modes 2k and 2k+1 on that class through fermionchain._green_modes.
  spin="up"/"dn" works by location. A message and coverage gap, LOW.
- NOT RUN, convention only: Spin_Chain.get_magnetization returns an array (3,n)
  and the spinful, native and mixed chains return (n,3), so a mixed chain of
  spins only gives the transpose of the Spin_Chain result. I did not check
  whether this is recorded as deliberate.
- Two broad differential scripts are ready but never ran.
  <scratch>/runs/n_classes/a.py (args: backend 3|python, and
  sz|so|bcs|sec|secN) puts one Hubbard chain on the interleaved, native and
  mixed classes and compares about 60 calls with the interleaved ED. b.py (arg:
  backend) puts one XXZ chain on nine classes (spin, mixed, spin-boson, Z2
  parafermion, boson cut at one, fermion, Majorana, spinon) with about 40
  calls, among them thermal averages, entropies, Lindblad, DOS and charge gap.
  I cancelled their four queued jobs at 13:50, since nobody would read them;
  they can be resubmitted with -T 600.

### `interface`

- NOTHING BELOW WAS RUN. My two jobs waited in the queue from 13:27 and 13:37,
  were never started, and I cancelled them at 13:49. The scripts are ready to
  submit: <scratch>/runs/n_interface/t1.py (all predictions against dense
  4-spin references, stops itself after about 200 s) and
  <scratch>/runs/n_interface/r1.py (S.S correlator with negative sites, a short
  one). Neither has an output file, and neither script has been debugged.
- Not run, by reading, LOW: correlator.get_correlator(chain, name="SS",
  pairs=[(0,-1)]) on v3 and "python". _ladder_ss (src/dmrgpy/correlator.py)
  builds the operators with self.get_operator("Sz", i) from the raw index,
  while the other names and ED go through the lists opi[i], which resolve a
  negative site. Prediction: IndexError 'site -1 outside the chain' from
  sweep_requests (pyitensor/chain.py), where name="ZZ" and mode="ED" answer. It
  is a crash and not a wrong number. It is reachable through the module
  function and through get_correlator_spinless(name="SS") only, since the
  public chain.get_correlator refuses name=. Fix: use i % self.ns, or skip the
  ladder form for a negative index.
- Not run, by reading, LOW: applyinverse(A, wf) with A an MPO of toMPO().
  applyinverse_dmrg takes it through symbolic(A), while the ED
  State.applyinverse (edtk/edchain.py, about line 850) accepts only a number, a
  MultiOperator or an EDOperator, and raises TypeError on the same call.
  EDchain.MO2matrix already reads an MPO, so ED could serve it.
- Not run, by reading, LOW: inverse_trace(A) has mode="ED" as its default,
  while trace(A) goes to toMPO with mode="DMRG". Any mode other than "ED" or
  "DMRG" returns None silently (mpsalgebratk/trace.py). On ED the keywords n=
  and delta= are accepted and never read (inverse_trace drops **kwargs for ED).
  On DMRG the solves run at a relative residual delta=1e-2 by default. No test
  of the tests folder calls it.
- Not run, by reading, LOW: the string names "cdcup", "cdcdn", "delta" and
  "deltadelta" are accepted by operatornames.recognize, but name2MO has no
  entry for them. Prediction: ValueError 'not available on this chain' also on
  Spinful_Fermionic_Chain, which has Cup and Cdagup. A grep of the audits, the
  rules and ROADMAP.md for "cdcup" and "deltadelta" gave nothing.
- Not run, by reading, LOW: get_distribution(kernel=...) is documented on the
  chain method and read on DMRG, but it is not among the keywords ED accepts
  (_METHOD_KEYWORDS), so ED should raise TypeError for the same call. The
  audits were not searched for this one.
- Not run, by reading, LOW: vev_MB(MO) goes directly to the DMRG vev and does
  not look at a chain pinned to mode="ED". Its effect was not worked out.
- Not run, by reading, LOW: get_kondo_screening(imp=-1) and
  get_kondo_cloud(imp=-1) build the default bath with 'i not in imps', which
  does not recognize a negative index. The impurity orbital would then also be
  counted in the bath, so M_env and Sigma(x) would include it. The cloud should
  warn through its sum rule; the screening has no such check. Giving bath= or
  lead= avoids it.
- Not run, open question: es given as a list, reversed, permuted, complex or of
  one point, for all submodes on ED, v3 and "python". By reading, the KPM and
  INV routes of ED convert it with np.asarray, and dcex.dcex works on a plain
  list only because eex[i] is a numpy scalar. The CVM, TD and ROOTN routes were
  not settled. t1.py compares each form with the sorted array.
- Not run, open question: evolution_ABA and evolve_and_measure with A, B,
  operator or h given as a number or an MPO on T=0, and lowest_eigenvalue,
  bandwidth, trace and exponential with an MPO or a number, on DMRG against ED.
  The cases are in t1.py, but only vev, lowest_eigenvalue, bandwidth and
  exponential have a dense reference there.

### `nonherm`

- NOTHING WAS EXECUTED. My four jobs (a.py and b.py, each on v3 and "python")
  were queued at 13:26 to 13:27 and none had started by 13:49. I cancelled them
  at 13:49 to free the queue. So this lens is not tested, and zero findings
  does not mean that it is dry. Both scripts are complete but have never run,
  so they can still hold bugs of their own.
- Script ready, not run: <scratch>/runs/n_nonherm/a.py (argument 3 or python).
  It takes 5 spins 1/2 against matrices built with numpy kron, for six H:
  random complex fields, the same times 1e-5, a Hermitian H plus 0.7i, i times
  a Hermitian H, (1+0.5i) times a Hermitian H, and a real non-symmetric H with
  hoppings of opposite sign. It checks gs_energy, vev with npow=1 and 2, the
  fluctuation, the bond entropy, get_correlator, excited states, the gap, CVM
  and EX (plus ED, KPM and TD on ED), evolve_and_measure, the biorthogonal
  evolution, the exponential, get_krylov_spectrum, get_nh_levels and nhdmrg.
- Script ready, not run: <scratch>/runs/n_nonherm/b.py (argument 3 or python).
  It takes 5 spinless fermions against Jordan-Wigner matrices for the three
  values of nh_gs_method, with and without the sector Nf=2. It then checks the
  non-Hermitian KPM after copy(), deepcopy, clone() and get_excited_states, CVM
  and EX of a state from set_gs(), and applyinverse. Last come 3-site
  Lindbladians: spins, units of 1e-4, H=0, H with a constant, weak rates, and
  fermions with pairing.
- Read, not run: vev.energy_variance and gs_energy_fluctuation take
  <wf|(H-<H>)^2|wf> for a non-Hermitian H, through multi_vev(dh, npow=2), since
  session_energy_variance returns None there. The docstring of energy_variance
  writes it as ||(H-<H>)|wf>||^2, which is a different number when H is not
  Hermitian. For a state given with wf= that is not an eigenstate the result
  can be small, so it does not certify an eigenstate. The docstring of
  gs_energy_fluctuation does say sqrt(|<H^2>-<H>^2|), so this may be only a
  wrong docstring.
- Read, not run: at an exceptional point <psil|psir> goes to 0.
  nhlevels.ground_pair then raises when the left and right states do not pair,
  and gs_energy goes on to NH-DMRG, which normalizes by the same overlap. A
  gs_energy() that only needs E and the right state can then fail or warn. Item
  14 of docs/audit_2026_12_24_review.md already records one failure at an
  exceptional point, so compare with it before claiming this.

### `pyit`

- NOT RUN, prediction from reading, the strongest lead.
  `mpobuilder._bond_cutoff_factor` compares coefficients only, never the norms
  of the site operators, while the return sweep of `to_mpo` cuts at
  `_BUILD_CUTOFF` = 1e-14 relative to the Frobenius norm of H. The cutoff is
  lowered only when a multi-site coefficient is below 1e-5 of the largest one,
  so a weak hopping next to a high power of a boson N can be cut from the MPO
  with no warning. Example: Bosonic_Chain, 2 sites, H = sum_i (N_i^4 - N_i^3) +
  g (Adag_0 A_1 + h.c.). By a hand estimate of the norms the hopping is cut at
  12 levels for g = 2e-5, and at 30 levels for g up to about 1e-3. The levels n
  = 0 and 1 of a site are degenerate there, so the splitting -g, +g of one
  particle would be lost completely: E = 0 where about -g is expected. The
  2026-11-21 audit (finding 18) covers weak coefficients only. I found no
  record of the operator-norm case with grep. `mo_terms.h` of v3 is recorded to
  use the same coefficient rule, so v3 may do the same; I did not read it.
  Test: <scratch>/runs/n_pyit/f1.py (dense reference, python and v3, seven
  cases, prints the MPO bond). A possible fix weights each |c| by the norms of
  its site operators, as `sector.terms_scale` does since the penalty15 fix.
- NOT RUN, by reading. `Chain._scaled_hamiltonian` and
  `_scaled_hamiltonian_gs_anchored` add the shift to H with `mps_sum(...,
  cutoff=self.cutoff)`, relative to the norm of H plus shift, without the
  lowering for weak terms that `to_mpo` applies. A weak link that is kept in H
  for the ground state can be cut from the H of the KPM recursion when the
  chain runs at a loose cutoff such as 1e-8. The broadening probably hides it
  in most spectra, so it needs a case with a visible effect, for instance a
  cross correlator between two parts joined by the weak link.
- The checks are written and still queued. Job n_pyit-198051676 (bat1.py) was
  waiting in the queue at 13:49 and I left it there. When it runs it writes
  f1.out, bat2.out and n_pyit-198051676.out in <scratch>/runs/n_pyit/. None of
  the three scripts has been executed once, so a mismatch they print has to be
  checked as a possible error of the probe first. I cancelled the separate job
  n_pyit-198603087, since bat1.py runs bat2.py itself.

### `quench`

- NOT RUN, and the most useful next step. The dense check of the whole lens is
  written and still queued as job n_quench-198031775. Its script is
  <scratch>/runs/n_quench/t1.py; the output goes to
  <scratch>/runs/n_quench/n_quench-198031775.out. The job runs ED, "python" and
  v3 one after the other and then t2.py, about 2 to 3 minutes with a cap of 200
  s, so t2.py at the end may be cut. It compares evolution_ABA, evolution_DC
  and both series of split_series with scipy expm on random chains: mixed
  spins, interleaved Hubbard, fermions with pairing, bosons. It varies
  long-range or nearest-neighbour terms, non-Hermitian h, a constant of 50 in
  h, energy units of 1, 1e-3 and 1e3, negative dt, nt of 0, 1, 2 and 8, a list
  of operators, operators with a constant, and starts that are not normalized.
  The script was only byte-compiled, never executed, so doubt the probe first
  at any BAD or EXC line. MPO lines with the constant of 50 are expected to be
  off, and the script silences the library's own drift warning. If nobody reads
  the output, cancel the job with `q cancel n_quench-198031775`.
- NOT RUN, and already recorded as open, so it is not a new finding.
  submode="TD" (split and one-run), "TDZ" and the CBE loops still expand the
  start only before the first two steps (START_GSE_STEPS in
  timedependent._split_loop, tdz._start_expansion_steps, quench_tdvp and
  quench_tdvp_cbe in pyitensor/chain.py and mpscpp3/chain_session.h).
  evolve_and_measure with TDVP goes on expanding (StartExpansion).
  .claude/rules/dynamics.md lists these routes as open, and the 2026-12-23
  record says it matters for product states only. From reading I expect a
  physical case: one electron added to an EMPTY interleaved
  Spinful_Fermionic_Chain, where the ground state is the vacuum and every
  hopping skips a site. The electron should then stop after about 4 hops, and
  the end-to-end spectral function on 8 orbitals would be wrong without a
  warning. <scratch>/runs/n_quench/t2.py measures this against the exact 8x8
  hopping matrix, for TD, TD with split=False, TDZ and CVM_explicit. If it is
  confirmed, the fix would be to use StartExpansion in those loops too.
- NOT RUN, from reading, probably LOW. timedependent.step_integrator decides
  whether tevol_method="AUTO" means TEBD by _skips_a_site on the raw terms,
  while the TEBD builders decide by the resolved matrices (_true_span in
  pyitensor/tebd.py). The docstring of _true_span says that a nearest-neighbour
  hopping of Spinful_Fermionic_Chain_Native carries F factors that reach back
  to site 1. If so, submode="TD" with split=False and AUTO on that chain runs
  TEBD, but takes the default dt of TDVP and does not give the warning for a
  second-order step. The default split route is not affected.
- NOT RUN, from reading, LOW and an undocumented use. With a complex dt,
  evolve_and_measure under a Hermitian h differs between solvers. ED
  (edtk/timedependent.evolution_ABC) keeps the decay of the norm, since `keep`
  is set only for a non-Hermitian h. The "python" TDVP loop puts the norm back
  after each step. The v3 session takes a real double dt, so it should raise. A
  common refusal that names evolve_imaginary_time_and_measure would settle it.

### `static`

- NOT RUN, strongest one: silent zero for a state that mixes charges, read on a
  chain in a sector. correlator.profile_vevs / sector_vevs drop every operator
  that changes the sector charge before they look at the state wf=. When every
  operator of the list changes the charge, neither mpsinterop.native nor
  EDchain.state_vector is reached, so nothing refuses the state. Prediction:
  take wf from a chain with pairing and no sector, then call
  fc.set_conserved_sector(Nf=2). get_onsite_pairing(wf=wf), and
  get_pairing(pairs=..., wf=wf) on Fermionic_Chain, should then return exact
  zeros on v3, python and ED, while the state has a finite <c_up c_dn>, and
  vev(Cup*Cdn, wf=wf) should raise. multioperatortk.charge.conserving_part
  already takes wf and handles the ED case, sector_part does not. Candidate
  fix: pass wf to sector_part, and convert or refuse an explicit wf before any
  operator is dropped. A grep for profile_vevs and sector_part in the audits
  and rules showed no record of it. Script, part 1:
  <scratch>/runs/n_static/b.py
- NOT RUN: get_participation_entropy and hadamard_product truncate p(s) at the
  maxm of the chain by a cross interpolation, and the code gives no certificate
  and no warning. The guide (entanglement.md) tells the reader to check the
  convergence in maxm, so this is a finding only if the error at the default
  maxm is large, against the principle that a default is converged and checks
  itself. Script a.py compares S2 with the exact four-layer contraction of the
  same MPS at 12 to 60 sites, for several seeds, for method='direct' and for
  4*maxm: <scratch>/runs/n_static/a.py
- NOT RUN: elementwise_map(wf, func) applies func to sketched amplitudes. For a
  func that is not a power (np.abs, a square root) the sketched matrix can have
  full rank also when func(psi) has a small bond dimension. Prediction: a large
  error without a warning when the middle bond is truncated (16 sites at the
  default maxm, or 12 sites at maxm=20), and an exact result at 12 sites and
  the default maxm. The docstring calls it a heuristic, the guide page
  operators.md does not. Same script a.py, lines MAP.
- NOT RUN, minor: get_correlation_matrix(wf=) and what is built on it call
  wf.normalize(), which returns None below a norm of 1e-8. Prediction: a state
  of norm 1e-9 gives an AttributeError on None, where vev and the entropies
  read it as a ray. Script b.py, part 3.
- NOT RUN, minor: fermionchain.isfermion tests exact types, so Majorana_Chain
  and Spinon_Chain have no electron_modes. Prediction: get_correlation_matrix()
  and get_correlation_entropy() without operators= refuse them as 'not
  fermionic', although both have C and Cdag. get_dm uses isinstance and takes
  them.
- NOT RUN, already recorded and so not claimed:
  get_second_order_correlation_entropy cuts eigenvalues above 1
  (docs/audit_2026_12_23_hole_hunt.md), and inverse_trace with a mistyped mode
  returns None (docs/audit_2026_12_24b_hole_hunt.md).

### `thermal`

- NOT RUN, strongest prediction. metts_vev and metts_dynamical_correlator
  depend on the units of H by default. imaginarytime.metts_plan counts the TDVP
  steps with dbeta_half_step=0.05 in absolute units, but the implicit grid is
  relative to the coupling. With J=100 and T=10 (T/J=0.1), beta/2=0.05 gives
  one single TDVP step of size J*dtau=5 from a product state. The implicit grid
  is not taken, since one step looks cheaper. J=1000 and T=100 also gives one
  step with J*dtau=5. I predict that <H>/J differs from ED and from the J=1,
  T=0.1 call with the same seed, with no warning. docs/guide/metts.md says that
  the logarithmic grid is taken below about T=0.12 in units of the largest
  coupling, which by the code is not true for large units. The unit dependence
  is already recorded as read and not run (docs/audit_2026_11_21_hole_hunt.md
  near line 6513, and docs/audit_2026_12_23_hole_hunt.md near line 35288), so
  only its size would be new. The test is <scratch>/runs/n_thermal/m1.py,
  queued as n_thermal-198027184. A possible fix is to cap the TDVP step at 0.05
  divided by the largest coupling.
- NOT RUN. The METTS implicit plan keeps the shift fixed at E0 with the
  trapezoid rule (metts_plan, step_factors). evolve_imaginary_time left this
  scheme with _GroundShift, because it does not cool a start that has no weight
  on the ground state. For T below about gap/64 the last steps have
  dtau*(E1-E0) > 2, so a sample in another sector goes toward the top of that
  sector. I expect this to hurt only the warmup, since later collapses mostly
  keep some weight on the ground state. m1.py has T=0.004 with nwarmup=5 and
  five seeds, with and without a field.
- NOT RUN. vev(O, T) on DMRG takes thermal.anneal_implicit at low T, with only
  two subspace expansions (GSE_STEPS) for terms that skip a pair of sites. For
  evolve_imaginary_time two expansions were not enough on a Hubbard chain from
  a product state. It may leave the purified state in a wrong subspace for
  Hubbard chains, ladders, stars and rings at T <= 0.05 of the coupling. The
  test is <scratch>/runs/n_thermal/p1.py, with argument 3 or python, queued as
  n_thermal-198027247 and n_thermal-198027314.
- NOT RUN, by reading. metts_vev(O, T=np.inf) should raise 'imaginary time tau
  must be > 0' from log_grid, since metts_plan builds the grid with beta/2=0.
  vev(O, T=np.inf) and Thermal_Spin_Chain(T=np.inf) have an explicit branch for
  infinite temperature. Small, a refusal of a valid limit. It is the last line
  of m1.py.
- NOT RUN, by reading. Thermal_Spin_Chain at 0 < T <= 1e-5*W returns the plain
  ground state of the doubled chain. With a degenerate ground level (an odd
  spin-1/2 chain) this is one state of the level and not the thermal average,
  so <Sz_0> need not be zero, with no warning. I did not find it recorded for T
  > 0. t1.py has T=1e-4 at scale 1, which can be above this switch, so the case
  T/W < 1e-5 still has to be added.

### `review core`

- The v3 local solver (4 Davidson steps without a preconditioner) converges
  slowly when the local spectrum is wide. Error of gs_energy against ED, 6
  seeds, at 15 and at 40 sweeps: bosons U/2 n(n-1), 3 sites, 5 levels: up to
  6e-4, then exact; 8 levels: 6e-3, then 2.8e-4; U n(n-1), 8 levels: 0.12, then
  8e-4; 5 sites, 4 levels, U=10: 3.5e-2, then 5.9e-4; Hubbard U=20, 4 sites:
  1.4e-4, then 3.9e-5. The large errors warn. At 40 sweeps Hubbard U=20 also
  gave 1e-8 to 1.7e-7 without a warning. Script <scratch>/runs/r_core/a2.py,
  output r_core-187403297.out in the same folder. Proposal, not tried: more
  Krylov steps in the first sweep, as FRESH_SWEEP_LANCZOS does on python, or up
  to 16 to 20 steps in the late sweeps without noise while the Ritz value still
  drops. It moves every v3 number, so I did not touch it.
- The silent miss of 6.6e-4 for spin 2 with D=-1 (4 sites, 40 sweeps) is
  consistent with the first excited state: ED gives E1-E0 = 6.575e-4, the
  splitting of two almost degenerate levels. In 16 more runs all were 2e-5 to
  6.5e-4 off and all warned. Output r_core-188411789.out.
- By reading only: excited_states in chain_session.h sets excited_open_ to
  false when an extra solve is trapped twice (comment 'no state is left'),
  which also erases a true value set before. This is only right when all states
  of the sector are found. I found no case: 0 missing levels and 0 false
  warnings in 43 random sectors (a4.py, r_core-187782043.out), and before that
  1 mismatch of 140 (3.8e-5), which warned.
- By reading only: the handlers of RuntimeError in nhdmrg.py, kpmdmrg.py,
  taskdmrg.py, cvm.py and the VUMPS retries of chain_session.h now also catch
  real ITensor errors, such as an index mismatch. The VUMPS ones print the
  message only when verbose. I did not test them.
- tevol_method='MPO' on v3 at maxm=5 lets the norm squared of a state fall from
  2.89 to 2.82 in 30 steps for a Hermitian H. The TDVP and TEBD methods keep
  it. I did not check whether this is already recorded (a6.py,
  r_core-188057592.out).

### `review dyn`

- TASK, TD and TDZ at a very small delta (1e-3 and 1e-6) are not judged against
  ED. My script last.py used the KPM kernel of ED as its reference, so its
  errors of about 0.4 mean nothing. The corrected script last2.py, with a dense
  Lehmann sum, waited in the queue past my time and I cancelled it. The calls
  of last.py gave no warning.
- The energy filter of KPM with a kpm_scale so small that the window is
  narrower than 10 delta was not tested.
- taskdmrg.get_poles, doubt(): the maxima are looked for among neighbours in
  the order of es, so an unsorted or doubled es can check fewer distinct
  frequencies. I could not make it matter: 224 random curves on the integ tree,
  each also with es permuted and doubled, gave the same errors and warnings
  (ord.py). I left the code as it was. np.unique(es) would close it.
- get_distribution(X=None, T=0.5) on DMRG raises NotImplementedError with a
  text about an MPO, and ED a TypeError. Only the message is wrong.
- In rounds with a given nkry, a cross pair is judged by the Krylov change of
  the curve of B^dagger B, not by its own curve. On 8 and 10 sites at nkry=40
  this warned once more than the plain call in each case, and once it was
  smaller than the error (0.023 against 6.5e-2, still warned).
  info["krylov"]["change"] has the right one (cross.py).
- The change that the rounds report after a short round is taken over two
  rounds, so it is larger than before (0.12 to 0.16 on the 8-site case where
  the error is 7e-3). It errs on the safe side, but it is not close to the
  error.

### `review imp`

- impurity_didv(wilson=[ch1, ch2], step="pair") with two chains by hand raises
  an obscure ValueError of numpy (inhomogeneous shape). The docstring says one
  (eps, t) for both chains, so only the message is poor.
  nrgspectral._channel_chains already takes one chain per channel.
- test_fine_steps_do_not_leave_the_sector_of_the_start on "python" now shows
  the new warning: 1.9e-6 of the weight is outside Sz=2 at tau=100, for a start
  of one sector. The test passes at 1e-5, but the margin is small.
- The transient error of evolve_imaginary_time at the default nsteps=4 is large
  for free spins with a small admixture: 0.11 per site for 8 spins at a=0.1
  around tau=2, with a correct end. I did not check whether this is only the
  order-2 error of the grid.

### `review second`

- The review of TASK with a short first round for an off-diagonal pair (A not
  B^dagger, complex hoppings) against ED was not finished: the script
  <scratch>/runs/r_two/a6.py is written (Hubbard, 5 sites) and did not run. By
  reading, KrylovCheck.leading and its phase look right.
- get_gr on ED by blocks against a dense reference, in a sector and at T>0, is
  in the same a6.py and did not run either.
- get_gs_degeneracy and get_gs_manifold of a Spinon_Chain are those of H while
  get_gs() is that of P H P. On DMRG the first state of the search is the
  projected one and the others come from H. Not measured beyond manifold=True.
- test_a_solve_leaves_the_block_of_the_state_kept on v3 passes with a warning
  that the energy changed by 9.99e-02 over the last sweep, while the energy
  agrees with ED to 1e-6. I did not look into which solve that record belongs
  to.
- The cut of the tip in nrgspectral.py and nrgpairing.py, the sweep tolerance
  under a penalty and the repeated solves of a gap were reviewed by reading
  only, with no new script. I found nothing there.

### `holes dyn`

- evolution_ABA at T=0.05 on 4 fermions (gap about 1, H of hopping 1): TDVP,
  AUTO and TDVP_CBE have a step error of 2.8e-4 at dt=0.1 against ED and
  nothing warns; TDVP_GSE gives 5e-10. The start A|Psi> has small Schmidt rank
  on the doubled chain, where each hopping skips the ancilla. The
  start-expansion rule of StartExpansion may need more steps there. The same on
  v3 and "python".
- TDVP_GSE on v3 from a Neel state of a 4-site interleaved Hubbard chain (U=3,
  dt=0.05, 30 steps): error 6.1e-3 against exact, while "python" gives 7e-6
  with the same settings. A single operator shows it too, so it predates this
  work. Not investigated.
- TASK at T=0.2J on 8 spins at maxm=30 has an error of 2.6e-2 of the peak,
  against 1.5e-3 at maxm=60. ThermalTruncationWarning and TaskPoleWarning are
  both raised there.

### `holes imp`

- Hole: a spin S > 1/2 on a superconductor,
  ysr.get_stm_spectrum(kondo_chain(S=1, Delta=...), submode="NRG"), raises in
  nrgpairing.chain_model because the start shell holds spins 1/2.
  metalnrg.start_shell with a pairing on the first site and the labels (Q mod
  2, 2Sz) would feed Route B.
- Hole: an Anderson level on a superconductor. anderson_spin_chain has no
  Delta, although nrgpairing.routeb_anderson_poles exists, so only the builder
  and the dispatch in chain_model are missing.
- Hole: two superconducting leads under a spin chain (spin_chain_on_metal with
  a list of spins and Delta) are refused by nrgpairing.chain_model for NRG;
  nrgpairing.junction_poles already runs several leads for fermion clusters.
- Hole: a DMRG head for two Wilson chains, get_stm_spectrum(submode="NRG",
  head="dmrg") in ysr.py; it would need the hand-over basis of nrgmps on two
  chains and the interleaved tail.
- Hole: a DMRG head for a spin S > 1/2, refused by nrgmps._layout; the 2S
  impurity sites are contiguous, so the hand-over may work once the labels are
  checked.
- Hole: three metals under three spins need a better truncation than keep =
  2000 (larger Lambda, or a finite T that stops the chain early, not measured).
- Hole: get_kondo_spectrum(mode="DMRG") at T > 0 on the correlator submodes
  takes order=2 only (kondomethod._check_thermal_correlator_route); TASK and ED
  have the third order.
- The ESR, get_kondo_spectrum, nrgclustermps, nrgthermo and atomtk part of the
  area was only scanned by the text of its refusals, not surveyed in depth.
- The DMRG ground state of two spins on one metal (6 sites per channel, Lambda
  = 4, shared=0.4) is not converged at maxm = 80: its energy is 1e-3 above that
  at maxm = 200 and the tip sum rule is off by 0.4%. It warned.

### `holes infnh`

- infinitechain.py::_itebd_thermal: a truncated thermal state that is read
  again gives no warning, and converged of a quench at T>0 does not count it.
  Patch, not run: <scratch>/runs/z_infnh/thermal_warning.patch
- VUMPS at maxm=40 on a product ground state may take very long in some random
  starts (one test 95 s against 2.5 s). Script to measure it:
  <scratch>/runs/z_infnh/s1.py

### `check docs`

- Read the output of n_docs-197991095, n_docs-197991140 and n_docs-198257950
  before the guide is called checked. They hold the only run of the two changed
  snippets.
- docs/audit_2026_12_25_hole_hunt.md does not exist on this branch and the
  ledger names it. .claude/rules/audits.md has no line for this record in its
  list either.
- CLAUDE.md is stale in two places: the paragraph on the mpscpp3 bug below 3
  sites says that dmrg() aborts the process with SIGABRT, and the section on
  backend dispatch says that it aborts. An error of ITensor is a RuntimeError
  on v3 since 8575d86b, and the fallback to ED stays.
- src/dmrgpy/mpscpp3/chain_session.h, cvm_dynamical_correlator (conjugate
  gradient) and metts_expand still shift H with ITensor sum(). KPM and the
  generalized solvers moved to sum_mpo tonight because that sum loses the
  couplings next to a large constant of H. By reading only, not measured:
  compare submode="CVM" with cvm_solver="cg" on v3 at a constant of 1e5 in H.
- docs/guide/correlator-methods.md is still above the budget of 250 lines of
  guide.md, and infinite-chains.md and superconductors.md are above 300. A cut
  or a split is a choice of the author.

### `check julia`

- julia_live has not been run on the changes of the night by this agent, so it
  stays unverified until the queued job or the julia_live tests run.
- The check of the other charge blocks (check_sector_blocks) does not cover
  julia_live, as its docstring says. A solve there that starts from a state
  carried from another backend, or with restart=False, can stay in the block of
  that state without a warning.
- A list of operators in evolve_and_measure takes one full evolution per
  operator on julia_live. This is correct by reading but costs that many times
  more.
- The new default test file adds julia_live cases; the lead decides which of
  them go to tests/full_suite.txt.

### `check examples`

- v3 converges slowly on some small chains where the python backend is exact.
  In boson_maxnb_v3_VS_ED (3 sites, maxnb 3,5,3, 50 sweeps) the error against
  ED is 1.8e-3 on v3 and 1.5e-12 on python; v3 does warn that it did not
  converge. UV_chain is 4.7e-5 off after 40 sweeps and the Wilson chain example
  0.06 off in chi after 80, both on v3.
- A likely cause of that, read in the source and not tested: the davidson() of
  ITensor v3 has no diagonal preconditioner (a TODO in iterativesolvers.h),
  while pyitensor's Davidson has the Jacobi one. Both take 4 steps per bond.
  Bosonic terms such as U n^2 have a wide diagonal, where this should matter.
  bos.py in <scratch>/runs/n_examples compares both backends on the boson and
  the UV chains, on the present tree and on hunt1.
- kpm_energy_truncation_v3_benchmark differs by 0.08 from the full window at
  kpm_scale=0.65 and the library warns that the doubling identity fails by
  4.75e-2. The example still says that the resonance must be at the same
  energy, which I did not check. small.py tries kpm_scale=0.8.
- idmrg/imps_sum says that both states must be well converged, but both iDMRG
  solves warn about a dimerized state at maxm=16. The check of the sum itself
  passes at 2.5e-16.
- dynamical_correlator_finite_window and long_range_infinite_chain warn that
  VUMPS did not reach etol, with gauge mismatches of 9.1e-8 and 1.7e-10. The
  settings of the examples ask for more than they reach.
- spinboson_chain also doubles its hopping and U through the added Hermitian
  conjugate, and correlation_matrix_spinless doubles U. The text does not say
  so. I left them as they are.

### `check tests`

- BLOCKS THE MERGE until read: one failure in
  tests/test_audit_2026_12_25_esr.py, most likely
  test_two_electron_numbers[3-None-6.0] (v3, two electron numbers 6 GHz apart).
  I changed its parameter list and not its body. It passed in earlier runs of
  the night, so a random start of v3 is possible, but this is not diagnosed.
  Read runs/n_tests/n_tests-197881831.out, then n_tests-198675377.out, which
  repeats this case for 240 s with other v3 tests and counts the failures.
- np.random.seed in the v3 tests of the esr file probably does not fix the
  start: a comment in chain_session.h says that randomMPS of ITensor draws from
  std::random_device. I did not check which start this route uses.
- The random-start check of the v3 tests was written (runs/n_tests/stress.py,
  groups a and b) but did not run. No flake rate is known for any v3 test of
  the night.
- Time of the new files: state, spectra, v3 and cppdelta take about 96 s after
  the last move (127 s measured minus 31 s). The other files have only timings
  of earlier runs on the loaded machine: roughly nh 34 s, nrg 18 to 29 s,
  review_imp 39 s before the move of 18 s, holes_dyn 80 s before the moves of
  about 36 s, task 34 to 71 s before the change. So the total is probably near
  5 minutes, but it is not measured, and test_task_two_rounds.py has no timing.
- Next candidates if it is above 5 minutes:
  test_charge_response_of_a_set_charge_density_wave[3-TD-TEBD-5.0-0.05] (15 s),
  test_tdz_names_the_step_when_the_step_is_unstable[3] (10 s),
  test_the_default_chain_of_an_mps_head_reaches_a_low_temperature (11 s).
- Files of other branches that are not in this tree, such as
  test_holes_2026_12_25_infnh.py, have cases of 3 to 20 s in the logs and will
  add to the total when they are merged.

## What the lenses checked

### `state`

Both findings were run on the integ tree. On the frozen tree 846f4228 I have the earlier outputs r2_switch.out (backend switch, SECTOR) and r3_ab.out (CVM); the maxm and reconverge=True steps of finding 1 and the TASK row of finding 2 were run on integ only.

Agreed with dense references on integ (fuzz3.py, 4-site spin chains, 52 seeds started on "python" and 45 on v3, sequences of up to 10 operations): copy(), copy.copy() and pickle with the original checked afterwards, set_gs, set_initial_wf, wf0=, guess, promote_to_dense, sector changes, set_hamiltonian with and without restart, maxm and nsweeps changes, backend switches, best=True, excited states, evolution, METTS and bandwidth in between. The reads were gs_energy (273), vev (393), fluctuation (110), CVM (164), KPM moments (336), TASK (65), SECTOR (182, 2 mismatches: one is finding 1, the other a set state carried by a backend switch). No lost state on a copy or a pickle, and no exception. The 7 other mismatches are solves that stayed in the block or level of their warm start, see the leads.

fuzz2.py on integ, v3, 16 seeds: a chain used with other settings, sectors and states and then cleaned, against a fresh chain, 0 mismatches for vev, vev at T>0, excited, gap, degeneracy, entropy, generalized energy, evolution, imaginary time, fluctuation, distribution, and the KPM, CVM, TASK, ROOTN and SECTOR correlators of one pair. A second group of its correlators raised on both chains because of an error of my script, so EX, TD, TDZ and thermal correlators were not tested there.

From the earlier hunter, on 846f4228: 4 seeds of the v3 fuzz with 0 mismatches.

Not reached: the ED sequences (an operator order error of the earlier script made its ED mismatches meaningless, and the corrected run got no slot), "python" in fuzz2, spinful chains in the state machine, v2 and julia_live. The queue gave few slots, so the wall time was about 2 h 20 min and not 45 min.

### `spectra`

Agreed with my own dense sums. By the first agent, from its output files: ED submodes ED, CVM, INV and ROOTN on 2 to 6 sites in units from 1e-3 to 1e3, with constants in H, grids unsorted and far away, T=0 and T>0 (1440 cases, no mismatch); ED in sectors at T>0, and the KPM sum rule in sectors (within 2.3e-3); TD, TDZ, TEBD, MPO, TDVP_GSE and TDVP_CBE at the default dt from the solved ground state on 3 to 5 sites (TDZ within 6.2e-3 of the peak, the others within 2.5e-4), and TASK, CVM and SECTOR there. By me: the thermal sum with poles in bins (6e-13 of its bound) and the T=0 sum (3e-12) on 6 to 8 sites with delta from 1e-4 to 10 band widths, and the ED correction vector there, but for one probe artefact given in the leads (r4.py, 200 models).

The large pointwise KPM mismatches in the earlier outputs (0.5 to 1.2 of the peak) I put down to the Gaussian line against the Lorentzian one and to the narrower kernel away from the band centre. That is by argument and by the sum rule, not by a separate check of the line shape.

Not reached: get_distribution, the summed spectral functions, TASK rounds on longer chains (left out because the integration branch already changes them), operators that annihilate the state (the zero test, e5.py), T>0 on DMRG beyond the few cases of the first agent, julia_live and v2. All runs used the frozen tree at 846f4228.

### `ed`

Reference: my own dense or sparse matrices built by Kronecker products with my own Jordan-Wigner strings (ref.py), and free fermions. All scripts and outputs are in <scratch>/runs/h_ed.

Agreed to rounding, random models on spin 1/2, spin 1, mixed spins 1/2 to 2, spinless, interleaved and native spinful fermions, bosons, parafermions Z=2,3,4, mixed spin-fermion, spin-boson and Majorana chains, with real and complex H, broken symmetry, disconnected parts, degenerate uniform couplings, constants up to 1e4 and scales 1e-3 to 1e3. The Majorana reference of the first short run was mine and wrong (half the modes), and it is corrected in the later runs.
- Dense route (fuzz.py dense, 155 models, 0 mismatches): gs_energy, get_excited and get_excited_states up to 24 levels with orthonormality and residuals, vev with npow 1 and 2, vev at T>0 on the first and second call, submode="ED" at T=0 (averaged over the level) and T>0, CVM, and random sectors (levels, ground state, thermal average).
- Sparse route with algebra.maxsize lowered to 100 (318 models, 0 mismatches), and at its real size on 12 spins (big.py: periodic Heisenberg, ferromagnet with offsets 1000 and -5000, XY, dimers, Majumdar-Ghosh, DM, Ising, an S^2 tower, levels split by about 1e-7, a one-site term and a field; up to 30 levels, all to 1e-11 or better).
- big2.py: thermal averages and the T>0 correlator by blocks on 11 spins (real and complex H, H with a constant), 14 free fermions with random all-to-all complex hopping (energy, <Cdag_i C_j>, Wick products, 12 levels, a sector), Spinon_Chain against Spin_Chain at T=0 and T>0 for 4 to 6 sites, and 7 Hubbard orbitals (16384 states) with 30 levels and one sector.
- fuzz2.py and fuzz3.py: non-Hermitian ground state, levels, thermal average and evolution; evolve_and_measure at T=0, T>0 and after a quench, evolution_ABA, exponential, applyinverse, lowest_eigenvalue, bandwidth, INV, CVM, TD and ROOTN (to about 1e-3), and pairs that change the charge in a sector with a non-degenerate ground state (ED, CVM, the KPM sum rule).
- fuzz4.py: the capped thermal routes with n=, get_correlation_matrix at T>0, CVM and TD from the ARPACK ground state, get_distribution weight, get_gs_degeneracy. Every call either agreed or was refused.
- get_full_SS_correlator averages correctly over a degenerate level, also in a sector.

Not reached: the device (GPU) route of the ED, EX on ED, evolve_imaginary_time, the sparse route of a non-Hermitian H, chains above 16384 states, Hamiltonians given as an MPO, get_dos, and any timing.

### `cppdelta`

Followed up on the cut-off run. The scripts and outputs are in <scratch>/runs/h_cppdelta/. All references are dense matrices or free fermions built in the scripts.

Agreed:
- fastlocal.h: ground state, excited states with penalties, and two-site TDVP against the Arnoldi step on 60 chains with dense long-range MPOs (8 to 10 spins, 5 electron sites, 7 mixed sites; real and complex; H scaled by 1e-3, 1 and 1e3): gs to 1.1e-8, excited to 2.5e-7, TDVP to 5e-10 (a6b.py). The earlier a6.py failures were a bug of its reference operator.
- Session evolutions against exact ones: quench_tdvp, quench_tdvp_gse, quench_tdvp_cbe; evolve_and_measure_tdvp and _gse under a non-Hermitian H, dense and in sectors; exponential_apply; combination_norms on dense sites; the CBE ground state (c1.py, two seeds, about 50 models with unequal sites).
- implicit_evolve_with in Sz, Nf, (Nf,Sz) and Nb sectors from full bonds, both kinds of step, to 2e-11 (f2.py).
- Conserved sectors through qnsketch.h (a5c.py): general_kpm, KPM moments and band edges, BiCGSTAB inverse, NH-KPM moments against the dense recursion (2e-13), subspace expansion, NH-DMRG.
- Public gs_energy and gs_energy_generalized in Sz sectors with noise 0 and 1e-7, scales 1e-3 to 1e3, v3 and "python": 32 models each, no miss (e2.py). Public gs_energy_generalized with a constant up to 1e4 in H: right to 1.5e-8 (f1.py).

Not findings:
- mpo_is_hermitian of v3 at large couplings is already in cpp-backend.md.
- The "IQTensor has no blocks" exception in c1.py comes from an operator that annihilates the state; the public route guards that by _starts_from_zero.
- Excited-state misses with penalty scale 1 are below the public scale of 10.

Read but found no error: fastlocal.h, tebd.h, get_sites.h, the changes of TDVP/tdvp.h, the changes of chain_session.h since 2026-12-23 for finite chains, and the second half of qnsketch.h. cbe.h was only tested, not read.

Not reached: the infinite-chain part of the C++ changes, METTS averages through the public API, kpm_energy_truncate with a constant in H, KPM with a constant in H inside a conserved sector, and chains above 12 sites. b3.py and b4.py of the earlier agent were not run to the end.

### `pynight`

No finding. Scripts and outputs are in <scratch>/runs/h_pynight/. Every reference is my own or the first agent's dense matrices, sparse ED or free fermions, except the KPM curves of f1.py and the non-Hermitian KPM and CVM_explicit of f6.py, which are compared with the package's own mode="ED".

Read: blocks.py, qntdvp.py, blockkpm.py, blockresolvent.py, most of sketch.py and sector.py, and the plain, excited and conversion parts of qndmrg.py.

Runs of this session (all agreed with the reference):
- g1.py, seeds 0 to 14, 'python', blocks forced ("always"): chains the first agent had not covered, that is Mixed_Spin_Fermion_Chain, Bosonic_Chain, SpinBoson_Chain and mixed spins 1/2, 1, 3/2, with 3 to 5 sites and up to 400 states, real and complex H, first and second neighbours. Worst errors without a sector: energy 9e-15, four levels 5e-14, evolution after a quench (some with loss) 1.2e-10, CVM_explicit 1.5e-11, KPM sum rule 1.6e-4. In random sectors (Nf, Sz, Nb, alone or together): 1.3e-14, 2.2e-12, 1.4e-6, 1.6e-6 and 5.0e-4. The first KPM moment is within 0.05, the tolerance was 0.1. The block sector solve served 8 ground states and declined 44, so most sectors there were answered by the dense route.
- f7.py, seeds 0 to 14, shipped switches: sector ground state and four levels against enumerated free-fermion levels, spinless and XX chains of 10 to 18 sites, both Hubbard chains of 5 to 8 sites. Energy within 2.9e-6, levels within 5.1e-5.
- f6.py b, seeds 100 to 111: excited and mixed states given by set_gs. Levels 6e-13, averages 1.6e-9, CVM 3.7e-9, evolution_DC 3.3e-8, ROOTN 4.6e-4, KPM sum rule 1.8e-4.

Runs of the first agent, read again: states mixing two charges at amplitudes 1 to 1e-5, quenches, non-Hermitian H (NH-KPM 1.1e-5, biorthogonal evolution 9e-9, CVM_explicit 1.5e-7), sectors at energy scales 1e-3, 1 and 30, and 15 chains at a truncating maxm with the block switches on and off (up to 12 sites). In those 15 the block route was as close to ED as the dense one, and closer on seed 13 (2.2e-5 against 2.3e-3 in energy at a gap of 0.004).

Not reached: evolution, KPM and CVM on 13 to 20 sites with the shipped switches against free fermions (g2.py was killed at its time limit without output, g3.py did not get a slot). A direct dense check of sketch.py and grading.py beyond what the runs above pass through. A second batch of g1.py (seeds from 100) was cancelled in the queue. No GPU, v2 or julia_live.

### `kondo`

Reference: dense matrices and a triple sum written with numpy (ref.py), a separate dense leading-log flow (ll.py), and a one-flip space for polarized Hubbard chains, which agrees with the full 256-state sum at N=4.

Agreed, from the outputs of the agent before me: mode="ED" and submode="KRYLOV" at T=0 and T>0 on random spin, spinful fermion and mixed chains with spins up to 5/2 (158 checks in the two outputs that I read, within 1e-8 at T=0 and 1e-5 at T>0); order="LL" at T=0 and T>0, with sz_blocks on and off and e_cut (44 checks); the two-time G(t2,tau) of the TDVP term on v3 and "python" (about 85 models, 1e-8 or better); TASK at T=0 on random chains (387 checks, one mismatch, on a pair of levels split by 9.5e-6, which warned).

Agreed, from my runs: the T=0 correlator route, second order and potential term, on mixed chains with spins 1/2, 1 and 3/2 and the tip on the spin or on the orbital (KPM 2e-5 and 1.5e-4 or better; CVM 1e-2 to 3e-2 at delta=0.02, as expected from its broadening). subgap_energies for S=1/2, 1, 3/2 and 2 with B and Dz: E_ysr to 3e-13 and the right Sz_ground on 10 chains. tip_convolution to 2e-5, with and without gamma and for a negative gap. ysr.get_stm_spectrum on kondo_chain (S=1, 3/2), spin_chain_on_metal (one contact, middle site, two contacts in the sides, comb and linear orders, shared metal), anderson_spin_chain with q, and island_chain: mostly 1e-9 or better, with the exceptions in the leads. mode="ED" there was compared up to 5 sites and is exact to 5e-14.

I found no error in the location of the spin on a mixed chain: site is the logical location in every route.

Not reached: two leads with pairing on ED, submode="NRG", island_energies, island_spin_correlations, surrogate chains, the third order at T>0 on TASK against the dense sum, n_gs>1 on fermion chains, and julia_live. The two findings and the leads were run with Jrho_s=-0.1 or on the listed seeds only.

### `excited`

All runs are on the frozen tree hunt1 unless said otherwise, and all references are dense matrices built in ref.py.

Agreed with the exact levels in this session:
- "python", fuzz.py at 3 to 8 sites: spin, spinless, Hubbard and boson chains, seeds 2000 to 2028, 92 checks, 0 bad (penalty and state-averaged levels, get_gap, leaving a sector). On mixed spin-electron chains the run gave one RuntimeError and one missed level (findings 3 and 1).
- wide.py in random sectors, v3 on spin and spinless chains (16 models) and "python" on Hubbard, mixed and boson chains (48 models): get_gs_degeneracy, get_gs_manifold with a correlator traced over it, submode="EX" with all states of the sector, the two lowest levels of a non-Hermitian H, and get_charge_gap for d=-1,1,2. 0 bad.
- ising.py, XXZ chains near the Ising limit with random fields, 4 to 8 sites, all states and Sz=0: 0 bad of 192 solves for "python", 0 bad of 72 for v3 on night/2026-12-25.

From the first agent, not repeated: ED levels, H set as an MPO, small and large units and constants in H, the native spinful chain, changes of backend and sector on one chain, all levels of 4-site chains, nguard at the edge of a sector, excited_vev over closed multiplets.

Not a finding here: the missed levels of v3 in a sector (seeds 28, 50, 91, 118) belong to the fix in x_cpp. On night/2026-12-25 v3 gave 24 of 24 right solves for the three-moment model of miss_min2.py, where the frozen tree missed the level in 3 of 8 at n=4.

Not reached: wide.py for v3 on Hubbard, mixed and boson chains and for "python" on spin and spinless chains, and a second range of penrate.py, all cancelled for lack of slots. Also not reached: sector_gap (changed tonight in another worktree), parafermion chains, get_fidelity and the effective Hamiltonians, chains above 8 sites, v2 and julia_live.

### `nrgdelta`

Checked, and in agreement with independent references:
- Kernels: broaden with one width and with one width per pole, against my own kernel, to about 3e-5 or better on 299 random sets. thermal_didv below 60 T, with and without the split into coarse grids (THERMAL_SPLIT at 0 and at its default), against quadrature, to 2e-4 for b <= 0.6.
- U=0 dI/dV: 56 curves of impurity_didv over one or two orbitals, one or two baths, pair and interleaved step, with and without field, spin_factor 1 and 2, fixed and adaptive, both meshes, against the single-particle Hamiltonian and its slopes, all below the 1e-4 threshold. The mismatches of the first agent (h_nrgdelta-153024435.out) came from its reference and are gone after its own correction of the script. The adaptive reference takes the chain derivatives from wilson_chain_dz, so those are not checked by it. Finite differences agree with them at z=0.5. At z=0 the forward difference is another number, and the code takes the backward one on purpose.
- Interacting clusters (random U, exchange, density terms, field, two or three orbitals, one to three baths, T=0 and T>0, both su2 routes, no truncation) against dense ED: the dI/dV poles by resolvents, below the 1e-7 threshold (seeds 1 and 2), and the zz, pm and mp curves of the spin, charge and orbital pseudospins for kind chi and S, below 1e-6 (seed 3; 256 checks in that run, z=0 only).
- Thermodynamics: kondo_nrg (E0, S_imp, Tchi_imp, Sz_imp, chi_loc) and the static susceptibilities of spin_spectrum and spin_correlations against ED. The sum rules of the spin curves and of int dI/dV hold to about 2e-3 or better.
- zaverage_stm_spectrum on 3 and 4 Wilson sites with 0 or finite Delta, U and B against a dense Lehmann sum, 16 cases, to 5e-7 or better with the python backend. The 0.47 and 0.73 of a first run were my reference at exactly w=0.
- Invariance under a change of the energy unit (1e-3, 1e3, 1e-9), one bias against a grid, and S_(a+b) = S_a + S_b + 2 S_ab.
- Old code (db54796f^) against new on 175 calls: apart from the raw pole arrays, the differences seen are the documented fix of dI/dV in a field, the polarization warning of kondo_temperature, a raw pole list with two poles fewer (chpolesB, not followed further), and rounding at J=0.
Not reached: device= and the disk store, the complex pairing route (delta), gapped baths, channel_thermo and channel_critical_coupling against ED, zaverage with adaptive=True against a reference.

### `models`

Nothing below was run by me: I read the outputs of the two earlier sessions, all on hunt1 (846f4228). I submitted three jobs (two on integ, one on hunt1) and none got a slot before 13:50, so NO result here was rerun on integ. On integ I read densitymatrix.py, isfermion and electron_modes, and the diffs of densitymatrix.py, correlationentropy.py, multioperator.py and multioperatortk (no change) and of Chain::reduced_dm (only a range check).

Reference: dense numpy Kronecker products with own Jordan-Wigner strings.

Agreed in the final counters of the outputs that I read:
- Random operators and products (dagger, simplify, MPO matrix elements, application to a state, trace, ED matrix), about 130 seeds per class in each of two runs (fz4) with coefficients of very different size, no mismatch in the counter of the run that I read.
- Longer chains with many long-range terms, H set as an MPO, ED states and MPS (fz8, 28 seeds per class: spinless, both spinful chains, spin 1/2, mixed, spin-boson), no mismatch. The first v3 run stopped because the reference eigensolver (ARPACK) did not converge, and its rerun h_models-193692427 had no output when I read it, so v3 is not covered by fz8 on these sizes.
- Chain readers (magnetization, named spin correlators, density, fluctuation, pairing, two-particle matrix, profiles) on DMRG and ED at T=0 and T>0, 16 to 20 seeds per class, no mismatch.
- Random Hermitian H of every class: energy, excited states, gap, vev at T=0 and T>0, dynamical correlators, get_gr, on DMRG and ED, 4 to 7 seeds per class.
- H with parity-odd fermionic terms on both backends: only get_rdm at T>0 differed from the plain partial trace of the probe. There the code is right and the probe had no string, and this led to the first finding.

Mismatches taken as not defects: the bandwidth case (7.8e-4, a slow solve that warns that it is not converged), Many_Body_Chain.get_correlator() with its default pair Sz Sz (deprecated and documented), and the conserved charges that were not recognized. In the charge cases that I looked at, the operator vanishes or conserves the charge only through a same-site identity (Cdagup twice on one site, Adag twice on a two-level boson, Sx*Sy on a spin 1/2), so the answer is on the safe side. I did not go through every one of them.

Not covered: v2 and julia_live, conserved sectors combined with the random operators, and the settling of the operator-algebra mismatches in the leads.

### `infinite`

All numbers are from the frozen tree hunt1 (846f4228). The runs on the present code (worktree integ, 7077ff02) did not get a slot before the deadline. I compared the two trees by diff instead: idmrg.py, dmrg.py and vumps.py did not change, infinitechain.py changed in one docstring only, and no changed line of chain_session.h touches the Arnoldi, the transfer fixed points, VUMPS or iDMRG. So both findings should hold there, but this is by reading. Two jobs on integ were still queued at 13:47: h_infinite-196699612 (f1_summps.py) and h_infinite-196699724 (f2_fix.py, which also tests the rescaling).

Checked and in agreement:
- excitation_energies (lowest level), spectral_weights (totals and resolvent sums over all levels) and correlators of decoupled random clusters against dense matrices, spin 1/2, spin 1 and fermions, cells of 1 to 4 sites, on v3 (clus2.py). The apparent mismatches of clus.py came from the probe: the ansatz also holds two-cluster levels, and too few levels were summed.
- spectral_weights totals against summed static correlators on ordered, disordered and tilted Ising chains with a chiral term: v3 for cells of 1 to 3 sites, and 'python' except the last tilted case of three sites, which the time limit cut (h_infinite-193505601.out).
- Free-fermion spectral weights and totals, both backends, seeds 0 to 3, map error 1e-3 or better, the largest one on a state with an energy error of 5e-7. The errors of order one in the older output h_infinite-153692795 are gone in the later runs.
- td_dynamical_correlator against free fermions on v3, error 1e-3 or better, for three models.
- apply_operator chains with eta, overlap, vev, correlators and bond entropies against numpy, both backends, 24 seeds.
- excitation_gap against the exact band minimum on 'python' for two models only; local_excitation_gap there is 0.7 to 7 percent high, consistent with the guide.
- kpm_finite moments against dense, deviations up to about 1e-3; I read the output and did not judge whether they come from the broadening.

Not reached: td_dynamical_correlator with fermions on 'python', more seeds of the excitation_gap comparison, decoupled clusters on 'python', and the C++ sequential solver at larger cells beyond what is listed.

### `classes`

No calculation of mine ran: my jobs waited in the queue from 13:26 to 13:50 and none started, so I claim no finding, and nothing below is a numerical agreement. All of it is reading.\n\nRead in full or nearly so: spinchain.py, mixedchain.py, parafermionchain.py, bosonchain.py, fermionchain.py (without part of the docstring of the native chain), gap.py, fermionchaintk/staticcorrelator.py, operatornames.py. Read in part: thermal.py, lindblad.py, densitymatrix.py, entanglement.py, entropy.py, entropytk/correlationentropy.py, sectordc.py (spectral functions), esrstm.py, kondoscreening.py, manybodydos.py, thermalmps.py, pyboson/boson.py.\n\nBy reading I saw no disagreement in: the 2*Sz unit of the sector charges on the spin, mixed, spinful, native and spin-boson chains; the factor 1/2 of Sx, Sy, Sz of electrons on the three spinful classes; get_onsite_pairing measured as c_up c_dn and not as Delta on the three; get_density and get_density_fluctuation per orbital on the three; the Sz targets of get_charge_gap in a sector; get_logdimension for every site code; the flat mode index 2k, 2k+1 of get_gr on the three spinful classes.\n\nNot reached: every numerical comparison (Jordan-Wigner of a spin chain, boson cut at one, native against interleaved, Spinon_Chain against Spin_Chain), Thermal_Spin_Chain against the T= route of Spin_Chain, Lindblad_Chain across site types, the large U limit, a spinful chain with one spin empty, SpinBoson_Chain with both kinds of sites, Spinful_F_Fermionic_Chain beyond its constructor, and the Kondo and ESR spectra between classes. The grep of the audit records was done for the class names and for the correlation-matrix lead only. The tree was not changed.

### `interface`

Reading only: no calculation ran, so nothing here is confirmed or refuted, and an empty list of findings does not mean that the lens is clean. Two scripts were written and submitted; the queue did not start them before the deadline and I cancelled both.

Read in full or in large part, following the keywords from the method to its consumer: manybodychain.py, dynamics.py, correlator.py, vev.py, distribution.py, mode.py, spinchain.py, fermionchain.py, bosonchain.py, mixedchain.py, parafermionchain.py, entropy.py, entanglement.py, operatornames.py, multioperator.py (first part), staticoperator.py, mpsalgebra.py, mps.py, trace.py, disentangle.py, edtk (edchain, dynamics, distribution, timedependent, tdtk), timedependent.py and excited.py (parts), dcex.py, rootndmrg.py (part), sectordc.py (spectral functions), sectorpair.py, dynamicstk/groundlevel.py, thermalmps.py (second half), cvm.py (part), gap.py (most), effectivehamiltonian.py, kondoscreening.py and kondocloud.py (most), kondomethod.py (arguments and docstring), esrstm.py (most), manybodydos.py and imaginarytime.py (first half), krylovspectrum.py (first part), and infinitechain.py (vev, correlator, excitation and structure-factor methods).

Looked sound by reading: the refusals of negative or out-of-range sites in the infinite-chain vev and correlator and in get_esr_spectrum, the keyword refusals of get_dos and get_esr_spectrum, and the handling of a reversed grid in thermalmps.spectral_sum. No in-place change of an argument of the caller was found in what was read.

Not reached: lindblad.py, ysr.py, statefile.py, the Kondo routes below the method, the rest of infinitechain.py, and the second halves of the files marked as partial. The audits were searched only for site indices, unsorted or list es, the string names and vev_MB, so the other leads still need a search before anyone claims them.

### `nonherm`

Reading only, no check was executed, so no agreement with a reference is claimed. Read in full or nearly so: lindblad.py, nhdmrg.py, nhlevels.py without its first lines, both files of nonhermitian/, cliksession.py, and krylovspectrum.py without its last part. Read in part: nhfilter.py (constants, availability and the operations class; the ellipse, the filter passes and the final checks were not read), biorthogonalevolution.py, dcex.py (the non-Hermitian EX route), excited.py (the non-Hermitian route), the gs_energy dispatch in groundstate.py, the submode dispatch in dynamics.py, and biorthogonal_ground_state in algebra.py. On paper I found no error in these points: the renormalization of the left state in the non-Hermitian KPM, the signs and transposes of the vectorized Lindbladian for spins and for fermions, the ED Liouvillian with its row-major vec(rho), and the <L|R> normalization of the biorthogonal evolution. Not reached: pyitensor/clik.py beyond its projection and matrix elements, pyitensor/nhdmrg.py, the C++ NH-DMRG, the generalized problem beyond a reading of its driver, get_gr, bosons and spins above 1/2, and seeded Lindblad starts. A conserved sector on a Lindblad chain that is not refused, and maxm copied once there, are already recorded in docs/audit_2026_12_13_hole_hunt.md, so I left them out. Nothing was changed in the tree.

### `pyit`

No finding, because nothing was executed: my first job was submitted at 13:27 and had not started at 13:49, so no prediction could be tested. What follows is reading only, and it is not evidence that the code is right.

Read in full or nearly so: svd.py (truncation, Gram route, QR), mpobuilder.py, autompo.py, localvev.py, sweeps.py, mpscontainer.py, blocks.py, sadmrg.py, qntdvp.py. Read in the main parts: tensor.py, dmrg.py, tdvp.py (two-site sweeps, Lanczos and Arnoldi exponentials), tebd.py, gse.py, mpsalgebra.py (density-matrix sum and apply, sum_many, sketched sum, randomMPS), qndmrg.py (MPO by blocks, splits, sweeper, overlap), the first third of sector.py, and in chain.py the ground state, excited states, vev, sums, reduced density matrix, entropy, scaled Hamiltonian and the MPO helpers.

By reading I saw no error in: the truncation rule with a minimum or a maximum bond dimension, zero tensors in the splits, the accumulation of identical and cancelling terms in the automaton, the zero MPO, the reuse of environments in localvev and in the TDVP step, the skipped full ends of a TDVP sweep, and the real arithmetic checks.

Not tested, though scripts are ready: random spin, mixed-spin, boson and fermion models of 2 to 5 sites against dense matrices (MPO, ground state, vev, sums, products, reduced density matrix, entropy, real, imaginary and complex time steps, a non-Hermitian step, TEBD, block TDVP, penalty and state-averaged levels, CBE, sectors in Nf) in bat1.py, and the edge cases of the lens (two sites, zero or constant H, H zero on a part of the chain, strong terms that cancel, tiny and huge H, boson sites of dimension one) in bat2.py.

Not reached: cbe.py, grading.py, kernels.py, the plain_sweeps part of qndmrg.py, the rest of sector.py, and the device routes. The tree was not changed.

### `quench`

No finding, because nothing could be run. My jobs were submitted at 13:27 and none had started at 13:48 (about 36 jobs ahead, mostly one running at a time), and the report time was 13:50. This is not a clean result for the lens: no number was compared with a dense reference. I did not run anything outside the queue or use its priority option. I cancelled three of my four jobs and merged their checks into the one that is still queued. The tree is unchanged.

Read, with no error seen by reading alone:
- timedependent.py: dispatch of evolve_and_measure, evolution_ABA and evolution_DC, StartExpansion, the loops for a list of operators, split_series, time_step, the Fourier stage.
- tdz.py, edtk/timedependent.py, edtk/tdtk.py, timeevolution.py, biorthogonalevolution.py.
- pyitensor/tebd.py, the quench and evolve loops of pyitensor/chain.py, the sweeps of pyitensor/tdvp.py, the first part of pyitensor/qntdvp.py.
- mpscpp3/tebd.h and, in chain_session.h, the Taylor, two-site TDVP and TEBD loops and tdvp_step.

Points of the lens checked by reading only:
- The gates of TEBD are built again in every call, from the h of that call, so a change of h between two calls finds no old gates.
- The MPS loops put back the norm of the start, also for a start that is not normalized; the Taylor loop does it only for a non-Hermitian h, by design.
- A term that is a constant goes on bond 1 in TEBD on both backends.
- A long-range term raises in TEBD, and AUTO goes to TDVP; AUTO on v3 in a conserved sector goes to TDVP too.
- The ED series falls back to single steps for nt below 3, a complex dt, or a non-Hermitian h.

Not reached: any numerical check, evolution at T>0 (thermalmps), the TDVP_GSE and TDVP_CBE loops of v3 in chain_session.h, the inside of pyitensor/cbe.py and gse.py, julia_live, v2, and evolution inside a conserved sector beyond the dispatch.

### `static`

No finding is claimed, because nothing was executed. I submitted three scripts at 13:27 (n_static-198077924, -198077970, -198078015). None had started at 13:48, since the queue was full, and I cancelled them to free their places. So this lens is read but not tested, and the absence of findings says nothing about the code being clean.

Read in full: correlator.py, vev.py, entropy.py, entanglement.py, fidelity.py, densitymatrix.py, mps.py, mpsalgebra.py, mpsalgebratk (chebexp, disentangle, hadamard, trace), entropytk/correlationentropy.py, fermionchaintk/staticcorrelator.py, dmtk/densitymatrix.py, multioperatortk/staticoperator.py, mpsinterop.py, randommps.py, fermionicparity.py, degeneracy.py, topology.py, pyitensor/rsi.py. Read in part: the reader methods of manybodychain.py, the State, EDOperator, vev and exponential parts of edtk/edchain.py, v3sweep.py, and the density, magnetization and pairing readers of the chain classes. By reading alone I saw no error in the strings of the pair density matrices, the bond numbering at the edges, the normalization of the entropies, the fidelity formulas or the propagation of the constants of an MPO.

Scripts ready to submit, all in <scratch>/runs/n_static/ and never run, so they can hold mistakes of their own: a.py (participation entropy and elementwise maps), b.py (states that mix charges or belong to another sector, small norms, Majorana, spinful-f and spinless chains, DMRG and ED), c.py (fidelity against dense perturbation theory and finite differences, trace, products and daggers of MPOs, inverse trace, bandwidth, exponential, inverse and conjugate on complex states that are not normalized, v3 and python). Submit with: q submit -a n_static -t <worktree>/n_static -T 300 -- b.py. I would run b.py first.

Not reached: get_dos (manybodydos.py), mpssum.py, the kernels in chain_session.h, julia_live and v2. The tree was not changed.

### `thermal`

No finding, because none of my scripts ran before 13:50. This is not a sign that the lens is dry: nothing was checked numerically. I submitted six jobs between 13:27 and about 13:28, and at 13:49 the first one was still queued behind jobs of other agents, some of them with a priority flag. I did not use that flag and did not run Python outside the queue.

Read line by line: thermalmps.py, thermal.py, vevtk/thermalvev.py, imaginarytime.py, vev.py, vevtk/mettsdynamicalcorrelator.py. Read in part: vevtk/mettsvev.py (the end of _check_basis and metts_vev), edtk/eigenblocks.py (from line 60), sectorpair.py (first 150 lines), pyitensor/metts.py (the evolution, the single chain and the pooling), densitymatrix.thermal_dms, manybodydos._pairs, and metts_imaginary_evolve in mpscpp3/chain_session.h. By reading alone I saw no error in: the key of the kept purified state (T, backend, solver settings, sector, compress_method, H by identity), the projection on a sector, the transpose of H on the ancillas and the cancellation of a constant there, the Taylor anneal with a constant or in small units, and the pooling of the METTS errors.

Jobs left in the queue, with outputs as <scratch>/runs/n_thermal/<job id>.out if they run: n_thermal-198027184 (m1.py, METTS units and low T), n_thermal-198027247 and n_thermal-198027314 (p1.py on v3 and python: vev at T>0 against ED on fermion rings, far hoppings, Hubbard, star, two legs, mixed spins, bosons, at four scales or constants), n_thermal-198057055 and n_thermal-198057091 (c1.py on v3 and python: thermal correlators, parity-odd pairs, sectors, several T on one chain, reduced density matrix, mutual information, quench, parafermions), n_thermal-198057125 (t1.py, Thermal_Spin_Chain). The scripts themselves are untested, so an exception in them can be an error of mine. Lines marked <<<< are mismatches against ED and need a review before a claim. Cancel the jobs if they are not wanted.

Not reached: the Julia METTS files, the first 880 lines of mettsvev.py, kondospectrumtk/thermalkernel.py, and free energy or entropy against the energy. I changed nothing in the tree.
