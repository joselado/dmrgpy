# The cases of `get_dynamical_correlator`

This file is written by `tabulate.py` from the runs of `survey.py`, on a chain
of 4 spins. Do not edit it by hand. It is the list that
`docs/method_resolver_plan.md` starts from, and the one that its pilot has to
reproduce.

A cell is the method that computes the curve, which is not always the one that
was asked for. "sum" is the exact Lehmann sum of ED, "resolvent" the resolvent
applied to the state, "sweeps" the direct solve of the resolvent of
`cvmexplicit.py`, and "refused" is `NotImplementedError`. The letters say what
happened on the way:

- `s`: the call ran on a copy of the chain without the sector;
- `t`: the call ran on the purified state of the doubled chain;
- `w`: another method was used instead, with a warning;
- `i`: `info=True` is taken; `n`: it is ignored, with no error and no dict.
  With neither letter it raises.

The pair is $(S^z_0,S^z_1)$, or $(S^-_0,S^+_1)$ when it changes the charge, and an
adjoint pair for `maxent`. Not covered: `julia_live`, v2, chains of spinons,
operators from `toMPO()`, a state set by hand, and the values of `cvm_solver`
and `kpm_energy_truncate` that are not the default.

## DMRG, T = 0, Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | KPM | KPM | KPM per sector |
| `KPM` | KPM | KPM | KPM per sector |
| `TD` | TD | TD | TD (s) |
| `TDZ` | TDZ | TDZ | TDZ (s) |
| `CVM` | sweeps (i) | sweeps (si) | sweeps (si) |
| `CVM_explicit` | sweeps (i) | sweeps (si) | sweeps (si) |
| `CVMimag` | CVMimag (i) | CVMimag (si) | CVMimag (si) |
| `ROOTN` | ROOTN | ROOTN | ROOTN (s) |
| `EX` | EX | EX | SECTOR |
| `SECTOR` | SECTOR | SECTOR | SECTOR |
| `TASK` | TASK | TASK | TASK (s) |
| `maxent` | maxent | maxent | maxent (s) |
| `ED` | ValueError | ValueError | ValueError |
| `INV` | ValueError | ValueError | ValueError |

## DMRG, T = 0, non-Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `KPM` | NH-KPM | NH-KPM | NH-KPM (s) |
| `TD` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `TDZ` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `CVM` | sweeps (i) | resolvent (i) | sweeps (si) |
| `CVM_explicit` | sweeps (i) | resolvent (i) | sweeps (si) |
| `CVMimag` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `ROOTN` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `EX` | sweeps (wn) | resolvent (wn) | EX per sector, L and R (s) |
| `SECTOR` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `TASK` | sweeps (wi) | resolvent (wi) | sweeps (swi) |
| `maxent` | refused | refused | refused |
| `ED` | ValueError | ValueError | ValueError |
| `INV` | ValueError | ValueError | ValueError |

## DMRG, T > 0, Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | KPM (t) | KPM (t) | KPM (t) |
| `KPM` | KPM (t) | KPM (t) | KPM (t) |
| `TD` | TD (t) | TD (t) | TD (t) |
| `TDZ` | TDZ (t) | TDZ (t) | TDZ (t) |
| `CVM` | sweeps (ti) | sweeps (ti) | sweeps (ti) |
| `CVM_explicit` | sweeps (ti) | sweeps (ti) | sweeps (ti) |
| `CVMimag` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `ROOTN` | ROOTN (t) | ROOTN (t) | ROOTN (t) |
| `EX` | EX, thermal | EX, thermal | EX per sector |
| `SECTOR` | refused | refused | refused |
| `TASK` | TASK (t) | TASK (t) | TASK (t) |
| `maxent` | refused | refused | refused |
| `ED` | refused | refused | refused |
| `INV` | refused | refused | refused |

## DMRG, T > 0, non-Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `KPM` | NH-KPM (tn) | NH-KPM (tn) | NH-KPM (tn) |
| `TD` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `TDZ` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `CVM` | sweeps (ti) | sweeps (ti) | sweeps (ti) |
| `CVM_explicit` | sweeps (ti) | sweeps (ti) | sweeps (ti) |
| `CVMimag` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `ROOTN` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `EX` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `SECTOR` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `TASK` | sweeps (twi) | sweeps (twi) | sweeps (twi) |
| `maxent` | refused | refused | refused |
| `ED` | refused | refused | refused |
| `INV` | refused | refused | refused |

## ED, T = 0, Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | KPM | KPM | KPM per sector |
| `KPM` | KPM | KPM | KPM per sector |
| `TD` | TD | TD | TD (s) |
| `TDZ` | TD | TD | TD (s) |
| `CVM` | resolvent | resolvent | resolvent (s) |
| `CVM_explicit` | resolvent | resolvent | resolvent (s) |
| `CVMimag` | resolvent | resolvent | resolvent (s) |
| `ROOTN` | ROOTN | ROOTN | ROOTN (s) |
| `EX` | EX | EX | SECTOR |
| `SECTOR` | SECTOR | SECTOR | SECTOR |
| `TASK` | resolvent | resolvent | resolvent (s) |
| `maxent` | maxent | maxent | maxent (s) |
| `ED` | sum | sum | sum |
| `INV` | resolvent | resolvent | resolvent (s) |

## ED, T = 0, non-Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `KPM` | NH-KPM | NH-KPM | NH-KPM |
| `TD` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `TDZ` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `CVM` | resolvent (i) | resolvent (i) | resolvent (si) |
| `CVM_explicit` | resolvent (i) | resolvent (i) | resolvent (si) |
| `CVMimag` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `ROOTN` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `EX` | EX | EX | EX per sector, L and R |
| `SECTOR` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `TASK` | resolvent (wi) | resolvent (wi) | resolvent (swi) |
| `maxent` | refused | refused | refused |
| `ED` | sum | sum | sum (s) |
| `INV` | resolvent (i) | resolvent (i) | resolvent (si) |

## ED, T > 0, Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | sum | sum | sum |
| `KPM` | KPM | KPM | KPM |
| `TD` | TD | TD | TD |
| `TDZ` | TD | TD | TD |
| `CVM` | sum | sum | sum |
| `CVM_explicit` | sum | sum | sum |
| `CVMimag` | sum | sum | sum |
| `ROOTN` | ROOTN | ROOTN | ROOTN |
| `EX` | EX, thermal | EX, thermal | EX per sector |
| `SECTOR` | refused | refused | refused |
| `TASK` | sum | sum | sum |
| `maxent` | refused | refused | refused |
| `ED` | sum | sum | sum |
| `INV` | sum | sum | sum |

## ED, T > 0, non-Hermitian H

| submode | no sector | sector, pair keeps the charge | sector, pair changes the charge |
|---|---|---|---|
| default | sum | sum | sum |
| `KPM` | NH-KPM | NH-KPM | NH-KPM |
| `TD` | sum (w) | sum (w) | sum (w) |
| `TDZ` | sum (w) | sum (w) | sum (w) |
| `CVM` | sum | sum | sum |
| `CVM_explicit` | sum | sum | sum |
| `CVMimag` | sum (w) | sum (w) | sum (w) |
| `ROOTN` | sum (w) | sum (w) | sum (w) |
| `EX` | sum (w) | sum (w) | sum (w) |
| `SECTOR` | sum (w) | sum (w) | sum (w) |
| `TASK` | sum (w) | sum (w) | sum (w) |
| `maxent` | refused | refused | refused |
| `ED` | sum | sum | sum |
| `INV` | sum | sum | sum |

v3 and `"python"` take the same route in 168 of 168 cases.
