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
