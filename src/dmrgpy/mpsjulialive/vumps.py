"""Bridge from Infinite_Many_Body_Chain(..., itensor_version="julia_live")
to the native Julia VUMPS solver in vumps.jl (module DmrgpyVumps).

What runs where. The Hamiltonian automaton, a dense array W[a,i,o,b] for
the grouped unit cell, is assembled on the Python side by the same builder
as on the "python" backend (`idmrg._build_automaton`, then
`vumps._group_automaton`). The VUMPS iteration (fixed points, environments,
the H_AC/H_C eigenproblems, the polar updates, the D-ramp with restarts)
runs in Julia. The converged tensors come back as a pyitensor
`vumps.VUMPSResult`: vumps.jl keeps the index order of vumps.py
(A[l,s,r], C[l,r], the basis of the pyitensor sites), so they are the
arrays themselves, and the environments GL, GR are formed from them here.
Every reader of infinitechain.py that takes the state of "python" then
takes this one.

Scope: gs_method="vumps", n_uc in {1, 2}, couplings reaching at most one
unit cell (the grouped reach-1 path of pyitensor/vumps.py).
infinitechain.py sends anything else to the solver of "python", with a
warning.
"""

import numpy as np

from ..pyitensor import idmrg, idmrg_excitations
from ..pyitensor import vumps as pyvumps


def vumps_ground_state(site_types, h_intra_op, h_inter_op, n_uc, D, tol,
                       maxiter, niter_lanczos, nrestarts, verbose=False):
    """The counterpart of pyitensor.vumps.vumps_ground_state, with the same
    arguments and the same result."""
    from .juliasession import Main
    if D < 1:
        raise ValueError("vumps: D must be >= 1, got {}".format(D))
    if nrestarts < 1:
        raise ValueError("vumps: nrestarts must be >= 1, got {}".format(nrestarts))
    sites_uc, W_bulk = idmrg._build_automaton(h_intra_op, h_inter_op,
                                              site_types, n_uc)
    hunit = pyvumps._hamiltonian_unit(h_intra_op, h_inter_op, sites_uc, n_uc)
    W = np.asarray(pyvumps._group_automaton(W_bulk, n_uc), dtype=complex)
    from juliacall import JuliaError
    try:
        st = Main.DmrgpyVumps.vumps_ground_state(
            W, int(n_uc), int(D), float(tol), int(maxiter),
            int(niter_lanczos), int(nrestarts), float(hunit), bool(verbose))
    except JuliaError as exc: # every attempt failed: the type of "python"
        raise RuntimeError(str(exc)) from exc
    AL, AR, C, AC = (np.array(np.asarray(A), dtype=complex, order="C")
                     for A in (st.AL, st.AR, st.C, st.AC))
    GL, GR, e_cell = idmrg_excitations._state_environments(AL, AR, W, C)
    return pyvumps.VUMPSResult(sites_uc, n_uc, C.shape[0], AL.shape[1], AL,
                               AR, C, AC, GL, GR, W, e_cell,
                               bool(st.converged), int(st.niter),
                               float(st.mismatch))
