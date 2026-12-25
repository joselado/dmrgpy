"""The dynamical correlator averaged over a degenerate ground level.

    S(w) = 1/g sum_{a=1}^{g} sum_n <a|A|n><n|B|a> delta(w - (E_n - E_0)),

with a over an orthonormal basis of the ground level, the limit T -> 0 of the
thermal correlator. One member of the level gives a curve that depends on
which one the solver finds; the average does not. Each member is set on a copy
of the chain and measured by the submode asked for, so this holds for every
submode that measures the state of the chain, on DMRG and ED.
"""
import warnings
import weakref

import numpy as np

# the largest overlap of two members above which the average is warned: their
# weights then count a part of the level twice
OVERLAP_TOL = 1e-3

# {chain: (key, Hamiltonian, members)}, as thermalmps._kept
_kept = weakref.WeakKeyDictionary()


def members(self, mode="DMRG"):
    """An orthonormal basis of the ground level, get_gs_manifold() on a copy
    of the chain, so that a state set by hand does not enter. Kept, so that
    several pairs of operators cost one search."""
    from .. import groundstate
    groundstate.require_hamiltonian(self)
    key = (mode, self.itensor_version, groundstate.solver_key(self),
           repr(sorted((self.conserved_sector or {}).items())))
    kept = _kept.get(self)
    if kept is not None and kept[0] == key and kept[1] is self.hamiltonian:
        return kept[2]
    # a chain of spinons has the ground level of P H P and not of H
    chain = self._level_chain() if hasattr(self, "_level_chain") \
        else self.clone()
    out = chain.get_gs_manifold(mode=mode)
    S = np.array([[a.dot(b) for b in out] for a in out])
    off = np.max(np.abs(S - np.diag(np.diag(S))))
    if off > OVERLAP_TOL:
        warnings.warn("the members of the ground level have an overlap of "
                      "%.1e, so their average counts a part of the level "
                      "twice; raise maxm or nsweeps" % off,
                      RuntimeWarning, stacklevel=5)
    _kept[self] = (key, self.hamiltonian, out)
    return out


def dynamical_correlator(self, mode="DMRG", **kwargs):
    """(es, S(w)) averaged over the ground level, with the keywords of
    get_dynamical_correlator"""
    from .. import groundstate
    from ..capabilities import REFUSAL
    if kwargs.get("submode") == "SECTOR":
        raise REFUSAL("get_dynamical_correlator: submode=\"SECTOR\" measures "
                      "the ground state of one sector and not a state it is "
                      "given; use manifold=True with another submode")
    if kwargs.get("return_poles"):
        raise ValueError("get_dynamical_correlator: manifold=True returns the "
                         "average of the curves, not their poles")
    if kwargs.get("wf0") is not None:
        raise ValueError("get_dynamical_correlator: manifold=True averages "
                         "over the ground level, so it takes no state wf0=")
    wfs = members(self, mode)
    if not self.is_hermitian(self.hamiltonian):
        if len(wfs) > 1:
            raise REFUSAL("get_dynamical_correlator: manifold=True over a "
                          "degenerate level needs a Hermitian Hamiltonian, "
                          "whose level has an orthonormal basis")
        chain = groundstate.ground_state_clone(self)
        return chain.get_dynamical_correlator(mode=mode, **kwargs)
    chain = self.clone()
    total = 0.
    for wf in wfs:
        chain.set_gs(wf)
        es, y = chain.get_dynamical_correlator(mode=mode, **kwargs)
        total = total + y
    self.kpm_window_certificate = chain.kpm_window_certificate
    return es, total/len(wfs)
