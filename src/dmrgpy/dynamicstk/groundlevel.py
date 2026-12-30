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

# the most states below dex= that are searched on ED, where the solve of all
# of them is one diagonalization. DMRG finds them one after another, each
# against all the others, and stops at degeneracy.DEGENERACY_NMAX
ED_NMAX = 512

# {chain: (key, Hamiltonian, members)}, as thermalmps._kept
_kept = weakref.WeakKeyDictionary()


def levels_below(chain, dex, mode):
    """(excitation energies, states) of the lowest eigenstates up to the first
    one with an excitation energy of dex or more, in ascending order"""
    from ..degeneracy import DEGENERACY_NMAX
    from ..excited import space_dimension
    dim = space_dimension(chain, mode=mode)
    cap = ED_NMAX if mode == "ED" else DEGENERACY_NMAX
    if dim is not None:
        cap = min(cap, dim)
    n = min(4, cap)
    while True:
        es, wfs = chain.get_excited_states(n=n, mode=mode)
        es = np.real(np.array(es))
        order = np.argsort(es)
        ex = es[order] - es[order[0]]
        if ex[-1] >= dex or n == cap:
            break
        n = min(2*n, cap)
    if ex[-1] < dex and n != dim:
        warnings.warn("get_dynamical_correlator: the lowest %d states all lie "
                      "below dex=%g, and the average stops at them; use a "
                      "temperature T instead" % (n, dex),
                      RuntimeWarning, stacklevel=6)
    return ex, [wfs[k] for k in order]


def members(self, mode="DMRG", dex=None):
    """An orthonormal basis of the ground level, get_gs_manifold() on a copy
    of the chain, so that a state set by hand does not enter. Kept, so that
    several pairs of operators cost one search. With dex the states with an
    excitation energy below it, as (excitation energies, states) of
    levels_below."""
    from .. import groundstate
    groundstate.require_hamiltonian(self)
    key = (mode, self.itensor_version, groundstate.solver_key(self),
           repr(sorted((self.conserved_sector or {}).items())), dex)
    kept = _kept.get(self)
    if kept is not None and kept[0] == key and kept[1] is self.hamiltonian:
        return kept[2]
    # a chain of spinons has the ground level of P H P and not of H
    chain = self._level_chain() if hasattr(self, "_level_chain") \
        else self.clone()
    if dex is None:
        out = wfs = chain.get_gs_manifold(mode=mode)
    else:
        ex, wfs = out = levels_below(chain, dex, mode)
        wfs = [w for x, w in zip(ex, wfs) if x < dex or x == 0.]
    S = np.array([[a.dot(b) for b in wfs] for a in wfs])
    off = np.max(np.abs(S - np.diag(np.diag(S))))
    if off > OVERLAP_TOL:
        warnings.warn("the members of the ground level have an overlap of "
                      "%.1e, so their average counts a part of the level "
                      "twice; raise maxm or nsweeps" % off,
                      RuntimeWarning, stacklevel=5)
    _kept[self] = (key, self.hamiltonian, out)
    return out


def dynamical_correlator(self, mode="DMRG", dex=None, **kwargs):
    """(es, S(w)) averaged over the ground level, with the keywords of
    get_dynamical_correlator. With dex over the states with an excitation
    energy below it, the average of mode="ED", submode="ED": equal weights,
    each state measured from its own energy."""
    from ..capabilities import REFUSAL
    if kwargs.get("submode") == "SECTOR":
        raise REFUSAL("get_dynamical_correlator: submode=\"SECTOR\" measures "
                      "the ground state of one sector and not a state it is "
                      "given; use manifold=True or dex= with another submode")
    if kwargs.get("return_poles") or (
            kwargs.get("info") and self.is_hermitian(self.hamiltonian)):
        raise ValueError("get_dynamical_correlator: manifold=True and dex= "
                         "return the average of the curves over a level, with "
                         "no poles and no info")
    if kwargs.get("wf0") is not None:
        raise ValueError("get_dynamical_correlator: manifold=True and dex= "
                         "average over the ground level, so they take no "
                         "state wf0=")
    chain, total, n = None, 0., 0
    for chain in chains(self, mode, dex, kwargs.get("delta")):
        out = chain.get_dynamical_correlator(mode=mode, **kwargs)
        if not self.is_hermitian(self.hamiltonian):
            return out # one state
        total, n = total + out[1], n + 1
    self.kpm_window_certificate = chain.kpm_window_certificate
    return out[0], total/n


def chains(self, mode="DMRG", dex=None, delta=None):
    """The chains that hold the states of the average, one after another (a
    single chain that holds each in turn). The level of a non-Hermitian H is its
    solved state, with the left partner that a state set by hand does not have."""
    from .. import groundstate
    from ..capabilities import REFUSAL
    if dex is None:
        wfs = members(self, mode)
    else:
        from ..edtk.dynamics import check_dex_sensitivity
        ex, wfs = members(self, mode, dex)
        check_dex_sensitivity(ex, dex, delta=delta)
        wfs = [w for x, w in zip(ex, wfs) if x < dex or x == 0.]
    if not self.is_hermitian(self.hamiltonian):
        if len(wfs) > 1:
            raise REFUSAL("get_dynamical_correlator: the average over a "
                          "degenerate level needs a Hermitian Hamiltonian, "
                          "whose level has an orthonormal basis")
        yield groundstate.ground_state_clone(self)
        return
    chain = self.clone()
    for wf in wfs:
        chain.set_gs(wf)
        yield chain
