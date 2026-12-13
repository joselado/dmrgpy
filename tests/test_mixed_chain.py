"""Functional coverage for mixedchain.Mixed_Spin_Fermion_Chain, a chain
that mixes genuine spin sites and spinful-fermion locations (paired
spinless-fermion up/down sites, exactly like
fermionchain.Spinful_Fermionic_Chain) in the same chain.

The energies and correlators of the mixed chain against ED and the dense
Jordan-Wigner reference are in test_mixed_chain_ed.py. This file keeps the
itensor_version=2 guard, the masked operators at spin locations, and the
julia_live cross-check against ED.

itensor_version=2 is not supported for this chain type (no
"F"-fallback) and is rejected at construction time, see mixedchain.py."""
import pytest

from dmrgpy import mixedchain
from _helpers import julia_live_param
from _julia_site_helpers import check_julia_live_against_ed

DMRG_TOL = 1e-6


# ---------------------------------------------------------------------
# Robustness: itensor_version=2 guard and masked-zero operators
# ---------------------------------------------------------------------

def test_itensor_version_2_rejected_at_construction():
    """itensor_version=2 has no fallback for a Jordan-Wigner string that
    crosses a spin site and hard-aborts the whole process; the
    constructor must reject it with a clean Python exception instead."""
    with pytest.raises(ValueError):
        mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"], itensor_version=2)


def test_itensor_version_2_rejected_by_setup_cpp():
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"], itensor_version=3)
    with pytest.raises(ValueError):
        mc.setup_cpp(2)


def test_masked_operators_are_multioperators_not_plain_zero():
    """Fermion-only operators at spin locations must be real (zero)
    MultiOperator instances, not the literal Python int 0: multiplying
    two such masked entries (e.g. both operands at spin locations) used
    to degrade to a plain int (0*0==0), breaking any later
    MultiOperator-only method call."""
    # 3 spin locations (ns=3) so the chain is large enough to avoid
    # mode.py's separate itensor_version==3/ns<3 automatic ED fallback,
    # and isolate this bug.
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "1/2", "1/2"], itensor_version=3)
    term = mc.Cdagup[0]*mc.Cup[1] # both operands are masked (spin locations)
    dagger = term.get_dagger() # must not raise AttributeError
    mc.set_hamiltonian(mc.SS(0, 1) + term + dagger)
    e = mc.gs_energy(mode="DMRG") # the masked term contributes nothing
    e_ss_only = pytest.approx(-0.75, abs=DMRG_TOL) # Heisenberg dimer singlet, site 2 decoupled
    assert e == e_ss_only


@pytest.mark.parametrize("model", ["kondo", "spin1"])
@pytest.mark.parametrize("v", [julia_live_param()])
def test_mixed_chain_julia_live_matches_ed(model, v):
    """julia_live on the mixed chain: ITensorMPS puts an F on every site a
    fermionic term crosses, the identity on a spin site (sites_custom.jl).
    Both models of test_mixed_chain_ed.py hop across a spin site; energy,
    one-site vevs, a spin-spin and a hopping correlator against ED"""
    from test_mixed_chain_ed import MODELS
    labels, ham = MODELS[model]
    mc = mixedchain.Mixed_Spin_Fermion_Chain(labels,
            itensor_version="julia_live")
    h = ham(mc)
    obs = [mc.Sz[1], mc.Ntot[0], mc.Sz[0]*mc.Sz[1],
           mc.Cdagup[0]*mc.Cup[2], mc.Cdagdn[0]*mc.Cdn[2]]
    check_julia_live_against_ed(mc, h, obs, maxm=60, nsweeps=30)
