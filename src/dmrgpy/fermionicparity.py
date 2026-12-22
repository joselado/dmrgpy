### functions to compute the fermionic parity

from . import multioperator

FERMIONIC_CODES = (0,1) # site-type codes: a spinless mode, a spinful site

def parity_strings(MBO):
    """The operators whose product is the fermionic parity (-1)^N, one per
    fermionic site of a chain, or per mode of an ED object. They are built
    from the site types: the attribute F of a chain may be another
    operator (the f orbitals of Spinful_F_Fermionic_Chain)."""
    from .pyfermion.mbfermion import MBFermion
    from .edtk.mixededchain import MixedSpinFermionED
    if isinstance(MBO,MBFermion): # one level per mode, on every chain
        return [1 - 2*multioperator.obj2MO([["N",k]]) for k in range(MBO.n)]
    if isinstance(MBO,MixedSpinFermionED): codes = MBO.site_types
    else: codes = getattr(MBO,"sites",[])
    out = [multioperator.obj2MO([["F",i]]) for i,s in enumerate(codes)
            if s in FERMIONIC_CODES]
    if not out:
        raise ValueError("the fermionic parity needs a chain with "
                "fermionic sites, got %s" % type(MBO).__name__)
    return out


def explicit_parity(wf):
    """Given a wavefunction, compute the parity using
    an explicit algorithm"""
#    if not isinstance(wf.MBO,Fermionic_Chain): # check
#        print("Only implemented for fermionic systems")
#        raise
    N = wf.MBO.N # density operators
    wf0 = wf.copy() # make a copy
    for Ni in N: # loop over operators
        wf = -2*Ni*wf + wf # iterate over the wavefunction
    return wf0.dot(wf) # return the parity




def fermi_string_parity_iterative_collect(wf):
    """Given a wavefunction, compute the parity using
    an explicit algorithm using Fermi strings"""
    ncut = 40 # perform as many products
    MBO = wf.MBO
    F = parity_strings(wf.MBO) # Fermi string operators
    wf0 = wf.copy() # make a copy
    ii = 0 # initialize counter
    O = MBO.Id # initialize
    Ot = MBO.Id # initialize
    Ot = MBO.toMPO(Ot) # transform to MPO
    for Fi in F: # loop over operators
        O = Fi*O # iterate
        ii += 1 # increase counter
        if ii==ncut: # maximum number reached
            O = MBO.toMPO(O) # transform to MPO
            Ot = Ot*O # iterate
#            wf = O*wf # apply to wavefunction
            ii = 0 # start over
            O = MBO.Id # start over
#        wf = Fi*wf # iterate over the wavefunction
    return wf.aMb(Ot,wf) # return the parity




def fermi_string_parity_iterative(wf):
    """Given a wavefunction, compute the parity using
    an explicit algorithm using Fermi strings"""
    F = parity_strings(wf.MBO) # Fermi string operators
    wf0 = wf.copy() # make a copy
    for Fi in F: # loop over operators
        wf = Fi*wf # iterate over the wavefunction
    return wf0.dot(wf) # return the parity



def fermi_string_parity(wf):
    """Create the full parity operator"""
    from .edtk.edchain import State
    # an ED state takes the strings one at a time, exactly
    if isinstance(wf,State): return fermi_string_parity_iterative(wf)
    F = parity_strings(wf.MBO) # Fermi string operators
    O = 1. # initialize
    for Fi in F: # loop over operators
        O = Fi*O # iterate
    return wf.aMb(O,wf) # return the parity



# the documented enumeration get_fermionic_parity dispatches over, kept
# next to the dispatcher so the two cannot drift apart
FP_MODES = ("full","iterative")


def get_fermionic_parity(wf,fpmode="full",**kwargs):
    """Expectation value of the fermionic parity operator prod_i F_i,
    F_i = (-1)^(n_i) over the fermionic sites of the chain.

    fpmode="full" builds the whole parity operator and takes one
    <wf|P|wf>; fpmode="iterative" applies the per-site Fermi strings to
    the wavefunction one at a time instead."""
    if fpmode=="full":
        return fermi_string_parity(wf) # parity of the state
    elif fpmode=="iterative":
        return fermi_string_parity_iterative(wf) # parity of the state
    else: # a typo used to reach a bare `raise` here, i.e. "RuntimeError:
        # No active exception to reraise", naming neither the argument
        # nor what it accepts
        raise ValueError("get_fermionic_parity: fpmode=%s is not "
                "recognized; expected one of %s"
                %(repr(fpmode),", ".join(repr(m) for m in FP_MODES)))



