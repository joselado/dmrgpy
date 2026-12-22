import numpy as np


def thermal_vev(MB,Op,submode="EX",**kwargs):
    """Compute the thermal vev"""
    if submode=="EX": # excited states method
        return thermal_vev_ex(MB,Op,**kwargs) # thermal VEV
    else: raise ValueError("Unknown thermal vev submode %s" % submode)




def thermal_vev_ex(MB,Op,mode="ED",T=0.,n=None,**kwargs):
    """The thermal average Tr[e^{-H/T} Op]/Tr e^{-H/T} on the ED object MB.

    By default it is the full trace, from the density matrix of each
    symmetry block (eigenblocks.thermal_state), for a Hermitian and a
    non-Hermitian H. When a block is above algebra.maxsize, or with n=
    below the dimension, it is the Boltzmann sum over the n lowest exact
    eigenstates (default 10), which raises RuntimeError when the last one
    still carries weight; H must be Hermitian there. mode= is "ED" or
    nothing."""
    if mode!="ED":
        raise ValueError("thermal_vev_ex: mode=%r, but this is the exact "
                "thermal average on ED and has only mode=\"ED\"; "
                "on an MPS backend use metts_vev()" % (mode,))
    if not T>0.: raise ValueError("Only finite temperature, got T=%s" % T)
    from ..edtk.edchain import _check_excited_keywords
    from ..edtk.eigenblocks import full_trace
    from .. import multioperator
    from ..algebra.algebra import ismatrix
    # the keywords of get_excited_states, checked on both routes
    solver = {k:v for k,v in kwargs.items() if k not in ("purify","method")}
    _check_excited_keywords("vev",kwargs.get("method","penalty"),solver)
    rho = full_trace(MB,T,n=n)
    if rho is not None:
        if multioperator.isnumber(Op): return Op*np.complex128(1.)
        return rho.trace(Op if ismatrix(Op) else MB.obj2matrix(Op))
    dim = MB.get_hamiltonian().shape[0] # dimension of the space (the sector)
    n_used = min(10 if n is None else int(n),dim)
    truncated = n_used<dim # did we actually leave out any eigenstates?
    # MB is the ED object (EDchain.vev), whose get_excited_states takes no
    # mode=
    (es,wfs) = MB.get_excited_states(n=n_used,**kwargs) # get excited states
    es = es - np.min(es) # with respect to the GS
    P = np.exp(-es/T) # Boltzmann probabilities
    P = P/np.sum(P) # normalize probabilities
    if truncated and P[-1]>1e-6*np.max(P):
        # the highest computed excited state still carries non-negligible
        # Boltzmann weight, so the states left out by the truncation are
        # not safe to ignore: summing only over "n_used" would silently
        # return a wrong thermal average instead of the true Tr(O exp(-beta H))/Z
        raise RuntimeError(
            "thermal_vev_ex: the "+str(n_used)+" excited states computed do not "
            "capture the full Boltzmann weight at T="+str(T)+" (highest included "
            "state has relative weight "+str(P[-1]/np.max(P))+" of the largest). "
            "Pass a larger n= to edchain.vev()/thermal_vev_ex() to include more "
            "excited states.")
    vals = np.array([wf.aMb(Op,wf) for wf in wfs]) # expectation values
    return np.sum(P*vals) # return the expectation value
