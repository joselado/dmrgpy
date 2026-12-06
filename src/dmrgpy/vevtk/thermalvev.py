import numpy as np
from ..algebra.algebra import maxsize


def thermal_vev(MB,Op,submode="EX",**kwargs):
    """Compute the thermal vev"""
    if submode=="EX": # excited states method
        return thermal_vev_ex(MB,Op,**kwargs) # thermal VEV
    else: raise ValueError("Unknown thermal vev submode %s" % submode)




def thermal_vev_ex(MB,Op,mode="ED",T=0.,**kwargs):
    """Thermal VEV with excited states: the Boltzmann sum over the exact
    eigenstates of the ED object MB. mode= is "ED" or nothing; any other
    value raises, since there is no other route here (it used to be taken
    and dropped, 2026-12-06 hole hunt, left open)."""
    if mode!="ED":
        raise ValueError("thermal_vev_ex: mode=%r, but this is the exact "
                "Boltzmann sum over ED eigenstates and has only mode=\"ED\"; "
                "on an MPS backend use metts_vev()" % (mode,))
    dim = MB.get_hamiltonian().shape[0] # dimension of the space (the sector)
    n_requested = kwargs.get("n",None)
    if n_requested is None: # caller did not ask for a specific truncation
        if dim<=maxsize: # small enough to diagonalize exactly anyway
            kwargs["n"] = dim # use the full spectrum, no truncation
            n_used = dim
        else:
            # passed on explicitly: the ED get_excited_states defaults to
            # the 2 states of the DMRG one
            n_used = 10
            kwargs["n"] = n_used
    else: # a cap on the states summed: above the space it is the whole sum
        n_used = min(int(n_requested),dim)
        kwargs["n"] = n_used
    truncated = n_used<dim # did we actually leave out any eigenstates?
    # MB is the ED object (EDchain.vev), whose get_excited_states takes no
    # mode=
    (es,wfs) = MB.get_excited_states(**kwargs) # get excited states
    es = es - np.min(es) # with respect to the GS
    if T>0.: # finite temperature
        beta = 1./T # beta
        P = np.exp(-beta*es) # Boltzman probabilities
        P = P/np.sum(P) # normalize probabilities
    else:
        raise ValueError("Only finite temperature, got T=%s" % T) # not implemented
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
