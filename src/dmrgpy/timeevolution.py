import numpy as np
from .edtk.edchain import State
from .mps import MPS


def evolve_WF(h,wf,ts=np.linspace(0.,10.,10),dt=None):
    """exp(1j*t*h)|wf> for every t of ts, one state per time, in any order.
    On DMRG the number of steps follows the bandwidth of h
    (mpsalgebra.exponential_dmrg); dt is an upper bound of the time step."""
    if isinstance(wf,State): # ED version
        return [wf.MBO.exponential(1j*t*h,wf.copy()).copy() for t in ts]
    elif type(wf)==MPS: # DMRG version
        from .mpsalgebra import exponential_dmrg, exponentials_dmrg
        from .thermal import band_edges
        wfout = []
        if len(ts)==0: return wfout
        if dt is None: # one expansion for all the times inside a step
            out = exponentials_dmrg(wf.MBO,h,wf,[1j*t for t in ts])
            if out is not None: return out
        edges = band_edges(wf.MBO,h) # once for all the times
        wf0,t0 = wf.copy(),0.0
        for t1 in ts:
            dt01 = t1-t0 # from the time before, also backwards
            nt0 = None if dt is None else max(1,int(np.ceil(
                                                abs(dt01)/abs(dt)-1e-9)))
            wf0 = exponential_dmrg(wf.MBO,h,wf0,dt=1j*dt01,nt0=nt0,
                                   erange=edges)
            wfout.append(wf0.copy())
            t0 = t1
        return wfout
    else: raise NotImplementedError("evolve_WF takes an ED State or an MPS, "
            "got %s" % type(wf).__name__) # unrecognized option


imaginary_exponential = evolve_WF # just a wrapper exponential
