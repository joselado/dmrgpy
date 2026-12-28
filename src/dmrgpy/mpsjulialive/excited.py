import numpy as np

from .mpo import MPO


def get_excited_states_dmrg(self,n=2,noise=0.0,scale=10.0):
    """Excited states on the Julia backend, via ITensorMPS.jl's own
    orthogonality-penalty dmrg() (mpsjulialive/excited.jl's
    excited_states_dmrg -- the whole n-state loop runs in one Julia
    call). Mirrors excited.py::get_excited_states_dmrg's C++ path
    (mpscpp2/mpscpp3's Chain::excited_states) and
    pyitensor.chain.Chain.excited_states()."""
    wf0 = self.get_gs()
    H = self.hamiltonian
    e0 = self.e0
    supplied = getattr(self,"_gs_supplied",False)
    from .. import groundstate as gstk
    from .dynamics import band_edge
    emax = band_edge(self,H,"max") # solved once per H (dynamics.band_edge)
    self.wf0,self.e0,self.computed_gs = wf0,e0,True # restore GS cache
    self._gs_supplied = supplied # which restart() cleared
    # the penalty is set by the width of the spectrum, whose lower edge is not
    # the energy of a state set by hand. dmrg() takes no weight of zero, that
    # of an H proportional to the identity
    emin = e0 if gstk.e0_is_lower_edge(self) else \
            min(e0,band_edge(self,H,"min"))
    weight = (emax-emin)*scale
    if not weight>0.: weight = 1.0
    Hop = MPO(H,MBO=self)
    from .juliasession import Main as Mainjl
    from .mps import start_linkdims
    from . import groundstate, sector
    # inside a conserved sector every start is a random MPS in the sector,
    # around sector.py's in-sector product state, since ITensors builds no
    # random QN MPS without one; dmrg() then keeps each state there
    plan = sector.start_plan(self)
    # every excited state from the start a ground-state solve takes, and
    # with the chain's own noise (self.noise, as the session backends'
    # excited_states use it; the noise= argument above is the dead
    # file-backend keyword excited.py's docstring describes)
    energies_jl,wfs_jl = Mainjl.excited_states_dmrg(Hop.jlmpo,wf0.jlmps,
            int(n),weight,self.jlsites,self.nsweeps,self.cutoff,self.maxm,
            int(start_linkdims(self)),noise=sector.fresh_noise(self)[0],
            states=plan,
            krylovdim=groundstate.KRYLOVDIM_EXCITED)
    from .mps import MPS
    wfs = [MPS(w,MBO=self) for w in wfs_jl]
    if self.excited_gram_schmidt:
        # mirrors mpscpp3/chain_session.h's Chain::excited_states and
        # pyitensor.chain.Chain.excited_states, both of which apply
        # gram-schmidt to wfs *before* computing the returned energies
        # (previously silently skipped here -- excited.jl's own
        # excited_states_dmrg has no gram-schmidt step at all, unlike the
        # C++/pyitensor backends' self._session.excited_states(n,scale,
        # self.excited_gram_schmidt)). gram_smith() only uses generic
        # MPS algebra (.copy()/.normalize()/.dot()), already julia_live-safe.
        from ..algebra.arnolditk import gram_smith
        wfs = gram_smith(wfs)
        energies = np.array([wfi.dot(Hop*wfi).real for wfi in wfs])
    else:
        energies = np.array([complex(e).real for e in energies_jl])
    return energies,wfs
