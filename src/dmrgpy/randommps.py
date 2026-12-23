import numpy as np

from .mps import MPS

def random_mps_dummy(self,normalize=True):
    """Generate a random MPS, beware of a complicated statistial
    distribution"""
    # the bond dimension of the random state is the session's maxm, so
    # send the chain's first (mpsalgebra.push_sweep_params)
    from .mpsalgebra import push_sweep_params
    push_sweep_params(self)
    out = MPS(self,cpp_handle=self._session.random_mps()).copy()
    norm = np.sqrt(out.overlap(out))
    return (1./norm)*out # return the eigenvector






def random_product_state(self):
    """Generate a random product state, this ensures a correct
    statistical distribution of the generated states"""
    raise NotImplementedError("random_product_state is not functional now") # this is not functional now
    from .fermionchain import Fermionic_Chain, Spinful_Fermionic_Chain
    from .spinchain import Spin_Chain
    mbc = self.clone() # clone the object
    mbc.maxm = 5
    mbc.nsweeps = 10
    h = 0 
    if type(mbc)==Fermionic_Chain or type(mbc)==Spinful_Fermionic_Chain: 
        for i in range(len(mbc.N)): # loop over sites
            if np.random.randint(2)==0: h = h + mbc.N[i] # empty
            else: h = h - mbc.N[i] # full
    elif type(mbc)==Spin_Chain: # spin chain
        for i in range(len(mbc.Sz)): # loop over sites
            m = np.random.random(3) -.5 # random magnetic field
            h = h + m[0]*mbc.Sx[i] + m[1]*mbc.Sy[i] + m[2]*mbc.Sz[i]  # empty
    else: raise NotImplementedError("random_product_state: not implemented for %s" % type(mbc).__name__) # not implemented
    mbc.set_hamiltonian(h) # set the Hamiltonian
    wf = mbc.get_gs() # get the ground state
    wf.set_MBO(self) # set the correct MBO
    return wf


def random_mps(self):
    """Return a random MPS"""
#    try: return random_product_state(self)
#    except:
#        print("Using the default routine")
    wfr = random_mps_dummy(self)
    wfi = random_mps_dummy(self)
    wf = wfr + 1j*wfi # just a linear combination
    wf = wf.normalize()
    return wf


def _outside(wf,basis):
    """wf without its components along the orthonormal states of basis,
    with norm one, or None when nothing of it is left. The components are
    taken out twice, against what rounding and the truncation of a sum
    leave the first time; a state that loses most of its norm in the second
    pass was only that rest."""
    def norm(x): return float(np.sqrt(max(complex(x.dot(x)).real,0.)))
    nrm = norm(wf)
    if nrm==0.: return None
    wf = wf*(1./nrm)
    for floor in (1e-8,0.5):
        for b in basis: wf = wf - complex(b.dot(wf))*b
        nrm = norm(wf)
        if not nrm>floor: return None
        wf = wf*(1./nrm)
    return wf


def orthogonal_draw(draw,wfs):
    """A state of draw(), a function that returns a random state, made
    orthogonal to every state of the list wfs. These can have any norm and
    need not be orthogonal to each other. Raises RuntimeError when they span
    the whole space that the draws reach."""
    from .algebra.arnolditk import RANDOM_STATE_TRIES
    basis = [] # an orthonormal basis of the span of wfs
    for w in wfs:
        w = _outside(w,basis)
        if w is not None: basis.append(w)
    for _ in range(RANDOM_STATE_TRIES):
        wf = draw()
        if wf is None: continue # a draw that could not be normalized
        wf = _outside(wf,basis)
        if wf is not None: return wf
    raise RuntimeError("random_state: %d random draws found no direction "
            "orthogonal to the given states, which span %d dimensions, so "
            "they span the whole space" % (RANDOM_STATE_TRIES,len(basis)))


def orthogonal_random_mps(self,wfs):
    """A random MPS orthogonal to every state of a list"""
    return orthogonal_draw(self.random_mps,wfs)


def orthogonal_random_ed(self,wfs):
    """A random ED state orthogonal to every state of a list"""
    from .edtk.edchain import State
    ed = self.get_ED_obj()
    # refuses an MPS and a state of another conserved sector
    wfs = [State(ed.state_vector(w,"random_state(orthogonal=)"),ed)
            for w in wfs]
    return orthogonal_draw(ed.random_state,wfs)




def random_state(self,mode="DMRG",orthogonal=None,ntries=-1):
    """Generate a random state. With ntries>0 the states of orthogonal
    must be orthonormal, as those of random_states below are, and None is
    returned when so many draws leave nothing outside their span."""
    if orthogonal is not None and ntries<=0:
        return self.random_state(mode=mode,orthogonal=orthogonal)
    if orthogonal is None:
        if mode=="DMRG": return self.random_mps()
        elif mode=="ED": return self.get_ED_obj().random_state()
    else:
        from .algebra.krylov import gram_smith_single
        for ii in range(ntries):
            wf = random_state(self,mode=mode) # generate a random state
            wf = gram_smith_single(wf,orthogonal)
            if wf is not None: return wf # return this wavefunction
        return None # return anyway




def random_states(self,n=10,orthogonal=True,**kwargs):
    """Return several random states"""
    wfs = []
    for i in range(n):
        if orthogonal:
            wf = random_state(self,orthogonal=wfs,
                    ntries=1,**kwargs) # get state
            if wf is None: break
            else: wfs.append(wf)
        else:
            wfs.append(random_state(self,**kwargs))
    return wfs









