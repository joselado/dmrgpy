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






def _random_spins(self):
    """Whether each site of a Spinon_Chain holds an up electron, drawn
    uniformly from the states with one electron per site, or from those of
    its sector"""
    n = len(self.Nup)
    q = dict(self.conserved_sector or {})
    Sz = q.get("Sz",n)
    if (q.get("Nf",n)!=n or (q.get("Pf",n)-n)%2 or (Sz-n)%2 or abs(Sz)>n):
        raise ValueError("random_product_state: the conserved sector %s has "
                "no state with one electron per site" % (q,))
    if "Sz" in q: return np.random.permutation(n)<(n+int(Sz))//2
    return np.random.randint(2,size=n)==1


def random_product_state(self,mode="DMRG"):
    """A random product state of norm one, an MPS of bond dimension 1 or, on
    ED, a vector. The local vector of a site is uniform on the unit sphere
    of its states. On a fermion site it has a definite parity, drawn at
    random, since a sum of even and odd states is no product state of the
    whole chain. In a conserved sector the state is one basis state, drawn
    uniformly from those of the sector, and on a Spinon_Chain one with an up or
    a down electron on every site"""
    from .mode import resolve_mode
    mode = resolve_mode(self,mode=mode)
    from .pyitensor.sites import SiteX
    codes = [int(c) for c in self.sites]
    if hasattr(self,"_thermal_chain"): # a Spinon_Chain
        vs = [np.eye(2)[int(k)] for up in _random_spins(self)
              for k in (up,not up)]
    elif self.conserved_sector:
        from .pyitensor.sector import _uniform_arrangements
        sector = sorted((str(k),int(v))
                for k,v in self.conserved_sector.items())
        sites = SiteX(codes,conserved=[k for k,_ in sector],
                spins=self._site_spins())
        # the first arrangement is a fixed one
        plan = _uniform_arrangements(sites,sector,2,
                seed=np.random.randint(2**31-2000))[1]
        vs = [np.eye(sites.dim(i+1))[s-1] for i,s in enumerate(plan)]
    else:
        sites = SiteX(codes)
        parities = {0:[0,1],1:[0,1,1,0]} # empty, full; empty, up, dn, both
        vs = []
        for i,c in enumerate(codes):
            d = sites.dim(i+1)
            v = np.random.normal(size=d) + 1j*np.random.normal(size=d)
            if c in parities:
                p = np.array(parities[c])
                v = v*(p==np.random.randint(2))
            vs.append(v/np.linalg.norm(v))
    arrays = [np.asarray(v,dtype=np.complex128).reshape(1,-1,1) for v in vs]
    if mode=="ED":
        from .densitymatrix import ed_state
        return ed_state(self,arrays)
    from . import mpsinterop
    return mpsinterop.from_arrays(self,arrays)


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









