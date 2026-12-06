import numpy as np

# library to compute degeneracies of eigenstates


def gs_degeneracy(self,mode="DMRG",**kwargs):
    """Compute the degeneracy of the ground state: the number of levels
    that share the smallest real part, read from the lowest levels of
    get_excited (gs_degeneracy_simple) on every mode and for a Hermitian
    or a non-Hermitian H alike.

    A non-Hermitian H on DMRG used to search the levels nearest 1.2*e0 by
    shift-invert (eigenvalue_degeneracy). That target is not invariant
    under H -> H + c and is off the real line of a complex e0, so the
    count depended on a constant and missed the partner of a conjugate
    pair: 1.01 for H + 3 against 2.01 for H on a 4-site non-reciprocal
    chain, about 1.2 against 2.2 at 6 sites (2026-12-06 hole hunt,
    finding nh-2). get_excited of a non-Hermitian H is the repaired
    Arnoldi search, ordered by real part, the order the count is defined
    in, and it needs no target; it also takes dmode= as mode="ED" does."""
    if mode not in ("DMRG","ED"):
        raise ValueError("get_gs_degeneracy: unknown mode %r, use \"DMRG\" "
                         "or \"ED\"" % (mode,))
    return gs_degeneracy_simple(self,mode=mode,**kwargs)



def gs_degeneracy_simple(self,dmode="real",delta=1e-2,n=1,**kwargs):
    """Compute the degeneracy of the ground state with a minimal algorithm"""
    # the loop asks for more states until the level closes, and stops at
    # the dimension of the space, which the ED readers refuse to exceed
    from .excited import space_dimension
    dim = space_dimension(self,mode=kwargs.get("mode","DMRG"))
    while True:
        nreq = n+2 if dim is None else min(n+2,dim)
        es = self.get_excited(n=nreq,**kwargs) # get the eigenenergies
        if dmode=="real":
            emin = np.min(es.real) # ground state energy
            des = np.abs(es.real-emin)**2 # distance to the minimum energy
        elif dmode=="complex": # for complex energies
            esre = es.real # real part of the energy
            emin = np.min(esre) # ground state energy (real part)
            ind = np.where(esre==emin)[0][0]# index in the array
            ezmin = es[ind] # complex energy of the ground state
            des = np.abs(es-ezmin)**2 # distance to the minimum energy
        else: raise ValueError("Unknown dmode %s" % (dmode,))
        deg = np.sum(np.exp(-(des/delta)**2)) # return degeneracy
        if deg<n: break # consider it done
        if nreq<n+2: break # every state of the space is in es
        n = n + 1 # add one
    return deg # return the degeneracy





def eigenvalue_degeneracy(self,A,e,n=3,emode="real",delta=1e-2):
    """Given an operator and a certain eigenvalue, estimate
    what is the degeneracy.

    For a non-Hermitian A the count is that of the n+2 levels nearest the
    target e, so e has to lie on the real line of the level and close to
    it: a target off that line (a multiple of a complex level, as
    gs_degeneracy took before 2026-12-06) leaves the partner of a
    complex-conjugate pair out of the search, and the count reads 1 for
    2. With a real target next to the level the deflation resolves the
    pair (see shift_invert_excited_states's docstring for the cases where
    it is only a heuristic). The levels carry the tolerance of the search
    (delta), so the count does too.
    """
    # shift-invert IRAM (ARPACK mode 3, adapted for dmrgpy's only
    # approximate applyinverse -- see arpacktk.mpsiram_shift_invert's
    # docstring), one eigenvalue at a time with deflation
    # (shift_invert_excited_states): this routine's whole purpose is
    # resolving (near-)degenerate clusters near e, which a single
    # simultaneous multi-target search can fail to do (see
    # shift_invert_excited_states's own docstring).
    from .algebra.arpacktk import shift_invert_excited_states
    from .excited import send_session_parameters
    send_session_parameters(self)
    while True: # this is mostly a DMRG implementation
        es,ws = shift_invert_excited_states(self,A,e=e,delta=delta,nwf=n+2,
            maxiter=20,verbose=getattr(self,"verbose",0))
        if emode=="real":
            emin = np.min(es.real) # ground state energy
            des = np.abs(es.real-emin)**2 # distance to the minimum energy
        else: raise ValueError("Unknown emode %s" % (emode,))
        deg = np.sum(np.exp(-(des/delta)**2)) # return degeneracy
        if deg<n: break # consider it done
        n = n + 1 # add one
    return deg







def pole_eigenvalue_degeneracy(self,A,e,delta=1e-1,**kwargs):
    """Compute the degeneracy of an eigenvalue using Cauchy's theorem"""
    # delta controls the "radious" of the area in the complex plane
    B = A - e # shift to the origin, so that the poles are there
    thetas = np.linspace(0.,1.,20) # angles around the origin
    zs = delta*np.exp(1j*2*np.pi*thetas) # complex number
    fs = [self.inverse_trace(B-z,delta=1e-3,**kwargs) for z in zs] # function
    ldim = self.get_logdimension() # return the dimensionality of the problem
    fs = np.array(fs) # convert to array
    intz = np.sum(fs*zs)/len(fs) # integral
    pole = -intz # compute pole
    nt = len(zs) # number of thetas
    dzs = [zs[(i+1)%nt] - zs[(i-1)%nt] for i in range(len(zs))] # finite differences
    pole2 = 1j*np.sum(fs*dzs)/4./np.pi # integral, but now with finite difference
#    print(pole,pole2)
    #pole = (pole + pole2)*np.exp(ldim)/2. # return the value of the pole
    pole = pole*np.exp(ldim) # return the value of the pole
    return pole





