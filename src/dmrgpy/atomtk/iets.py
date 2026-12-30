import numpy as np


def check_iorb(iorb,norb):
    """Check that a requested orbital index is in range.

    Both entry points below used to overwrite their caller's `iorb` with
    a hardcoded 0 immediately after unpacking it, so every call silently
    computed orbital 0 no matter what was asked for -- a factor ~2 in
    spectral weight and a completely different peak position for a d-shell
    atom, with no warning. Those two lines are gone; this check exists so
    that an out-of-range `iorb` raises instead of turning into a fresh
    variant of the same silently-wrong behaviour."""
    if not (0<=iorb<norb):
        raise ValueError("iorb must be in [0,%d), got %d"%(norb,iorb))


def resolve_submode(fc,mode,submode,kwargs):
    """The mode, the submode and the keywords of the correlators of an IETS
    call. With submode=None a call that runs on ED takes the exact Lehmann
    sum (submode="ED"), and one that runs on DMRG takes "TASK", or "CVM" on
    a backend without it. Both then average over the ground level, as the
    Lehmann sum does (manifold=True, unless manifold= or a state wf0= is
    given)."""
    mode = fc.get_mode(mode=mode) # the solver the call actually runs on
    if submode is not None: return mode,submode,kwargs
    if mode=="ED": return mode,"ED",kwargs
    if kwargs.get("T",0.)>0.:
        raise ValueError("IETS with mode='DMRG' at T>0 needs an explicit "
                         "submode=, one that get_dynamical_correlator takes "
                         "at T>0, or mode='ED'")
    from .. import taskdmrg
    if kwargs.get("wf0") is None: kwargs = dict(dict(manifold=True),**kwargs)
    task = fc.itensor_version in taskdmrg.BACKENDS
    return mode,"TASK" if task else "CVM",kwargs


def check_energies(es):
    """Keep the positive energies of es, and refuse a grid with none."""
    es = np.array(es,dtype=float).reshape(-1)
    es = es[es>0.] # only positive energies
    if len(es)==0:
        raise ValueError("es has no positive energy; pass a grid such as "
                         "es=np.linspace(0.,0.1,101)")
    return es


def elastic_average(fc,A,mode,submode,kwargs):
    """The average of A over the initial states of the correlator, the
    number an IETS operator is shifted by so that the elastic line is
    removed. At T>0 every submode starts from the Boltzmann ensemble, so
    it is the thermal average. At T=0 the exact Lehmann sum (mode="ED",
    submode="ED") starts from every state of the ground manifold below dex
    with equal weight, so the shift is the average of <n|A|n> with those
    same weights. Then the shifted correlator is the connected one,
    C_AA^dag(w) - |<A>|^2 delta(w), exactly. The vev of one ground state
    left |<A>_member|^2 - |<A>_manifold|^2 on the zero energy line
    instead, which depends on the member eigh returned (3.9% of the peak
    on the d5 sextet). A state set with set_gs() or passed as wf0=, and
    every other submode, start from one state, which is what fc.vev reads.
    manifold=True averages every submode over the ground level, and the
    shift with it."""
    T = kwargs.get("T",0.)
    # the thermal sum whatever the state: it reads neither wf0= nor a
    # set_gs() state, and those start from their own state at T=0 only
    if T>0.: return fc.vev(A,mode=mode,T=T)
    if kwargs.get("manifold"):
        from ..dynamicstk.groundlevel import members
        return complex(np.mean([fc.vev(A,mode=mode,wf=wf)
                                for wf in members(fc,mode)]))
    if mode=="ED" and submode=="ED":
        edobj = fc._ed_reader()
        level = edobj.level_blocks() if kwargs.get("wf0") is None else None
        if level is not None:
            from scipy.sparse import csr_matrix
            from ..edtk.edchain import EDOperator
            from ..edtk.dynamics import ground_level
            # the manifold of dynamical_correlator_ED, same default
            states,_ = ground_level(level,kwargs.get("dex",1e-5))
            a = csr_matrix(EDOperator(A,edobj).SO) # A as a matrix
            return complex(sum(np.sum(np.conjugate(u)
                                      *np.asarray(a[idx][:,idx]@u),axis=0)@p
                               for idx,u,_,p in states)) # sum_n p_n <n|A|n>
    if kwargs.get("wf0") is not None:
        return fc.vev(A,mode=mode,wf=kwargs["wf0"])
    return fc.vev(A,mode=mode)


def get_orbital_cotunneling(fc,es=[0.],mode="ED",
                            submode=None,delta=1e-3,
                            iorb=0,
                            **kwargs):
    """Get the orbital cotunneling component of the IETS.

    The operators are MultiOperators, which every backend and every
    submode accept. They used to be built with toMPO(), and then
    `A01 - <A01>` raised TypeError on every DMRG backend, since an MPO
    minus a number is not defined there.

    Each operator is shifted by its average over the initial states of
    the correlator (elastic_average), so the spectrum is the connected
    one. submode=None is "ED" on mode="ED" and "TASK" averaged over the
    ground level on DMRG (resolve_submode)."""
    es = check_energies(es) # only positive energies
    mode,submode,kwargs = resolve_submode(fc,mode,submode,kwargs)

    Cdagup, Cup, Cdagdn, Cdn = fc.Cdagup, fc.Cup, fc.Cdagdn, fc.Cdn

    y_neg, y_pos = 0.,0. # initialize

    norb = len(Cup) # number of orbitals actually present in this chain
    check_iorb(iorb,norb) # sanity check on the requested input orbital
    for iorbj in range(norb): # loop over output orbitals
        if iorb==iorbj: continue # skip this iteration
        for Op1 in [Cdagup[iorb],Cdagdn[iorb]]: # loop over input orbital
            for Op2 in [Cup[iorbj],Cdn[iorbj]]: # loop over output orbital
                A01 = Op1*Op2 # in and out
                A01 = A01 - elastic_average(fc,A01,mode,submode,kwargs)
                T01 = (A01,A01.get_dagger()) # positive bias operator
                T10 = (A01.get_dagger(),A01) # negative bias operator
                x_pos,ypt = fc.get_dynamical_correlator(name=T01,
                                                        mode=mode,submode=submode,es=es,delta=delta,**kwargs)
                x_neg,ynt = fc.get_dynamical_correlator(name=T10,
                                                        mode=mode,submode=submode,es=es,delta=delta,**kwargs)
                y_pos = y_pos + ypt # add contribution
                y_neg = y_neg + ynt # add contribution
        
    x_neg = -x_neg # invert values
    
    # Sort values for negative energies
    sorted_indices_neg = np.argsort(x_neg)
    x_neg = x_neg[sorted_indices_neg]
    y_neg = y_neg[sorted_indices_neg]
    
    # Combine positive and negative
    x_combined = np.concatenate([x_neg, x_pos]) 
    y_combined = np.concatenate([y_neg, y_pos])
    
    return x_combined, y_combined    


def get_spinflip(fc,es=[0.],mode="ED",submode=None,delta=1e-3,
                 iorb=0, # orbital for the spin flip
                 **kwargs,
                 ):
    """Get the spin flip excitations, the connected correlator of the
    spin of orbital iorb: each S_a is shifted by its average over the
    initial states of the correlator (elastic_average). submode=None is
    "ED" on mode="ED" and "TASK" averaged over the ground level on DMRG
    (resolve_submode)."""
    es = check_energies(es) # only positive energies
    mode,submode,kwargs = resolve_submode(fc,mode,submode,kwargs)
    ne=len(es) # number of energies
 
    check_iorb(iorb,len(fc.Sx)) # sanity check on the requested orbital
    Sis = [fc.Sx[iorb],fc.Sy[iorb],fc.Sz[iorb]] # spin operators in the input orbital
    y_sum = 0. # initialize
    for Si in Sis: # loop over spin operators
        c = elastic_average(fc,Si,mode,submode,kwargs) # elastic part
        name = (Si - c, Si - c) # correlator to compute
        x, y = fc.get_dynamical_correlator(delta=delta, name=name, 
                es=es,mode=mode,submode=submode,**kwargs)
        y_sum = y_sum + y # add contribution
    
    # add the negative energies
    y_neg = y_sum
    x_neg = -x
    
    sorted_indices_neg = np.argsort(x_neg)
    x_neg = x_neg[sorted_indices_neg]
    y_neg = y_neg[sorted_indices_neg]
    y_accum = np.concatenate([y_neg, y_sum])
    
    x_array = np.concatenate([x_neg,x])
    
    return x_array, y_accum
