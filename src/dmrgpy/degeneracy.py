import warnings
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



# The window of get_gs_degeneracy, relative to the energy scale per site
# of H (level_scale), and the most levels it asks for by default.
DEGENERACY_TOL = 1e-3
DEGENERACY_NMAX = 32


def level_scale(self):
    """The energy scale the degeneracy window is relative to: the energy
    scale of H of the sweep check (groundstate.energy_scale, the sum of
    the magnitudes of its coefficients, constants left out), divided by
    the number of sites. That is the energy of one local term, which does
    not grow with the length, while the gaps of a chain shrink with it;
    a window proportional to the whole scale would count the lowest
    excitations of a long chain as degenerate."""
    from .groundstate import energy_scale
    return energy_scale(self)/max(int(getattr(self,"ns",1)),1)


def _level_accuracy(self,mode,nlev):
    """How well the levels of the last get_excited are known: 0 on ED,
    and on the Hermitian DMRG route the largest sqrt(<H^2>-<H>^2) of the
    states it returned (excited.get_excited_states_dmrg stores them),
    which bounds the distance of each energy to an eigenvalue of H. None
    when the route keeps no such number (a non-Hermitian H, whose
    Arnoldi residuals are judged by get_excited itself)."""
    if self.get_mode(mode=mode)=="ED": return 0.0
    var = getattr(self,"excited_variances",None)
    if var is None or len(var)==0: return None
    return float(np.sqrt(np.max(np.abs(np.asarray(var)[:max(nlev,1)]))))


def gs_degeneracy_simple(self,dmode="real",tol=DEGENERACY_TOL,
        nmax=DEGENERACY_NMAX,n=1,**kwargs):
    """The degeneracy of the ground level, from the lowest levels of
    get_excited: g = sum_i exp(-(d_i/w)^4), with d_i = |E_i - E_0| for
    dmode="real" (real parts, the order of the levels of a non-Hermitian
    H) and the distance in the complex plane for dmode="complex".

    The width is w = max(tol*s, a): s is the energy scale per site of H
    (level_scale), so the count does not change when H is multiplied by a
    number or shifted by a constant, and a is the accuracy of the levels
    (_level_accuracy: 0 on ED, the largest sqrt of the energy variance of
    the DMRG states). A level within about w/2 counts as one, and one
    beyond 2w as zero; a count far from an integer means a level sits at
    the edge of the window, and warns naming tol. When a is above
    tol*s and the wider window changes the count, the levels are not
    known well enough for the window asked and the count warns naming
    maxm and nsweeps.

    The search asks for n+2 levels and doubles the request while every
    level found is inside the window, up to nmax levels (and the dimension
    of the space); a ground level with at least nmax members warns
    naming nmax."""
    if "delta" in kwargs:
        raise TypeError("get_gs_degeneracy: delta= is replaced by tol=, the "
                "window relative to the energy scale per site of H (default "
                "%g)"%DEGENERACY_TOL)
    if dmode not in ("real","complex"):
        raise ValueError("Unknown dmode %s" % (dmode,))
    if not (tol>0.0):
        raise ValueError("get_gs_degeneracy: tol must be positive, got %r"
                         % (tol,))
    from .excited import space_dimension
    mode = kwargs.get("mode","DMRG")
    dim = space_dimension(self,mode=mode)
    cap = int(nmax) if dim is None else min(int(nmax),dim)
    window = tol*level_scale(self)
    nreq = min(n+2,cap)
    while True:
        self.excited_variances = None
        es = np.asarray(self.get_excited(n=nreq,**kwargs))
        esre = es.real
        ind = int(np.argmin(esre))
        if dmode=="real": des = np.abs(esre-esre[ind])
        else: des = np.abs(es-es[ind])
        acc = _level_accuracy(self,mode,len(es))
        w = window if acc is None else max(window,acc)
        deg = float(np.sum(np.exp(-(des/w)**4)))
        # a level beyond 2w of the real part closes the count: every
        # level after it lies further away in both modes
        if np.max(np.abs(esre-esre[ind]))>2.0*w: break
        if len(es)>=cap:
            if dim is None or cap<dim:
                warnings.warn("get_gs_degeneracy: all %d levels found lie "
                    "within the window %.3g of E0, so the degeneracy is at "
                    "least %d; raise nmax (now %d) to count further"
                    % (len(es),w,len(es),int(nmax)),RuntimeWarning,
                    stacklevel=3)
            break
        nreq = min(2*nreq,cap)
    deg0 = float(np.sum(np.exp(-(des/window)**4))) # the bare window
    if acc is not None and acc>window and abs(deg-deg0)>0.05:
        warnings.warn("get_gs_degeneracy: the levels are known to %.3g "
            "(sqrt of the largest energy variance), above the window "
            "tol*scale = %.3g, and the count is %.4f with the wider window "
            "against %.4f with the bare one; raise maxm or nsweeps for a "
            "sharper count" % (acc,window,deg,deg0),
            RuntimeWarning,stacklevel=3)
    if abs(deg-round(deg))>0.05:
        warnings.warn("get_gs_degeneracy: the count %.4f is not close to an "
            "integer, a level sits at the edge of the window %.3g (tol=%g "
            "of the energy scale per site %.3g); change tol to place it"
            % (deg,w,tol,level_scale(self)),RuntimeWarning,stacklevel=3)
    return deg # return the degeneracy





def eigenvalue_degeneracy(self,A,e,n=3,emode="real",delta=1e-2):
    """Given an operator and a certain eigenvalue, estimate
    what is the degeneracy: sum_i exp(-(d_i/delta)^4), with d_i the
    distance of the real parts to the level found nearest the target e,
    so a level within about delta/2 counts as one and one beyond 2*delta
    as zero.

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
            e0 = es[np.argmin(np.abs(es-e))].real # the level of the target
            des = np.abs(es.real-e0) # distance to that level
        else: raise ValueError("Unknown emode %s" % (emode,))
        deg = np.sum(np.exp(-(des/delta)**4)) # return degeneracy
        if deg<n: break # consider it done
        n = n + 1 # add one
    return deg







def pole_eigenvalue_degeneracy(self,A,e,delta=1e-1,**kwargs):
    """Compute the degeneracy of an eigenvalue using Cauchy's theorem:
    the number of eigenvalues inside the circle of radius delta around e.
    A level at distance x from e, outside the circle, adds an error of
    about (delta/x)^20. In a conserved sector the levels are those of the
    sector."""
    B = A - e # shift to the origin, so that the poles are there
    # angles around the origin; the end point is the first one again
    thetas = np.linspace(0.,1.,20,endpoint=False)
    zs = delta*np.exp(1j*2*np.pi*thetas) # complex number
    fs = [self.inverse_trace(B-z,delta=1e-3,**kwargs) for z in zs] # function
    # the dimension of the space the trace is averaged over
    if kwargs.get("mode","ED")=="ED": dim = self.toMPO(B,mode="ED").SO.shape[0]
    else:
        from .excited import sector_dimension
        dim = sector_dimension(self) # None without a conserved sector
        if dim is None: dim = np.exp(self.get_logdimension())
    fs = np.array(fs) # convert to array
    intz = np.sum(fs*zs)/len(fs) # integral
    pole = -intz # compute pole
    pole = pole*dim # return the value of the pole
    return pole





