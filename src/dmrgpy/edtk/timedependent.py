import numpy as np
from scipy.sparse import linalg as slg
from scipy.sparse import identity,csr_matrix
from .tdtk import evolve # evolve the wavefunction
from . import tdtk
from .. import multioperator
from .edchain import State

def evolution_ABC(self,h,A=None,B=None,C=None,wf=None,nt=100,dt=0.01,
        return_wf=False):
    """<wf|C^dagger U(t)^dagger B U(t) A|wf> on the ts grid, with the
    Schrodinger propagator U(t) = e^{-iHt}: A|wf> and C|wf> are both
    evolved forward in time and B is measured between them, so with
    A = C = identity this is <psi(t)|B|psi(t)>, psi(t) = e^{-iHt}|wf>,
    what every DMRG backend's evolve_and_measure returns.

    Both states are advanced with evolve(..., -Hop, ...), because
    tdtk.evolve integrates dpsi/dt = +i*h@psi, i.e. it applies e^{+iht}.
    That sign is what evolution_DC below is built on (its e^{-i w t}
    Fourier kernel needs the e^{+iHt} series), so it stays as it is and
    the minus goes here. This function used to pass Hop itself, so it
    returned the time-reversed trajectory <psi(-t)|B|psi(-t)>, which a
    real Hamiltonian, a real start and a real observable cannot tell
    apart from the forward one, and which is why no ED-versus-DMRG test
    saw it: Larmor precession under B*sum Sz from a +x start came out as
    <Sy_0>(t=1) = -0.4207 against the closed form +sin(1)/2 = +0.4207,
    and one fermion on a 3-site ring with flux pi/6 went round the wrong
    way, <N_1>(t=1.5) = 0.1024 against 0.8413 (2026-09-24b audit,
    finding 9).

    B may be a list, and the series then has one column per operator.
    return_wf=True also returns the state U(nt*dt) A|wf>, as on DMRG."""
    nt = int(nt)
    Aop = self.MO2matrix(A) # get operator
    many = isinstance(B,(list,tuple))
    Bops = [self.MO2matrix(x) for x in (B if many else [B])] # get operators
    Cop = self.MO2matrix(C) # get operator
    ts = np.array([dt*ii for ii in range(nt)]) # times
    from ..timedependent import driven_hamiltonian
    driven = driven_hamiltonian(h)
    if not driven: Hop = self.MO2matrix(h) # get Hamiltonian
    if wf is None: # the cached ground state, see evolution_DC below
        wf = self.get_gs_array()
    else: # the state provided, refused when it is of another sector
        wf = self.state_vector(wf,"time evolution (wf=)")
    wfA = Aop@wf # apply operator
    # C is A in evolve_and_measure (both the identity) and in evolution_ABA,
    # and then the two states are one: it is evolved once, not twice
    same = C is A
    wfC = wfA if same else Cop@wf # apply operator
    def give(out,final=None):
        out = ts,(out if many else out[:,0])
        if return_wf: # after the last of the nt steps
            if final is None: final = tdtk.stepper(-Hop,dt*nt)(wfA)
            out += (State(np.asarray(final).reshape(-1),self),)
        return out
    if driven:
        return give(*driven_series(self,h,Bops,wfA,wfA if same else wfC,dt,nt,
                                   return_final=True))
    out = _braket_series(Hop,Bops,wfA,wfA if same else wfC,dt,nt)
    if out is not None: return give(out)
    cs = [] # empty list
    # -Hop: evolve() applies e^{+iht}, so this is e^{-iHt}, forward in
    # time (see the docstring); built once, see tdtk.stepper
    step = tdtk.stepper(-Hop,dt)
    # the state of a non-Hermitian H keeps the norm it starts with, as on
    # DMRG: <O> is the average along the no-jump trajectory
    from ..algebra import algebra
    norm0 = np.linalg.norm(wfA)
    keep = same and norm0>0. and not algebra.is_hermitian(Hop)
    for it in range(nt): # loop
        # Measure *before* evolving, so cs[k] is the t=k*dt value and lines
        # up with the ts grid built above -- same fix, and same reason, as
        # evolution_DC() below and the DMRG backends' own copies of this
        # loop (see timedependent.py's evolution_dmrg_DC()). This function
        # backs evolve_and_measure()/evolution_ABA() on the ED side, which
        # tests/test_time_evolution.py compares directly against the DMRG
        # backends step by step -- so it has to use the identical
        # convention or every such comparison is off by one step.
        c = [np.conjugate(wfC)@Bop@wfA for Bop in Bops] # compute braket
        cs.append(c) # store values
        wfA = step(wfA) # evolve wavefunction
        if keep: wfA = wfA*(norm0/np.linalg.norm(wfA))
        if same: wfC = wfA
        else: wfC = step(wfC) # evolve wavefunction
    return give(np.array(cs).reshape(nt,len(Bops)),wfA)

# The largest block of _braket_series: the number of steps, the phase R*t
# that they span, and the memory of its vectors.
BLOCK_STEPS,BLOCK_PHASE,BLOCK_BYTES = 64,40.,1<<29


def _braket_series(H,Bops,wa,wc,dt,nt):
    """<wc(t)|B|wa(t)> at t = 0, dt, ..., (nt-1)*dt with w(t) = e^{-iHt} w, one
    column per operator of Bops, for a Hermitian H, or None where the steps of evolution_ABC are taken: a
    non-Hermitian H, the device route, one or two times, an H that is a
    constant, or vectors above BLOCK_BYTES.

    With H = c + R*X, e^{-iHt} w = e^{-ict} sum_k (2-delta_k0) (-i)^k
    J_k(R t) T_k(X) w, and the vectors T_k(X) w do not depend on t. So one
    set of them gives every time of a block of steps, where a call of
    expm_multiply per step starts a new series for a short time. wc may be
    the same array as wa, and then one state is evolved."""
    from scipy.special import jv
    from ..algebra import algebra
    from . import device
    H = csr_matrix(H)
    dim = H.shape[0]
    if nt<3 or dt==0 or np.imag(dt)!=0 or device.on_device(dim) \
            or not algebra.is_hermitian(H): return None
    c,R = device._gershgorin(H)
    if not R>0.: return None
    nb = int(max(1,min(nt-1,BLOCK_STEPS,BLOCK_PHASE//(R*abs(dt)))))
    x = R*abs(dt)*nb
    K = int(np.ceil(x+12.*x**(1./3.)))+30 # as in _series
    if 16*dim*(K+2*nb)>BLOCK_BYTES: return None
    same = wc is wa
    wa = np.asarray(wa,dtype=np.complex128).reshape(-1)
    wc = wa if same else np.asarray(wc,dtype=np.complex128).reshape(-1)
    hr = algebra._real_matrix(H)
    if hr is not None: H = csr_matrix(hr)
    X = csr_matrix((H-c*identity(dim,dtype=H.dtype))/R)
    if hr is None: apply = lambda y: X@y
    else: # the real and the imaginary part as two real columns
        apply = lambda y: (X@y.view(np.float64).reshape(dim,2)
                           ).reshape(-1).view(np.complex128)
    ks,tb = np.arange(K),dt*np.arange(1,nb+1)
    F = jv(ks[None,:],R*tb[:,None])*np.array([1,-1j,-1,1j])[ks%4][None,:]
    F[:,1:] *= 2.
    F *= np.exp(-1j*c*tb)[:,None]
    T = np.empty((K,dim),dtype=np.complex128)
    def block(w): # the nb states that follow w
        T[0] = w
        T[1] = apply(T[0])
        for k in range(2,K): T[k] = 2.*apply(T[k-1])-T[k-2]
        return F@T
    cs = np.empty((nt,len(Bops)),dtype=np.complex128)
    cs[0] = [np.vdot(wc,Bop@wa) for Bop in Bops]
    done = 1
    while done<nt:
        Sa = block(wa)
        Sc = Sa if same else block(wc)
        m = min(nb,nt-done)
        for j,Bop in enumerate(Bops):
            BS = np.asarray(Bop@Sa[:m].T).T
            cs[done:done+m,j] = np.einsum("ij,ij->i",np.conj(Sc[:m]),BS)
        wa,wc = Sa[-1].copy(),Sc[-1].copy()
        done += m
    return cs


class _DrivenMatrix(object):
    """The matrix of h(t) for every t. The coefficients of the terms of h(t)
    span a space of a few dimensions, two for H0 + f(t) V, and only the
    members of a basis of it are built term by term."""
    def __init__(self,ed,h):
        self.ed,self.h = ed,h
        self.keys,self.basis,self.mats = {},[],[]

    def __call__(self,t):
        from ..multioperatortk.staticoperator import symbolic
        ht = symbolic(self.h(t))
        if not isinstance(ht,multioperator.MultiOperator):
            return csr_matrix(self.ed.MO2matrix(ht))
        c = {}
        for coef,ops in ht.to_terms():
            key = self.keys.setdefault(tuple(map(tuple,ops)),len(self.keys))
            c[key] = c.get(key,0.) + complex(coef)
        v = np.zeros(len(self.keys),dtype=np.complex128)
        for k,x in c.items(): v[k] = x
        if self.basis:
            M = np.zeros((len(v),len(self.basis)),dtype=np.complex128)
            for j,b in enumerate(self.basis): M[:len(b),j] = b
            x = np.linalg.lstsq(M,v,rcond=None)[0]
            if np.linalg.norm(M@x-v) <= 1e-13*np.linalg.norm(v):
                return sum(a*m for a,m in zip(x,self.mats))
        m = csr_matrix(self.ed.MO2matrix(ht),dtype=np.complex128)
        self.basis.append(v)
        self.mats.append(m)
        return m


# the change of <O> between n and 2n steps inside dt at which the evolution
# under an h(t) on ED stops, and the largest n
DRIVE_TOL,DRIVE_STEPS = 1e-9,64


def driven_series(self,h,Bops,wa,wc,dt,nt,return_final=False):
    """<wc(t)|B|wa(t)> at t = 0, dt, ... under a Hamiltonian h(t), one column
    per operator of Bops, for vectors or for the columns of matrices. A step
    is the commutator-free Magnus formula of fourth order (Blanes and Moan,
    Appl. Numer. Math. 56, 1519 (2006)), two exponentials of h at its two
    Gauss points, repeated with half the step until the result stands still.
    A state under a non-Hermitian h(t) keeps its norm. return_final=True
    also returns wa after all the nt steps."""
    from ..algebra import algebra
    mat = _DrivenMatrix(self,h)
    same = wc is wa
    wa = np.asarray(wa,dtype=np.complex128)
    wc = wa if same else np.asarray(wc,dtype=np.complex128)
    def series(n):
        d,s3 = dt/n,np.sqrt(3.)
        x,y = wa,wc
        out = np.zeros((nt,len(Bops)),dtype=np.complex128)
        for k in range(nt):
            out[k] = [np.vdot(y,np.asarray(B@x)) for B in Bops]
            for j in range(n if k+1<nt or return_final else 0):
                t = k*dt + j*d
                h1 = mat(t+(0.5-s3/6.)*d)
                h2 = mat(t+(0.5+s3/6.)*d)
                a1,a2 = (3.-2.*s3)/12.,(3.+2.*s3)/12.
                n0 = np.linalg.norm(x)
                for u,v in ((a2,a1),(a1,a2)):
                    g = -1j*d*csr_matrix(u*h1+v*h2)
                    x = slg.expm_multiply(g,x)
                    if not same: y = slg.expm_multiply(g,y)
                if same and n0>0. and not algebra.is_hermitian(h1):
                    x = x*(n0/np.linalg.norm(x))
                if same: y = x
        return out,x
    n = 1
    out = series(n)[0]
    while True:
        new,final = series(2*n)
        n,change = 2*n,np.max(np.abs(new-out)) if nt>0 else 0.
        out = new
        if change <= DRIVE_TOL*max(1.,np.max(np.abs(new)) if nt>0 else 0.):
            return (out,final) if return_final else out
        if n>=DRIVE_STEPS:
            if change > 1e-6*max(1.,np.max(np.abs(new))):
                import warnings
                warnings.warn("evolve_and_measure: the evolution under h(t) "
                        "on ED still changes by %.1e with half the time step; "
                        "use a smaller dt" % change,RuntimeWarning,
                        stacklevel=5)
            return (out,final) if return_final else out


def evolve_and_measure(self,h,operator=None,**kwargs):
    """Evolve and measure"""
    one = multioperator.identity()
    return evolution_ABC(self,h,A=one,B=operator,C=one,**kwargs)

def thermal_evolve_and_measure(self,h,operator,T,nt,dt,A=None,full=None):
    """Tr[rho(0) e^{iht} O e^{-iht}] on the times of evolve_and_measure, with
    rho(0) = e^{-H/T}/Z for H the Hamiltonian of this object. For a Hermitian
    h everything is written in its eigenbasis, where the evolution is one
    phase per matrix element, so there is no error in dt. For any other h the
    trace of e^{-iht} rho(0) e^{ih^dagger t} is kept at its first value.

    With an operator A, rho(0) is A e^{-H/T}/Z A^dagger. When A or O leaves
    the sector of this object, full is the ED object of the whole space,
    where the states of the sector are placed. A list of operators O gives
    one column for each."""
    from ..algebra import algebra
    if not algebra.is_hermitian(self.get_hamiltonian()):
        from . import nhthermal
        return nhthermal.evolve_and_measure(self,h,operator,T,nt,dt,A=A,
                                            full=full)
    (es,vs) = self.get_diagonalized_hamiltonian()
    p = np.exp(-(es-np.min(es))/T) # Boltzmann weights
    p = p/np.sum(p)
    vs = np.asarray(vs)
    if full is not None:
        v = np.zeros((full.sector_dimension(),vs.shape[1]),dtype=vs.dtype)
        v[self._sector_cols] = vs
        self,vs = full,v
    if A is not None: vs = np.asarray(self.MO2matrix(A)@vs)
    ts = dt*np.arange(int(nt))
    from ..timedependent import driven_hamiltonian
    if driven_hamiltonian(h):
        psi = vs*np.sqrt(p) # one column per level of H
        many = isinstance(operator,(list,tuple))
        Os = [self.MO2matrix(x) for x in (operator if many else [operator])]
        out = driven_series(self,h,Os,psi,psi,dt,int(nt))
        return ts,(out if many else out[:,0])
    hm = self.MO2matrix(h)
    if not algebra.ishermitian(hm):
        step = algebra.expm(-1j*dt*hm)
        psi = vs*np.sqrt(p) # one column per level of H
        n0 = np.linalg.norm(psi)
        many = isinstance(operator,(list,tuple))
        Os = [self.MO2matrix(x) for x in (operator if many else [operator])]
        out = np.zeros((len(ts),len(Os)),dtype=np.complex128)
        for k in range(len(ts)):
            out[k] = [np.vdot(psi,np.asarray(O@psi)) for O in Os]
            psi = np.asarray(step@psi)
            n = np.linalg.norm(psi)
            if n>0.: psi = psi*(n0/n)
        return ts,(out if many else out[:,0])
    (e,w) = algebra.eigh(hm)
    w = np.asarray(w)
    r = np.conjugate(w.T)@vs
    rho = (r*p)@np.conjugate(r.T)
    F = np.exp(-1j*np.outer(ts,e))
    def series(x):
        O = np.conjugate(w.T)@(self.MO2matrix(x)@w)
        return np.sum((F@(rho*np.asarray(O).T))*np.conjugate(F),axis=1)
    if isinstance(operator,(list,tuple)):
        return ts,np.array([series(x) for x in operator]).T
    return ts,series(operator)


def thermal_evolution_DC(self,name,T,nt=100,dt=0.01,full=None):
    """Tr[rho A e^{iHt} B e^{-iHt}], rho = e^{-H/T}/Z, on the times of
    evolution_DC, as the sum over the levels n of rho and m of H,

        sum_nm p_n <n|A|m><m|B|n> e^{i(E_m-E_n)t}.

    When A and B leave the sector of this object, full is the ED object of
    the whole space, with the levels m."""
    from ..algebra import algebra
    if not algebra.is_hermitian((full or self).get_hamiltonian()):
        from . import nhthermal
        return nhthermal.evolution_DC(self,name,T,nt=nt,dt=dt,full=full)
    (es,vs) = self.get_diagonalized_hamiltonian()
    es,vs = np.asarray(es),np.asarray(vs)
    p = np.exp(-(es-np.min(es))/T) # Boltzmann weights
    p = p/np.sum(p)
    (e,w) = (es,vs)
    if full is not None:
        (e,w) = full.get_diagonalized_hamiltonian()
        e,w = np.asarray(e),np.asarray(w)
        v = np.zeros((full.sector_dimension(),vs.shape[1]),dtype=vs.dtype)
        v[self._sector_cols] = vs
        self,vs = full,v
    a = np.conjugate(vs.T)@np.asarray(self.MO2matrix(name[0])@w)
    b = np.conjugate(w.T)@np.asarray(self.MO2matrix(name[1])@vs)
    ts = dt*np.arange(int(nt))
    F = np.exp(-1j*np.outer(ts,es))@((p*a.T).T*b.T)
    return ts,np.sum(F*np.exp(1j*np.outer(ts,e)),axis=1)


def evolution_ABA(self,h=None,A=None,B=None,**kwargs):
    """Evolve and measure"""
    return evolution_ABC(self,h,A=A,B=B,C=A,**kwargs)




# evolution_DC takes the whole series of a Hermitian H from one Chebyshev
# expansion. A switch only so that the stepper can be measured against it.
chebyshev_series = True


def _series(H,row,a,dt,nt,e0):
    """row.e^{i(H-e0)t}.a at t = 0, dt, ..., (nt-1)*dt for a Hermitian H.

    With H = c + R*X, the spectrum of X inside [-1,1], the moments
    mu_n = row.T_n(X).a do not depend on t. The Chebyshev coefficients of
    e^{iRtx} are Bessel functions J_n(Rt), which vanish past n = R|t|, so
    about R*max|t| moments give every time to rounding. They are summed on
    the N Chebyshev nodes x_k, with weights from one cosine transform:
    sum_k g_k e^{i(R x_k+c-e0)t}."""
    from scipy.fft import dct
    from ..algebra import algebra
    from .device import _gershgorin
    if nt<1: return np.zeros(0,dtype=np.complex128)
    H = csr_matrix(H)
    c,R = _gershgorin(H)
    if R==0.: g,w = np.array([row@a]),np.array([c-e0]) # H is a constant
    else:
        hr = algebra._real_matrix(H) # real arithmetic where it is exact
        if hr is not None and not np.any(np.imag(a)): H,a = hr,np.real(a)
        X = csr_matrix((H - c*identity(H.shape[0],dtype=H.dtype))/R)
        x = R*abs(dt)*(nt-1)
        N = int(np.ceil(x+12.*x**(1./3.)))+30 # J_n(x) < 1e-16 past it
        mu = np.zeros(N,dtype=np.complex128)
        t0,t1 = a,X@a
        mu[0],mu[1] = row@t0,row@t1
        for k in range(2,N):
            t0,t1 = t1,2.*(X@t1)-t0
            mu[k] = row@t1
        g = (dct(mu.real,type=3)+1j*dct(mu.imag,type=3))/N
        w = R*np.cos(np.pi*(2*np.arange(N)+1)/(2*N))+c-e0
    # t = (m*j+i)*dt, so that only m times of phases are held at once
    m = int(np.ceil(np.sqrt(nt)))
    F = np.exp(1j*dt*np.outer(np.arange(m),w))
    out = [F@(g*np.exp(1j*dt*m*j*w)) for j in range((nt+m-1)//m)]
    return np.concatenate(out)[:nt]


def evolution_DC(self,h=None,name=None,nt=100,dt=0.01,wf0=None,e0=None,**kwargs):
    """Special time evolution for the dynamical correlator.

    The operator convention is the DMRG backends' one (see
    timedependent.evolution_dmrg_DC): the pair (A,B) the caller wrote
    means the density sum_n <GS|A|n><n|B|GS>, so B is the operator that
    acts on the ket and A the one that acts on the bra. This route used
    to read the two the other way round and so returned the correlator
    of the *swapped* pair, C[B,A) -- invisible whenever the two operators
    are the same one, which is every example in the documentation, and
    measured on the 2026-09 audit's own seeded 4-site complex-hopping
    chain (A=Cdag_0, B=C_2) as agreeing with C[B,A] to 3.3e-04 while
    mode="DMRG" agrees with C[A,B] to 2.6e-04, i.e. the two solvers
    computed different quantities under one submode name.

    wf0 is the state the correlator is measured in, an array or a State,
    and defaults to the EDchain's cached ground state, the one the KPM,
    INV, CVM and ROOTN submodes use. The energy origin is the cached
    ground-state energy self.e0 either way, as in those submodes. This
    used to re-solve the ground state with a randomly started eigsh on
    every call and ignore both states it had access to, so on a
    degenerate ground state each call measured a different member of the
    manifold, and a pair that is not provably self-adjoint, whose density
    takes two calls (timedependent.lehmann_density_from_one_sided), got
    its two halves from two different members: the density of no state
    and of no mixture, off the cached-state density by up to 3.4e-01 on a
    peak of 1.8e-01 for (Sp_0,Sm_2) on a 3-site Heisenberg chain
    (2026-09-24 audit, finding 8). On a non-degenerate ground state the
    two constructions agree to ~1e-11. Note the sign of the shift below:
    that eigsh ran on -H, so its eigenvalue was -E_0 and the line read
    H + e0*I; with the cached +E_0 it is H - e0*I.

    e0= overrides the origin with the measured state's own energy, which
    edtk/dynamics.py passes after a set_gs() (2026-09-24c audit, finding
    1); left None it is the cached ground-state energy.

    For a Hermitian H the whole series is one Chebyshev expansion
    (_series); a non-Hermitian H, and the device route, step in time."""
    from ..distribution import refuse_unknown_keywords
    kwargs.pop("restart",None) # of the DMRG evolution
    refuse_unknown_keywords("submode='TD' with mode='ED'",kwargs)
    (A,B) = name[1],name[0] # get the operators, bra first
    Hop = self.MO2matrix(h) # return Hamiltonian
    Aop = self.MO2matrix(A) # return operator
    Bop = self.MO2matrix(B) # return operator
    ts = np.array([dt*ii for ii in range(nt)]) # times
    gs = self.get_gs_array() # cached; this is also what sets self.e0
    if wf0 is None: wf0 = gs
    elif isinstance(wf0,State): # refused when it is of another sector
        wf0 = self.state_vector(wf0,"wf0=")
    wf0 = np.asarray(wf0).reshape(-1)
    if e0 is None: e0 = self.lowest_energy() # +E_0, also after set_gs()
    wf = wf0.copy() # copy wavefunction
    wf = Aop@wf # apply operator
    wfc = np.conjugate(wf0) # conjugate wavefunction
    from ..algebra import algebra
    from . import device
    if chebyshev_series and not device.on_device(Hop.shape[0]) \
            and algebra.is_hermitian(Hop):
        row = np.asarray(wfc@Bop).reshape(-1)
        return ts,_series(Hop,row,np.asarray(wf).reshape(-1),dt,len(ts),e0)
    cs = [] # empty list
    ht = Hop - e0*identity(Hop.shape[0],dtype=np.complex128)
    step = tdtk.stepper(ht,dt) # built once, see tdtk.stepper
    for it in range(nt): # loop
        # Measure *before* evolving, so cs[k] is C(k*dt) and lines up with
        # the ts=[0,dt,...,(nt-1)*dt] grid built above -- see the
        # "measure before evolving" comment on timedependent.py's
        # evolution_dmrg_DC() for why the old evolve-then-measure order was
        # a real bug (it dropped C(0), the largest sample, from the Fourier
        # sum, leaving an O(dt) error in every submode="TD" spectrum). Kept
        # in lockstep with the DMRG backends' own copies of this loop so
        # ED stays a valid cross-check of them.
        c = wfc@Bop@wf # store
        cs.append(c) # store value
        wf = step(wf) # evolve wavefunction
        wf = wf.reshape((wf.shape[0]))
    cs = np.array(cs) # to array
    return ts,cs # return





