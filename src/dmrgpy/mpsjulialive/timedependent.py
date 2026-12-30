import numpy as np

from .. import operatornames
from .. import multioperator
from .. timedependent import _is_tebd_nn_error
from ..multioperatortk.staticoperator import symbolic
from .mpo import MPO, text_mpo


def _tebd_or_tdvp(self,tebd_call,tdvp_call):
    """timedependent._tebd_or_tdvp on this backend: TEBD, and TDVP when
    tebd.jl rejects a Hamiltonian that is not nearest-neighbour, silently
    for tevol_method="AUTO" and with a warning for "TEBD". A `error(...)` of
    Julia is a JuliaError whatever raised it, so the text is checked
    (_is_tebd_nn_error) and any other failure goes through."""
    from juliacall import JuliaError
    from ..timedependent import _warn_tebd_switch
    try:
        return tebd_call()
    except JuliaError as exc:
        if not _is_tebd_nn_error(exc): raise
    _warn_tebd_switch(self,"with a coupling beyond first neighbors")
    return tdvp_call()


def _check_tevol_method(self,methods=("TDVP","TDVP_GSE")):
    """This backend implements self.tevol_method in `methods` only for
    whichever operation is calling this (default: ("TDVP","TDVP_GSE"), the
    set advance_complex_time_step supports; evolution_dmrg_DC/
    evolve_and_measure_dmrg below pass a wider set that also includes
    "TEBD" -- TDZ/complex-time evolution has no TEBD counterpart on any
    backend, see tdz.py's own _advance_complex_time_step, which never
    branches on "TEBD" either). Raised rather than silently falling back to
    plain TDVP: a caller who set tevol_method="TEBD" asked for a specific
    integrator, and quietly running a different one would make a
    backend-comparison script silently compare the wrong things."""
    if self.tevol_method not in methods:
        raise NotImplementedError(
            "itensor_version='julia_live' implements tevol_method "
            +", ".join(repr(m) for m in methods)+" for this operation "
            "(got "+repr(self.tevol_method)+")")


def _start_kwargs(self,h,dt):
    """The keywords of tdvp.jl's and cbe.jl's loops that expand the start
    before its first steps, and before later ones while a bond stays closed,
    when a term of h skips a site and a bond of the start is below full, as
    v3 and "python" do (timedependent.StartExpansion, start_rule in
    tdvp.jl); none for a chain of one-site and neighbour terms."""
    from .. import timedependent as td
    if not td._skips_a_site(h): return {}
    from ..vevtk.mettsvev import GSE_ORDER
    from .juliasession import Main, jlconvert
    rule = td.StartExpansion(self,h,dt,self.tevol_method)
    phase = rule.unit*abs(dt) # that of one step
    early = int(np.ceil(td.START_OPEN_PHASE/phase)) if phase>0. else 0
    return dict(gse_steps=int(td.START_GSE_STEPS),gse_order=int(GSE_ORDER),
                gse_cutoff=float(td.START_GSE_CUTOFF),
                gse_bonds=jlconvert(Main.Vector[Main.Int],
                                    sorted(int(b) for b in rule.bonds)),
                gse_open=int(td.START_OPEN_STATES),
                gse_every=int(rule.every),gse_early=early)


def warn_refused_expansions(route,stacklevel=4):
    """Warn once when tdvp.jl's start_expand refused an expansion in the
    call that just returned"""
    import types
    from .juliasession import Main as Mainjl
    from ..pyitensor.gse import warn_session_rejections
    warn_session_rejections(types.SimpleNamespace(take_gse_rejections=
            lambda: int(Mainjl.take_refused_expansions())),route,
            stacklevel=stacklevel)


def start_below_full(self,wf):
    """Whether some bond of wf is below its full dimension at self.maxm"""
    from .juliasession import Main as Mainjl
    return bool(Mainjl.some_bond_below_full(wf.jlmps,int(self.maxm)))


def expand_start(self,Hop,wf,route):
    """wf after one global subspace expansion (tdvp.jl's start_expand), the
    same state with the directions the MPO Hop opens next; for the loops
    that step from Python"""
    from .. import timedependent as td
    from ..vevtk.mettsvev import GSE_ORDER
    from .juliasession import Main as Mainjl
    from .mps import MPS
    psi = Mainjl.start_expand(Hop.jlmpo,wf.jlmps,int(GSE_ORDER),
            float(td.START_GSE_CUTOFF),int(self.maxm))
    warn_refused_expansions(route,stacklevel=5)
    return MPS(psi,MBO=self)


def mps_stepper(self,Hop,h,dt,wf,route,hermitian=False):
    """biorthogonalevolution.mps_stepper on this backend: step(psi) =
    e^{-i dt h}|psi> by one step of two-site TDVP, the change of the norm
    kept, with the expansions that a start of small bonds needs"""
    from .juliasession import Main as Mainjl
    from .mps import MPS
    maxm = int(self.maxm)
    start = _start_kwargs(self,h,dt)
    start.pop("gse_cutoff",None) # that of expand_start
    rule = Mainjl.start_rule(wf.jlmps,maxm,**start)
    at = [0]
    def step(psi):
        at[0] += 1
        if Mainjl.seval("start_due!")(rule,at[0],psi.jlmps):
            psi = expand_start(self,Hop,psi,route)
        return MPS(Mainjl.tdvp_step(Hop.jlmpo,psi.jlmps,dt,self.cutoff,maxm,
                                    herm=bool(hermitian)),MBO=self)
    return step


def evolution_dmrg_DC(self,name="XX",nt=10000,dt=0.1,**kwargs):
    """Real-time quench dynamical correlator on the Julia backend, via
    native TDVP (mpsjulialive/tdvp.jl's quench_tdvp -- the whole nt-step
    trajectory runs in one Julia call, same design as kpm.jl), its one-site
    + global-subspace-expansion variant (quench_tdvp_gse) when
    self.tevol_method=="TDVP_GSE", or 2nd-order-Trotter TEBD
    (mpsjulialive/tebd.jl's quench_tebd) when self.tevol_method=="TEBD"
    (which falls back to plain "TDVP" -- via _tebd_or_tdvp() above -- if
    tebd.jl rejects self.hamiltonian for not being nearest-neighbor, with a
    warning unless self.tevol_method=="AUTO"). Mirrors
    timedependent.py::evolution_dmrg_DC's TDVP/TDVP_GSE/TEBD/AUTO
    branches (itensor_version=3/"python"); the legacy MPO-Taylor path has
    no julia_live implementation at all."""
    _check_tevol_method(self,methods=("TDVP","TDVP_GSE","TDVP_CBE","TEBD","AUTO"))
    name = operatornames.str2MO(self,name,
            require_symbolic_for="submode='TD' on julia_live",**kwargs)
    name[0] = name[0].get_dagger()
    A,B = name[0],name[1]
    wf0 = self.get_gs() # also sets self.e0
    H = symbolic(self.hamiltonian)
    # shift H by the ground-state energy so psi1's trivial overall phase
    # exp(-i*e0*t) cancels in the <psi2|psi1(t)> correlator, mirroring
    # pyitensor.chain.Chain.quench_tdvp()/quench()
    Hshift_MO = H-self.e0*multioperator.identity()
    herm = bool(self.is_hermitian(H)) # Lanczos or Arnoldi, see tdvp.jl
    start = _start_kwargs(self,H,dt) # the expansion of the start
    A1 = MPO(A,MBO=self)
    A2 = MPO(B,MBO=self)
    from .juliasession import Main as Mainjl, to_julia_strvec
    if _annihilates(A,A1,wf0) or _annihilates(B,A2,wf0):
        return dt*np.arange(int(nt)),np.zeros(int(nt),dtype=np.complex128)
    if self.tevol_method in ("TEBD","AUTO"):
        # text_mpo() (mpo.py, shared with the MPO path) serializes the
        # *raw*, non-Jordan-Wigner-dressed term list ("C"/"Cdag" names) --
        # exactly what tebd.jl's read_terms()/resolve_term() need, and the
        # only form real ITensors.jl's builtin "Fermion" site type
        # understands natively (see tebd.jl's own header comment).
        hlines = to_julia_strvec(text_mpo(Hshift_MO))
        correlator,_wf = _tebd_or_tdvp(self,
                lambda: Mainjl.quench_tebd(hlines,self.jlsites,
                    A1.jlmpo,A2.jlmpo,wf0.jlmps,int(nt),dt,self.cutoff,self.maxm),
                lambda: Mainjl.quench_tdvp(MPO(Hshift_MO,MBO=self).jlmpo,
                    A1.jlmpo,A2.jlmpo,wf0.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    herm=herm,**start))
    else:
        Hshift = MPO(Hshift_MO,MBO=self)
        if self.tevol_method=="TDVP_GSE":
            correlator,_wf = Mainjl.quench_tdvp_gse(Hshift.jlmpo,
                    A1.jlmpo,A2.jlmpo,wf0.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    int(self.tdvp_gse_sweeps),int(self.tdvp_gse_krylov_order),
                    self.tdvp_gse_cutoff,herm=herm)
        elif self.tevol_method=="TDVP_CBE": # cbe.jl
            correlator,_wf = Mainjl.quench_tdvp_cbe(Hshift.jlmpo,
                    A1.jlmpo,A2.jlmpo,wf0.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    float(self.cbe_delta),**start)
        else:
            correlator,_wf = Mainjl.quench_tdvp(Hshift.jlmpo,
                    A1.jlmpo,A2.jlmpo,wf0.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    herm=herm,**start)
    warn_refused_expansions(self.tevol_method)
    if getattr(self,"_quench_ends",None) is not None: # evolution_DC asks
        from .session import Session
        self._quench_ends = (Session(self).apply_pure_operator(A1.jlmpo,
                wf0.jlmps),_wf)
    cs = np.array(correlator)
    ts = np.array([dt*ii for ii in range(int(nt))])
    return ts,cs.real-1j*cs.imag


def _annihilates(A,Aop,wf):
    """Whether the operator A, with the MPO Aop, gives zero on wf, as C on an
    empty chain. The loops cannot restore the norm of such a state."""
    from .juliasession import Main as Mainjl
    from ..groundstate import coefficient_scale
    size,const = coefficient_scale(A)
    return not (float(Mainjl.applied_norm2(Aop.jlmpo,wf.jlmps))
                > 1e-28*(size+abs(const))**2)


def with_session(self):
    """The chain with the object that stands for its session (session.py) as
    its _session, for the functions of timedependent.py that read it there"""
    from .session import Session
    out = self._same_attributes()
    out._session = Session(out)
    return out


def evolve_session(self,h,wf,nt,dt,operator):
    """timedependent._evolve_session on this backend: (values, final state)
    of nt steps from the Julia MPS wf"""
    from .mps import MPS
    _,values,last = evolve_and_measure_dmrg(self,operator=operator,nt=nt,h=h,
            dt=dt,wf=MPS(wf,MBO=self),return_wf=True)
    return values,last.jlmps


def evolve_and_measure(self,operator=None,nt=1000,h=None,dt=1e-2,wf=None,
        return_wf=False,info=False):
    """timedependent.evolve_and_measure_dmrg on this backend, for one operator
    or a list, for an h or a function h(t), with its certificate. A list takes
    one evolution per operator, and an h(t) one step at a time."""
    from .. import timedependent as td
    from .mps import MPS
    if wf is None: wf = self.get_gs()
    many = isinstance(operator,(list,tuple))
    ops = list(operator) if many else [operator]
    if h is None: h = self.hamiltonian
    nt,scan,check = int(nt),None,dict(td.EXACT_EVOLUTION)
    if wf.dot(wf)==0.: # a zero state stays zero
        values,last = np.zeros((nt,len(ops)),dtype=np.complex128),wf.copy()
    else:
        if td.driven_hamiltonian(h):
            Ms = [MPO(O,MBO=self) for O in ops]
            def read(psi):
                psi = MPS(psi,MBO=self)
                return [complex(psi.aMb(M,psi)) for M in Ms]
            scan = td._DriveScan(h,nt,dt)
            values,last = td._evolve_driven(with_session(self),h,wf.jlmps,nt,
                                            dt,read,scan.keep)
        else:
            h = symbolic(h)
            runs = [evolve_session(self,h,wf.jlmps,nt,dt,O) for O in ops]
            values,last = np.array([r[0] for r in runs]).T,runs[0][1]
        check = td._check_evolution(self,h,wf.jlmps,last,nt,dt,
                                    "real-time evolution",scan)
        last = MPS(last,MBO=self)
    values = np.array(values,dtype=np.complex128).reshape(nt,len(ops))
    out = (dt*np.arange(nt),values if many else values[:,0])
    if return_wf: out += (last,)
    if info: out += (check,)
    return out


def evolve_and_measure_dmrg(self,operator=None,nt=1000,h=None,
        dt=1e-2,wf=None,return_wf=False):
    """Real-time evolution + measurement on the Julia backend, via native
    TDVP (mpsjulialive/tdvp.jl's evolve_and_measure_tdvp), its one-site
    + global-subspace-expansion variant (evolve_and_measure_tdvp_gse) when
    self.tevol_method=="TDVP_GSE", or 2nd-order-Trotter TEBD
    (mpsjulialive/tebd.jl's evolve_and_measure_tebd) when
    self.tevol_method=="TEBD" or "AUTO" (which falls back to plain "TDVP" --
    via _tebd_or_tdvp() above -- if tebd.jl rejects `h` for not being
    nearest-neighbor). Mirrors timedependent.py::evolve_and_measure_dmrg's
    TDVP/TDVP_GSE/TEBD/AUTO branches, for one operator and no certificate."""
    _check_tevol_method(self,methods=("TDVP","TDVP_GSE","TDVP_CBE","TEBD","AUTO"))
    h = symbolic(self.hamiltonian if h is None else h) # Hamiltonian
    # the chain's ground state, solved if needed, as on the session
    # backends (timedependent.py); self.wf0 is None on a fresh chain. An
    # explicit wf= is evolved as given.
    if wf is None: wf = self.get_gs()
    herm = bool(self.is_hermitian(h)) # Lanczos or Arnoldi, see tdvp.jl
    start = _start_kwargs(self,h,dt) # the expansion of the start
    Aop = MPO(operator,MBO=self)
    from .juliasession import Main as Mainjl, to_julia_strvec
    if self.tevol_method in ("TEBD","AUTO"):
        hlines = to_julia_strvec(text_mpo(h))
        correlator,wf_final_jl = _tebd_or_tdvp(self,
                lambda: Mainjl.evolve_and_measure_tebd(hlines,
                    self.jlsites,Aop.jlmpo,wf.jlmps,int(nt),dt,self.cutoff,
                    self.maxm),
                lambda: Mainjl.evolve_and_measure_tdvp(MPO(h,MBO=self).jlmpo,
                    Aop.jlmpo,wf.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    herm=herm,**start))
    else:
        Hop = MPO(h,MBO=self)
        if self.tevol_method=="TDVP_GSE":
            correlator,wf_final_jl = Mainjl.evolve_and_measure_tdvp_gse(
                    Hop.jlmpo,Aop.jlmpo,wf.jlmps,int(nt),dt,self.cutoff,
                    self.maxm,int(self.tdvp_gse_sweeps),
                    int(self.tdvp_gse_krylov_order),self.tdvp_gse_cutoff,
                    herm=herm)
        elif self.tevol_method=="TDVP_CBE": # cbe.jl
            correlator,wf_final_jl = Mainjl.evolve_and_measure_tdvp_cbe(
                    Hop.jlmpo,Aop.jlmpo,wf.jlmps,int(nt),dt,self.cutoff,
                    self.maxm,float(self.cbe_delta),**start)
        else:
            correlator,wf_final_jl = Mainjl.evolve_and_measure_tdvp(Hop.jlmpo,
                    Aop.jlmpo,wf.jlmps,int(nt),dt,self.cutoff,self.maxm,
                    herm=herm,**start)
    warn_refused_expansions(self.tevol_method)
    # <psi(t)|O|psi(t)> as measured, not conjugated, like
    # timedependent.py::evolve_and_measure_dmrg (see its docstring);
    # evolution_dmrg_DC above keeps its conjugation, which is the
    # correlator convention and not an expectation value
    cs = np.array(correlator)
    ts = np.array([dt*ii for ii in range(int(nt))])
    if return_wf:
        from .mps import MPS
        wf_final = MPS(wf_final_jl,MBO=self)
        return ts,cs,wf_final
    return ts,cs


def advance_complex_time_step(self,Hop,wf,dz,do_gse=False):
    """One complex-time TDVP step exp(-i*dz*Hop) on the Julia backend --
    used by tdz.py's submode="TDZ" (arXiv:2311.10909). Reuses
    tdvp.jl's tdvp_step completely unchanged: -im*dz is already the
    correct generalization for a complex dz (real dt, used by
    evolve_and_measure_tdvp/quench_tdvp above, is just the dz.imag==0
    special case) -- Julia's `-im*dz` doesn't care whether dz is real or
    complex.

    Honors self.tevol_method exactly as the two real-time entry points
    above do, via the same _check_tevol_method: "TDVP_GSE" runs one-site
    TDVP with (when do_gse) a preceding global subspace expansion,
    mirroring tdz.py's own generic TDVP_GSE branch, and "TEBD"/"MPO"
    raise. Before this, tdz.py's julia_live branch returned here
    unconditionally and silently ran two-site TDVP whatever
    self.tevol_method said -- so on one and the same chain
    submode="TDZ" and evolve_and_measure() disagreed about which
    integrator "TDVP_GSE" meant, and "TEBD" raised for one and quietly
    ran TDVP for the other. self.tevol_method="AUTO" is accepted here too
    and reduces to plain "TDVP" (the else branch below already treats
    anything other than "TDVP_GSE" that way) -- TDZ has no TEBD
    counterpart to try first, see tdz.py's own docstring for why."""
    _check_tevol_method(self,methods=("TDVP","TDVP_GSE","TDVP_CBE","AUTO"))
    from .juliasession import Main as Mainjl
    from .mps import MPS
    if self.tevol_method=="TDVP_CBE": # cbe.jl, expanding at every step
        psi = Mainjl.tdvp_cbe_step(Hop.jlmpo,wf.jlmps,dz,self.cutoff,
                self.maxm,delta=float(self.cbe_delta))
    elif self.tevol_method=="TDVP_GSE":
        psi = wf.jlmps
        if do_gse:
            psi = Mainjl.start_expand(Hop.jlmpo,psi,
                    int(self.tdvp_gse_krylov_order),self.tdvp_gse_cutoff,
                    self.maxm)
        psi = Mainjl.tdvp_step_onesite(Hop.jlmpo,psi,dz,self.cutoff,self.maxm)
    else:
        psi = Mainjl.tdvp_step(Hop.jlmpo,wf.jlmps,dz,self.cutoff,self.maxm)
    return MPS(psi,MBO=self)
