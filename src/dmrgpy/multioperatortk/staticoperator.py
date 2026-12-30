# library for immutable operators: they can act over a wavefunction,
# and (see __add__/__sub__/__neg__/__mul__/__truediv__ below) support
# direct-sum/scalar algebra with each other on every MPS backend
# (julia_live through the subclass of mpsjulialive/mpo.py, whose session
# is mpsjulialive/session.py).
# A product of two of them is the operator product, self*v with v acting
# first, as for MultiOperators.

from ..mps import MPS
from ..mpsalgebra import handle_of,session_of,state_of
from copy import copy as _shallow_copy


def _walk(recipe,step):
    """step(node, values of its operands) over the recipe of an operator,
    the operands first and each node once. No recursion, since a sum of
    many operators is as deep as it is long."""
    done = dict()
    stack = [recipe]
    while stack:
        node = stack[-1]
        operands = [x for x in node[1:] if isinstance(x,tuple)]
        todo = [x for x in operands if id(x) not in done]
        if todo: stack.extend(todo)
        else:
            stack.pop()
            if id(node) not in done:
                done[id(node)] = step(node,[done[id(x)] for x in operands])
    return done[id(recipe)]


def _site_stamp(chain):
    """What an MPO handle is tied to: the session, and the site set it had
    (Many_Body_Chain._site_epoch, a conserved sector has its own). On
    julia_live, which has no session, the site set itself."""
    if chain.itensor_version=="julia_live":
        return (chain.jlsites,0)
    return (chain._session,getattr(chain,"_site_epoch",0))


def _truncation(chain):
    """(maxm, cutoff, mpomaxm) as push_sweep_params sends them: what the
    sum (maxm) and the product (mpomaxm) of two MPOs truncate at"""
    from ..mpsalgebra import arithmetic_params
    m,cut = arithmetic_params(chain)
    return m,cut,int(max(m,chain.mpomaxm))


def _build(recipe,chain):
    """The MPO of a recipe on the current sites of a chain. Every step is
    truncated as it was when the operator was made, and not at the present
    maxm: an operator first read in a solve at a small maxm would keep the
    truncation of that solve."""
    from ..mpsalgebra import push_sweep_params,session_of
    s = session_of(chain)
    if s is None:
        raise ValueError("an operator built with toMPO() needs a chain that "
                "runs on an MPS backend, and this chain "
                "has no such session now (itensor_version=%r); build the "
                "operator again with toMPO()" % (chain.itensor_version,))
    def step(node,handles):
        kind = node[0]
        if kind in ("terms","product","sum"): # the steps that truncate
            m,cut,mpom = node[-3:]
            s.set_sweep_params(m,chain.nsweeps,cut,chain.noise)
            s.set_mpomaxm(mpom)
        if kind=="terms": return _build_terms(chain,s,node[1])
        if kind=="product": return s.multiply_operators(*handles)
        if kind=="sum": return s.sum_operators(*handles)
        if kind=="scale": return s.scale_operator(handles[0],node[2])
        if kind=="dagger": return s.hermitian_operator(handles[0])
        raise RuntimeError("unknown step %r of an operator" % (kind,))
    try: return _walk(recipe,step)
    except ValueError:
        # a step leaves the conserved sector, and the whole operator may not
        # (the S^2 of a total spin, whose factors Sx and Sy change Sz): the
        # MPO of all its terms, which refuses one that changes the charge
        if recipe[0]=="terms" or not _in_sector(chain): raise
        return _build_terms(chain,s,_written_out(recipe))
    finally: push_sweep_params(chain) # the chain's own values again


def _in_sector(chain):
    return bool(getattr(chain,"conserved_sector",None))


def _changes_charge(chain,MO):
    """Whether the operator MO moves a charge that the sector of the chain
    fixes, or has no definite one (Sx)"""
    from .charge import multioperator_charge
    q = multioperator_charge(chain,MO,tuple(sorted(chain.conserved_sector)))
    return q is None or any(q)


def _written_out(recipe):
    """The MultiOperator of a recipe, products of sums term by term"""
    def step(node,x):
        kind = node[0]
        if kind=="terms": return node[1]
        if kind=="product": return x[0]*x[1]
        if kind=="sum": return x[0]+x[1]
        if kind=="scale": return node[2]*x[0]
        if kind=="dagger": return x[0].get_dagger()
        raise RuntimeError("unknown step %r of an operator" % (kind,))
    return _walk(recipe,step)


def _build_terms(chain,session,MO):
    """The MPO of a MultiOperator, which julia_live builds from the names
    and the other backends from the terms with their strings"""
    if chain.itensor_version=="julia_live": return session.build_operator(MO)
    return session.build_operator(MO.to_terms())


def _sector_trace(chain,arrays):
    """The trace of an MPO over the product states of the conserved sector
    of the chain, from its site arrays (left link, bra, ket, right link):
    one left environment per charge of the sites passed so far"""
    import numpy as np
    from .charge import chain_sites,moduli
    from ..pyitensor.sites.siteset import wrap
    items = sorted(chain.conserved_sector.items())
    names = tuple(name for name,_ in items)
    mod = moduli(chain,names)
    sites = chain_sites(chain)
    envs = {(0,)*len(names):np.ones((1,),dtype=np.complex128)}
    for i,W in enumerate(arrays,1):
        W,new = np.asarray(W),{}
        for s in range(W.shape[1]):
            dq = sites.state_charge(i,s+1,names)
            for q,v in envs.items():
                k = wrap(tuple(a+b for a,b in zip(q,dq)),mod)
                x = v@W[:,s,s,:]
                new[k] = new[k]+x if k in new else x
        envs = new
    out = envs.get(tuple(int(q) for _,q in items))
    return 0j if out is None else complex(out[0])


def _sector_norm2(chain,arrays):
    """sum_m ||A|m>||^2 over the product states |m> of the conserved sector of
    the chain, from the site arrays of the MPO A, as _sector_trace"""
    import numpy as np
    from .charge import chain_sites,moduli
    from ..pyitensor.sites.siteset import wrap
    items = sorted(chain.conserved_sector.items())
    names = tuple(name for name,_ in items)
    mod = moduli(chain,names)
    sites = chain_sites(chain)
    envs = {(0,)*len(names):np.ones((1,1),dtype=np.complex128)}
    for i,W in enumerate(arrays,1):
        W,new = np.asarray(W),{}
        for s in range(W.shape[2]):
            dq = sites.state_charge(i,s+1,names)
            Ws = W[:,:,s,:]
            for q,v in envs.items():
                k = wrap(tuple(a+b for a,b in zip(q,dq)),mod)
                x = np.tensordot(np.tensordot(v,Ws,axes=(1,0)),np.conj(Ws),
                                 axes=((0,1),(0,1))).T
                new[k] = new[k]+x if k in new else x
        envs = new
    out = envs.get(tuple(int(q) for _,q in items))
    return 0. if out is None else float(out[0,0].real)


def symbolic(h):
    """h as a MultiOperator, also when it is an MPO of toMPO(). For a route
    that reads the terms of H or shifts H by a number."""
    return h.multioperator() if isinstance(h,StaticOperator) else h


class StaticOperator():
    """An already-built MPO. Next to its handle it carries
    coefficient_scale, a bound on the spectral range of its non-constant
    part, and constant, its constant part: for one built from a
    MultiOperator they are that operator's sum of the magnitudes of the
    non-constant coefficients and its constant terms
    (groundstate.coefficient_scale), and the algebra below propagates
    them, so that the sweep check of an H set as an MPO
    (groundstate.energy_scale) is relative to the same scale as the same H
    written as a MultiOperator. None when the origin is unknown.

    The handle is tied to the site indices of one session, so the operator
    also keeps its recipe, the MultiOperators and the algebra it was made
    with (nested tuples, with no handle in them; a step that truncates ends
    in its maxm, cutoff and mpomaxm). From it the MPO is built
    again when the chain has other sites, after a change of backend or of
    conserved sector (cpp_handle), and for another chain with the same
    site list, such as a copy (on_chain)."""
    def __init__(self,MO,MBO):
        """Init, takes as input a multioperator and the MBO"""
        from ..groundstate import coefficient_scale
        self.MBO = MBO # store the many-body object
        self._handle,self._stamp = None,(None,None)
        try:
            self._handle = _build_terms(MBO,session_of(MBO),MO)
            self._stamp = _site_stamp(MBO)
        except ValueError:
            # in a sector this may be a factor of an operator that keeps the
            # charge; read alone it is refused (cpp_handle)
            if not _in_sector(MBO) or not _changes_charge(MBO,MO): raise
        self._recipe = ("terms",MO)+_truncation(MBO)
        self.coefficient_scale,self.constant = coefficient_scale(MO)
    def _with(self,step,operands,scale,constant,recipe):
        """The operator of one more step, step(session,*handles). In a sector
        an operand may have no MPO of its own; then this one is built when it
        is read (cpp_handle), from its recipe."""
        out = self.copy()
        try: handles = [x.cpp_handle for x in operands]
        except ValueError:
            if not _in_sector(self.MBO): raise
            out._handle,out._stamp = None,(None,None)
        else:
            from ..mpsalgebra import push_sweep_params
            # the session truncates at the values it was last sent, so send
            # the chain's: the product cuts at mpomaxm, the sum at maxm
            push_sweep_params(self.MBO)
            out._handle = step(session_of(self.MBO),*handles)
            out._stamp = _site_stamp(self.MBO)
        out._recipe = recipe
        out.coefficient_scale,out.constant = scale,constant
        return out
    @property
    def cpp_handle(self):
        """The MPO on the current sites of the operator's chain"""
        session,epoch = _site_stamp(self.MBO)
        if session is not self._stamp[0] or epoch!=self._stamp[1]:
            self._handle = _build(self._recipe,self.MBO)
            self._stamp = (session,epoch)
        return self._handle
    def on_chain(self,chain):
        """This operator on another chain with the same site list, itself
        when it is that chain's already. The MPO is built there when it is
        first read (cpp_handle), so the move itself costs nothing."""
        if chain is self.MBO: return self
        from ..mpsinterop import _labels
        here,there = _labels(chain.sites),_labels(self.MBO.sites)
        if here!=there:
            from ..statefile import _short
            raise ValueError("this operator was built with toMPO() on a chain "
                    "with sites %s; this chain has sites %s. It moves only "
                    "between chains with the same site list"
                    % (_short(there),_short(here)))
        out = self.copy()
        out.MBO = chain
        out._handle,out._stamp = None,(None,None) # of no session yet
        return out
    def proven_hermitian(self):
        """True when the recipe shows that the operator is Hermitian. One
        sided, as MultiOperator.is_hermitian(): False is not proven."""
        def same(a,b):
            return a is b or (a[0]==b[0]=="terms" and a[1] is b[1])
        def step(node,known):
            kind = node[0]
            if kind=="terms": return bool(node[1].is_hermitian())
            if kind=="product": return known[0] and same(node[1],node[2])
            if kind=="scale": return known[0] and complex(node[2]).imag==0.0
            return all(known) # a sum, a dagger
        return _walk(self._recipe,step)
    def number_of_terms(self):
        """How many terms multioperator() writes out, before equal ones are
        collected"""
        def step(node,n):
            kind = node[0]
            if kind=="terms": return len(node[1].op)
            if kind=="product": return n[0]*n[1]
            if kind=="sum": return n[0]+n[1]
            return n[0] # a scale, a dagger
        return _walk(self._recipe,step)
    def multioperator(self):
        """This operator as a MultiOperator, from its recipe: the exact
        operator, without the truncation of the MPO. A product of two sums
        is written out term by term."""
        return _written_out(self._recipe)
    def count_terms(self):
        """The number of terms that multioperator() goes through"""
        def step(node,x):
            if node[0]=="terms": return len(node[1].op)
            return x[0]*x[1] if node[0]=="product" else sum(x)
        return _walk(self._recipe,step)
    def ed_matrix(self,ed):
        """The matrix of this operator for the ED object ed, from the
        recipe: the exact operator, without the truncation of the MPO. In a
        conserved sector the steps are taken in it, or on the full space
        when one of them leaves the sector (the S^2 of a total spin, whose
        factors Sx and Sy change Sz), and the result is then restricted;
        one that changes the charge is refused, as a MultiOperator is."""
        from ..multioperator import MO2matrix
        def evaluate(build):
            def step(node,m):
                kind = node[0]
                if kind=="terms": return build(node[1])
                if kind=="product": return m[0]@m[1]
                if kind=="sum": return m[0]+m[1]
                if kind=="scale": return node[2]*m[0]
                if kind=="dagger": return m[0].conj().T
                raise RuntimeError("unknown step %r of an operator" % (kind,))
            return _walk(self._recipe,step)
        if ed._sector_cols is None: return evaluate(ed.operator_matrix)
        try: return evaluate(ed.operator_matrix)
        except ValueError: # a step leaves the sector
            full = evaluate(lambda MO: MO2matrix(MO,ed)).tocsr()
            return ed.sector_restrict(full,"an MPO")
    def __mul__(self,v):
        from ..multioperator import MultiOperator, isnumber
        # the session truncates at the values it was last sent, so send
        # the chain's first (mpsalgebra.push_sweep_params)
        from ..mpsalgebra import push_sweep_params
        if type(v)==MPS or hasattr(v,"jlmps"): # input is an MPS
            # a state of another backend, session or storage becomes one of
            # the chain the operator was built on (mpsinterop.native)
            from .. import mpsinterop
            A = self.cpp_handle # refuses a chain with no session
            v = mpsinterop.native(self.MBO,v)
            push_sweep_params(self.MBO)
            handle = session_of(self.MBO).apply_pure_operator(A,handle_of(v))
            out = state_of(self.MBO,handle).copy()
            s,c = self.coefficient_scale,self.constant
            from ..groundstate import dropped_after
            return dropped_after(self.MBO,v,out,None if s is None else
                                 s+abs(c or 0.))
        elif getattr(v,"mode",None)=="ED": # an ED state: the exact operator
            return self.multioperator()*v
        elif isinstance(v,StaticOperator): # input is an MPO
            v = v.on_chain(self.MBO)
            # (A1+c1)(A2+c2): the non-constant part is A1A2+c2A1+c1A2
            s1,c1 = self.coefficient_scale,self.constant
            s2,c2 = v.coefficient_scale,v.constant
            known = None not in (s1,c1,s2,c2)
            return self._with(lambda x,A,B: x.multiply_operators(A,B),(self,v),
                    s1*s2+abs(c1)*s2+abs(c2)*s1 if known else None,
                    c1*c2 if known else None,
                    ("product",self._recipe,v._recipe)
                    +_truncation(self.MBO))
        elif type(v)==MultiOperator: # input is a multioperator
            return self*type(self)(v,self.MBO)
        elif isnumber(v): # scalar rescale, no contraction/bond growth
            s,c = self.coefficient_scale,self.constant
            return self._with(lambda x,A: x.scale_operator(A,complex(v)),(self,),
                    None if s is None else abs(complex(v))*s,
                    None if c is None else complex(v)*c,
                    ("scale",self._recipe,complex(v)))
        else:
            raise TypeError("Unrecognized type in __mul__ %s" % (type(v),))
    def __rmul__(self,v):
        from ..multioperator import MultiOperator, isnumber
        if type(v)==MultiOperator: # input is a multioperator
            return type(self)(v,self.MBO)*self
        elif isnumber(v): return self*v
        else: raise TypeError("Unrecognized type in __rmul__ %s" % (type(v),))
    def __truediv__(self,v): return self*(1./v)
    def __neg__(self): return (-1)*self
    def __radd__(self,v): return self + v
    def __add__(self,v):
        """Sum of two already-built MPOs, mirroring ITensorMPS.jl's
        `+(::MPO, ::MPO)` (abstractmps.jl): a compressed direct sum at the
        tensor-network level, without going back through the symbolic
        MultiOperator representation. MultiOperator already supports `+`
        on its own (see multioperator.py) for the common case of combining
        Hamiltonians before ever building an MPO; this is for combining
        operators that only exist as already-built StaticOperators (e.g.
        two independently constructed products/exponentials)."""
        from ..multioperator import MultiOperator, identity, isnumber
        if isnumber(v): # a constant, v times the identity
            if v==0: return self # allows sum([...]) starting from 0
            v = complex(v)*identity()
        if type(v)==MultiOperator:
            # built from all the terms, which is exact: the sum of two MPOs
            # is truncated relative to its norm, and next to a large
            # constant that norm hides the other terms
            return type(self)(self.multioperator()+v,self.MBO)
        if not isinstance(v,StaticOperator):
            raise TypeError("Can only add a StaticOperator, a MultiOperator "
                    "or a number to a StaticOperator (got "+str(type(v))+")")
        v = v.on_chain(self.MBO)
        if not hasattr(session_of(self.MBO),"sum_operators"):
            raise NotImplementedError("MPO sum is not implemented for "
                    "this backend yet")
        s1,c1 = self.coefficient_scale,self.constant
        s2,c2 = v.coefficient_scale,v.constant
        known = None not in (s1,c1,s2,c2)
        return self._with(lambda x,A,B: x.sum_operators(A,B),(self,v),
                s1+s2 if known else None,c1+c2 if known else None,
                ("sum",self._recipe,v._recipe)+_truncation(self.MBO))
    def __sub__(self,v): return self + (-1)*v
    def __rsub__(self,v): return (-1)*self + v
    def get_dagger(self):
        c = self.constant
        return self._with(lambda x,A: x.hermitian_operator(A),(self,),
                self.coefficient_scale,
                None if c is None else complex(c).conjugate(),
                ("dagger",self._recipe))
    def copy(self):
        # A shallow copy is enough, for the same reasons as MPS.copy()
        # (see mps.py): the opaque handle is never mutated in place
        # (every Chain operator method takes A by const reference and
        # returns a new handle), and self.MBO should stay shared. A real
        # deepcopy would also choke on the handle, which has no
        # pickle/deepcopy support.
        return _shallow_copy(self)
    def __copy__(self):
        out = self.__class__.__new__(self.__class__)
        out.__dict__.update(self.__dict__)
        return out
    def __getstate__(self):
        """The recipe pickles, and the MPO is built when it is read"""
        return dict(self.__dict__,_handle=None,_stamp=(None,None))
    def __deepcopy__(self,memo):
        return self.copy()
    def trace(self):
        """The trace over the space of the chain: the sector alone when the
        chain has one, as on ED"""
        A = self.cpp_handle
        session = session_of(self.MBO)
        if getattr(self.MBO,"conserved_sector",None):
            if self.MBO.itensor_version=="python":
                from ..pyitensor.task import mpo_arrays
                return _sector_trace(self.MBO,mpo_arrays(A))
            return _sector_trace(self.MBO,session.mpo_site_arrays(A))
        return session.trace_operator(A)
    def sector_norm2(self):
        """sum_m ||A|m>||^2 over the product states of the conserved sector"""
        if self.MBO.itensor_version=="python":
            from ..pyitensor.task import mpo_arrays
            return _sector_norm2(self.MBO,mpo_arrays(self.cpp_handle))
        return _sector_norm2(self.MBO,
                session_of(self.MBO).mpo_site_arrays(self.cpp_handle))
    def is_hermitian(self):
        """As Many_Body_Chain.is_hermitian of the chain it was built on"""
        return self.MBO.is_hermitian(self)
    def is_zero(self,**kwargs):
        """As Many_Body_Chain.is_zero_operator"""
        return self.MBO.is_zero_operator(self,**kwargs)
    def lowest_eigenvalue(self,**kwargs):
        """The lowest eigenvalue, for a Hermitian operator"""
        return self.MBO.lowest_eigenvalue(self,**kwargs)
    def aMb(self,wf1,wf2):
        from .. import mpsinterop
        if getattr(wf2,"mode",None)=="ED": return wf1.dot(self*wf2)
        A = self.cpp_handle
        wf1 = mpsinterop.native(self.MBO,wf1)
        wf2 = mpsinterop.native(self.MBO,wf2)
        return session_of(self.MBO).overlap_aMb_operator(
                handle_of(wf1),A,handle_of(wf2))
