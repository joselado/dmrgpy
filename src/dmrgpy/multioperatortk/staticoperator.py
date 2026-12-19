# library for immutable operators: they can act over a wavefunction,
# and (see __add__/__sub__/__neg__/__mul__/__truediv__ below) support
# direct-sum/scalar algebra with each other on itensor_version 2, 3
# and "python" (julia_live has its own MPO class, mpsjulialive/mpo.py).
# A product of two of them is the operator product, self*v with v acting
# first, as for MultiOperators.

from ..mps import MPS
from copy import copy as _shallow_copy

class StaticOperator():
    """An already-built MPO. Next to its handle it carries
    coefficient_scale, a bound on the spectral range of its non-constant
    part, and constant, its constant part: for one built from a
    MultiOperator they are that operator's sum of the magnitudes of the
    non-constant coefficients and its constant terms
    (groundstate.coefficient_scale), and the algebra below propagates
    them, so that the sweep check of an H set as an MPO
    (groundstate.energy_scale) is relative to the same scale as the same H
    written as a MultiOperator. None when the origin is unknown."""
    def __init__(self,MO,MBO):
        """Init, takes as input a multioperator and the MBO"""
        from ..groundstate import coefficient_scale
        self.MBO = MBO # store the many-body object
        self.cpp_handle = MBO._session.build_operator(MO.to_terms())
        self.coefficient_scale,self.constant = coefficient_scale(MO)
    def _with(self,handle,scale,constant):
        out = self.copy()
        out.cpp_handle = handle
        out.coefficient_scale,out.constant = scale,constant
        return out
    def __mul__(self,v):
        from ..multioperator import MultiOperator, isnumber
        # the session truncates at the values it was last sent, so send
        # the chain's first (mpsalgebra.push_sweep_params)
        from ..mpsalgebra import push_sweep_params
        if type(v)==MPS: # input is an MPS
            # a state of another backend, session or storage becomes one of
            # the chain the operator was built on (mpsinterop.native)
            from .. import mpsinterop
            v = mpsinterop.native(self.MBO,v)
            push_sweep_params(self.MBO)
            handle = self.MBO._session.apply_pure_operator(self.cpp_handle,v.cpp_handle)
            return MPS(self.MBO,cpp_handle=handle).copy()
        elif type(v)==StaticOperator: # input is an MPO
            # (A1+c1)(A2+c2): the non-constant part is A1A2+c2A1+c1A2
            s1,c1 = self.coefficient_scale,self.constant
            s2,c2 = v.coefficient_scale,v.constant
            known = None not in (s1,c1,s2,c2)
            push_sweep_params(self.MBO) # the product truncates at mpomaxm
            return self._with(self.MBO._session.multiply_operators(
                    self.cpp_handle,v.cpp_handle),
                    s1*s2+abs(c1)*s2+abs(c2)*s1 if known else None,
                    c1*c2 if known else None)
        elif type(v)==MultiOperator: # input is a multioperator
            return self*StaticOperator(v,self.MBO)
        elif isnumber(v): # scalar rescale, no contraction/bond growth
            s,c = self.coefficient_scale,self.constant
            return self._with(self.MBO._session.scale_operator(
                    self.cpp_handle,complex(v)),
                    None if s is None else abs(complex(v))*s,
                    None if c is None else complex(v)*c)
        else:
            raise TypeError("Unrecognized type in __mul__ %s" % (type(v),))
    def __rmul__(self,v):
        from ..multioperator import MultiOperator, isnumber
        if type(v)==MultiOperator: # input is a multioperator
            return StaticOperator(v,self.MBO)*self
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
        if v==0: return self # allows sum([...]) starting from 0
        if type(v)!=StaticOperator:
            raise TypeError("Can only add a StaticOperator to another "
                    "StaticOperator (got "+str(type(v))+")")
        if not hasattr(self.MBO._session,"sum_operators"):
            raise NotImplementedError("MPO sum is not implemented for "
                    "this backend yet (itensor_version 2, 3 and "
                    "'python' support it, 'julia_live' doesn't)")
        s1,c1 = self.coefficient_scale,self.constant
        s2,c2 = v.coefficient_scale,v.constant
        known = None not in (s1,c1,s2,c2)
        # the MPO sum truncates at the session's maxm and cutoff
        from ..mpsalgebra import push_sweep_params
        push_sweep_params(self.MBO)
        return self._with(self.MBO._session.sum_operators(
                self.cpp_handle,v.cpp_handle),
                s1+s2 if known else None,c1+c2 if known else None)
    def __sub__(self,v): return self + (-1)*v
    def get_dagger(self):
        c = self.constant
        return self._with(self.MBO._session.hermitian_operator(
                self.cpp_handle),self.coefficient_scale,
                None if c is None else complex(c).conjugate())
    def copy(self):
        # A shallow copy is enough, for the same reasons as MPS.copy()
        # (see mps.py): the opaque cpp_handle is never mutated in place
        # (every Chain operator method takes A by const reference and
        # returns a new handle), and self.MBO should stay shared. A real
        # deepcopy would also choke on cpp_handle, which has no
        # pickle/deepcopy support.
        return _shallow_copy(self)
    def __deepcopy__(self,memo):
        return self.copy()
    def trace(self):
        return self.MBO._session.trace_operator(self.cpp_handle)
    def aMb(self,wf1,wf2):
        from .. import mpsinterop
        wf1 = mpsinterop.native(self.MBO,wf1)
        wf2 = mpsinterop.native(self.MBO,wf2)
        return self.MBO._session.overlap_aMb_operator(
                wf1.cpp_handle,self.cpp_handle,wf2.cpp_handle)
