from ..multioperator import MO2list
from ..multioperatortk.staticoperator import StaticOperator


def text_mpo(MO):
    """Transform a multioperator into the text input for Julia"""
    out = MO2list(MO)
    ls = []
    ls += [str(len(out))] # number of lines
    for o in out:
        n = (len(o)-2)//2 # number of terms
        if n>=200: raise ValueError("Too many factors in one term (%d), the limit is 199" % n) # C++ code needs to be recompiled
        ls += [str((len(o)-2)//2)] # number of terms
        ils = ""
        for io in o:
            ils += str(io)+"  "
        ls += [ils]
    return ls



def is_parity_odd(MO):
    """True if some term of MO has an odd number of fermionic (C-type)
    factors, the operators ITensorMPS's OpSum cannot turn into an MPO
    from the raw names"""
    from ..multioperatortk.canonical import _ODD
    for term in MO.op:
        if sum(1 for f in term[1:] if f[0] in _ODD) % 2 == 1: return True
    return False


def text_terms(terms):
    """Text input for Julia from [(coeff,[(name,1-based site),...]),...],
    the Jordan-Wigner-dressed form MultiOperator.to_terms() gives"""
    ls = [str(len(terms))] # number of lines
    for (c,factors) in terms:
        ls += [str(len(factors))] # number of factors
        ils = str(c.real)+"  "+str(c.imag)+"  "
        for (name,i) in factors: ils += str(name)+"  "+str(i)+"  "
        ls += [ils]
    return ls


def operator_text(MO):
    """Text input for Julia. A parity-even operator keeps its raw names,
    and ITensorMPS threads the Jordan-Wigner string itself. A parity-odd
    one (a single C or Cdag) is sent pre-dressed with A/Adag/F names,
    bosonic for OpSum (fermion_ops.jl), since OpSum refuses parity-odd
    fermionic terms."""
    if is_parity_odd(MO): return text_terms(MO.to_terms())
    return text_mpo(MO)


def get_MPO(MO,MBO,allow_charge=None):
    """Transform a multioperator into a matrix product operator; in a
    sector, allow_charge asks for an operator of that charge
    (sector.prepare_operator). An operator of toMPO() is used as it is, on
    the sites of this chain."""
    if isinstance(MO,StaticOperator): return MO.on_chain(MBO).cpp_handle
    from . import sector
    MO = sector.prepare_operator(MO,MBO,allow_charge=allow_charge)
    ls = operator_text(MO)
    from .juliasession import Main, to_julia_strvec
    return Main.toMPO(to_julia_strvec(ls),MBO.jlsites)


class MPO(StaticOperator):
    """A Julia matrix product operator: the StaticOperator of a julia_live
    chain, whose handle is the Julia MPO and whose operations are those of
    session.py. The product is cut at the operator bond dimension mpomaxm,
    as on v3 and "python", and only the sum at the maxm of the chain."""
    def __init__(self,MO,MBO=None,allow_charge=None):
        """MO is a MultiOperator, or an operator of toMPO(), which is then
        taken over with its recipe. allow_charge is get_MPO's."""
        if isinstance(MO,StaticOperator):
            self.__dict__.update(MO.on_chain(MBO).__dict__)
        elif allow_charge is None:
            StaticOperator.__init__(self,MO,MBO)
        else:
            from ..groundstate import coefficient_scale
            from ..multioperatortk.staticoperator import _site_stamp
            self.MBO = MBO
            self._handle = get_MPO(MO,MBO,allow_charge=allow_charge)
            self._stamp = _site_stamp(MBO)
            self._recipe = None # used at once, never built again
            self.coefficient_scale,self.constant = coefficient_scale(MO)
    @property
    def jlmpo(self):
        """The Julia MPO, on the current sites of the chain"""
        return self.cpp_handle
