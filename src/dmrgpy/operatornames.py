



def recognize(name):
  """
  Recognize which correlator you want to compute
  """
  # single operators, for expectation values
  if name=="X": return "Id","Sx"
  if name=="Y": return "Id","Sy"
  if name=="Z": return "Id","Sz"
  # next cases
  spins = [] # names for spin correlators
  for s1 in ["X","Y","Z","+","-"]:
    for s2 in ["X","Y","Z","+","-"]: spins += [s1+s2] # create all the possibilities
  # keep in mind that the KPM will use the dagger of the first operator!
  if name in spins: # spin correlator
    if name[0]=="X": namei="Sx"
    elif name[0]=="Y": namei="Sy"
    elif name[0]=="Z": namei="Sz"
    elif name[0]=="+": namei="Sp" # the other way around!
    elif name[0]=="-": namei="Sm" # the other way around!
    else: raise ValueError("Unknown correlator name %s" % name)
    if name[1]=="X": namej="Sx"
    elif name[1]=="Y": namej="Sy"
    elif name[1]=="Z": namej="Sz"
    elif name[1]=="-": namej="Sm"
    elif name[1]=="+": namej="Sp"
    else: raise ValueError("Unknown correlator name %s" % name)
#    if self.sites[i] !=1 or self.sites[j]!=1:
#        if name!="ZZ": raise  # fermions only accept ZZ
  else: # fermionic correlator
#    if self.sites[i] !=1 or self.sites[j]!=1: raise # only for fermions
    if name=="cdc": namei = "Cdag" ; namej = "C"
    elif name=="cdcup": namei = "Cdagup" ; namej = "Cup"
    elif name=="cdcdn": namei = "Cdagdn" ; namej = "Cdn"
    elif name=="ccd": namei = "C" ; namej = "Cdag"
    elif name=="cc": namei = "C" ; namej = "C"
    elif name=="deltadelta" or name=="delta":
        namei = "delta" ; namej = "delta"
    elif name=="deltadeltad":
        namei = "delta" ; namej = "deltad"
    elif name=="densitydensity":
        namei = "N" ; namej = "N"
    elif name=="density": # density density correlator
        namei = "N" ; namej = "N"
    else: raise ValueError("Dynamical correlator not recognised: %s" % name)
#  else:
#      print("Dynamical correlator not recognised")
#      raise
  return namei,namej


def hermitian(name):
    """Return the Hermitian name"""
    if name=="Sp": return "Sm"
    elif name=="Sm": return "Sp"
    elif name=="C": return "Cdag"
    elif name=="Cup": return "Cdagup"
    elif name=="Cdn": return "Cdagdn"
    elif name=="Cdagdn": return "Cdn"
    elif name=="Cdagup": return "Cup"
    elif name=="Cdag": return "C"
    return name


def _modes(name,self):
    """C, Cdag or N of every single-electron mode: the lists of the chain, or
    2k the up and 2k+1 the down electron of the site k, zero at a site without
    electrons"""
    if hasattr(self,name): return getattr(self,name)
    up,dn = {"C":(self.Cup,self.Cdn),"Cdag":(self.Cdagup,self.Cdagdn),
             "N":(self.Nup,self.Ndn)}[name]
    return [0.*self.Id if type(o) in (int,float) else o
            for k in range(len(up)) for o in (up[k],dn[k])]


def name2MO(name,self):
    if name in ("C","Cdag","N"): return _modes(name,self)
    elif name=="Adag": return self.Adag
    elif name=="A": return self.A
    elif name=="Sx": return self.Sx
    elif name=="Sy": return self.Sy
    elif name=="Sz": return self.Sz
    # Sp/Sm have no native backend operator name (unlike Sx/Sy/Sz), so build
    # them from Sx/Sy on the fly: S+ = Sx + i*Sy, S- = Sx - i*Sy (matching
    # the Sp<->Sm dagger convention in multioperator.py's _dagger_name). One
    # per entry of Sx, which is an orbital on a chain with several physical
    # sites per orbital, not one per physical site
    elif name=="Sp": return [x+1j*y for x,y in zip(self.Sx,self.Sy)]
    elif name=="Sm": return [x-1j*y for x,y in zip(self.Sx,self.Sy)]
    # the electrons with a spin and the onsite pair, one per orbital
    elif name in ("Cup","Cdagup","Cdn","Cdagdn"): return getattr(self,name)
    elif name=="delta": return self.Delta
    elif name=="deltad": return [d.get_dagger() for d in self.Delta]
    else:
        raise ValueError("Unrecognized operator name "+str(name))

def compiled_operator_types():
    """The already-built operator objects `Many_Body_Chain.toMPO()` can
    return, one per backend: `StaticOperator` (itensor_version 2, 3 and
    "python"), `EDOperator` (mode="ED") and `mpsjulialive`'s `MPO`
    (itensor_version="julia_live").

    Imported lazily and returned as a tuple rather than being named at
    module level, because `edtk.edchain` and `multioperatortk.
    staticoperator` both import back into the top-level package."""
    from .multioperatortk.staticoperator import StaticOperator
    from .edtk.edchain import EDOperator
    from .mpsjulialive.mpo import MPO as JuliaMPO
    return (StaticOperator,EDOperator,JuliaMPO)


def is_compiled_operator(op):
    """Whether `op` is an already-built operator produced by toMPO(),
    as opposed to the symbolic MultiOperator it was built from"""
    return isinstance(op,compiled_operator_types())


def require_symbolic(op,context):
    """`op` as a symbolic MultiOperator, or TypeError.

    For the correlator submodes that do not consume an operator by
    applying it, but rebuild it inside the backend from its symbolic
    term list (`MultiOperator.to_terms()`): KPM, TD, TDZ, TASK, SECTOR,
    METTS and the variational (DDMRG) CVM solver. The MPO of toMPO() is
    written out from its recipe (StaticOperator.multioperator). An operator
    of toMPO(mode="ED") has no symbolic form left -- so say that, instead
    of dying several frames deep on a missing `to_terms`."""
    from . import multioperator
    from .multioperatortk.staticoperator import symbolic
    op = symbolic(op)
    if type(op)==multioperator.MultiOperator: return op
    if is_compiled_operator(op):
        raise TypeError(
            context+" rebuilds its operators inside the backend from "
            "their symbolic term list, and the already-built operator "
            "toMPO() returned here has none (got "+type(op).__name__+"). "
            "Pass the MultiOperator you gave toMPO(); the submodes that "
            "apply the operator instead of rebuilding it -- every "
            "mode=\"ED\" one, and \"EX\"/\"CVM\"/\"ROOTN\" under "
            "mode=\"DMRG\" -- take toMPO() output directly.")
    raise TypeError(
        context+" needs a MultiOperator, got "+type(op).__name__)


def str2MO(self,name,i=0,j=0,require_symbolic_for=None):
    """Normalize the `name=` argument of a correlator into a pair of
    operators: either a documented string ("ZZ", "cdc", ...) plus site
    indices i/j, or an explicit (A,B) pair.

    The string branch used to cover Sx/Sy/Sz/Sp/Sm only and end in a bare
    `raise`, so the documented fermionic names recognize() itself returns
    ("cdc", "ccd", "densitydensity", ...) died with the opaque
    "RuntimeError: No active exception to reraise" -- including from
    fermionchain.get_gr, which passes name="cdc" itself. name2MO covers
    the remaining families, so the string form now works wherever the
    operator exists on the chain, and says what is wrong when it does
    not.

    The (A,B) branch takes MultiOperators *and* the already-built
    operators `toMPO()` returns (StaticOperator/EDOperator/julia MPO),
    which it passes through untouched. That pass-through is the
    documented fast path -- build the operator once, reuse it across a
    frequency sweep -- and it worked for mode="ED" and submode="EX"
    until name= resolution was centralized in
    Many_Body_Chain.get_dynamical_correlator (before that, those two
    paths never reached this function and consumed the compiled operator
    directly). The submodes that instead rebuild the operator from its
    symbolic terms pass `require_symbolic_for=<what they are>` and get
    the MultiOperators, or a TypeError naming the problem; see
    require_symbolic().

    This function is idempotent, which the centralized resolution relies
    on: get_dynamical_correlator resolves `name` once and every submode
    below it resolves the already-resolved pair again."""
    from . import multioperator
    if type(name)==str:
        n1,n2 = recognize(name)
        def f(n,k):
            if n=="Id": return multioperator.identity()
            try: ops = name2MO(n,self)
            except (ValueError,AttributeError):
                raise ValueError(
                    "Operator "+repr(n)+" (from correlator name "+repr(name)
                    +") is not available on this chain; pass an explicit "
                    "(A,B) MultiOperator pair instead")
            return ops[k]
        return [f(n1,i),f(n2,j)]
    try: A,B = name[0],name[1]
    except (TypeError,KeyError,IndexError):
        raise ValueError(
            "name must be a documented correlator string (with i=/j=) or a "
            "pair of operators, got "+repr(name))
    accepted = (multioperator.MultiOperator,)+compiled_operator_types()
    if isinstance(A,accepted) and isinstance(B,accepted):
        if require_symbolic_for is not None:
            A = require_symbolic(A,require_symbolic_for)
            B = require_symbolic(B,require_symbolic_for)
        return [A,B]
    raise ValueError(
        "name must be a documented correlator string (with i=/j=) or a "
        "pair of MultiOperators (or of the operators toMPO() returns), "
        "got "+repr(name))
