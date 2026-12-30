import numbers
import types
import collections
import numpy as np

# this class allows to define operators of the form
# A_0@A_1@....

# Concrete scalar types checked first (fast path): isinstance() against the
# numbers.Number ABC has to walk its __instancecheck__ machinery, which is
# measurably slower than a plain isinstance() against a tuple of concrete
# types, and this is called on every MultiOperator +/-/*. Uncommon numeric
# types (e.g. exotic numpy/Python Number subclasses) still fall back to the
# ABC check below.
_fast_number_types = (int, float, complex, np.integer, np.floating,
                       np.complexfloating)

def isnumber(x):
    return isinstance(x, _fast_number_types) or isinstance(x, numbers.Number)


ampo_counter = 0
use_jordan_wigner = True
n_mpo_max = 100 # maximum number of MPO products
# Coefficient magnitude, RELATIVE to the largest coefficient of the same
# term list, at or below which a term is dropped. It used to be an absolute
# 1e-8, which made an operator mean different things in different units of
# energy: 1e-8*Sz0 had no terms at all, so vev and every correlator of it
# were exactly 0 and gs_energy() of a Hamiltonian written at that scale was
# 0 on every backend, ED included (2026-09-25 audit, clean-threshold).
# 1e-12 is the factor mpscpp3/mo_terms.h's combine_terms and
# pyitensor/sector.py already use for the same job: the rounding dust an
# exact cancellation leaves sits near 1e-16 of the magnitudes that went
# into it, and anything a caller wrote on purpose sits far above.
clean_threshold = 1e-12


def _filter_small(op):
    """Return a new term list with near-zero-coefficient terms dropped,
    without mutating the input (terms may be shared between several
    MultiOperator objects, see MultiOperator.copy).

    Near-zero is relative, at or below clean_threshold times the largest
    |coefficient| of the list itself, so an exact zero (the 0*identity()
    placeholder "h = 0; h = h + term" leaves) always goes, while an
    operator written in small units keeps every term and a small term
    next to a large one is dropped only once it is below what the large
    one's own rounding can resolve. The list is not summed here, so the
    rounding dust of a cancellation never reaches this test; that case is
    canonical.canonical_dict's."""
    cmax = max([abs(o[0]) for o in op]+[0.])
    tol = clean_threshold*cmax
    return [o for o in op if abs(o[0])>tol]


# The site types of the MPS backends have these on spins 1 and 2 only, and ED on
# every spin. As a product they are the same operator on each of them.
_SQUARES = {"Sx2":("Sx","Sx"),"Sy2":("Sy","Sy"),"Sz2":("Sz","Sz")}


class MultiOperator():
    """
    Object to deal with multioperators
    """
    __slots__ = ("op","name","i")
    def __init__(self,name=None,c=1.0,term=True): # do nothing
        global ampo_counter
        self.op = [] # empty list of sums of products
        if name is None:
            self.name = "ampo_operator_"+str(ampo_counter)
            ampo_counter += 1
        else: self.name = name
        # self.i could be eventually removed, as it does nothing
        self.i = -1 # initialize
        if term: self.new_term(c=c) # generate the first term
    def add_operator(self,name,i):
        """Store operator"""
        self.op[self.i].append([name,i]) # append that name
    def new_term(self,c=1.0):
        """Add a new term"""
        self.i += 1 # increase the counter
        self.op.append([c]) # initialize
    def simplify(self):
        """Return this operator in canonical form: every term rewritten
        with its factors sorted by site (picking up the fermionic sign of
        the reordering, and dropping identity factors), and terms that
        are then spelled the same collected into one. Same operator,
        fewer and canonically written terms.

        Unlike the sympy round trip this used to go through, the result
        is always a MultiOperator, never the plain number 0: ask
        is_zero() rather than comparing against 0."""
        from .multioperatortk import canonical
        return canonical.canonicalize(self)
    def max_op_prod(self):
        """Maximum number of oprators in a product"""
    def get_bandwidth(self,MBO):
        """Get the bandwidth"""
        return MBO.bandwidth(self)
    def is_hermitian(self):
        """Check if this operator is Hermitian.

        The test is symbolic and one-sided: True is a proof, while False
        only means the canonical form of self-self.get_dagger() did not
        collapse, which an operator can survive and still be Hermitian
        through something the names do not carry, a same-site identity
        (Sx Sx = 1/4) or two factors on one site commuting without both
        being diagonal. See multioperatortk/canonical.py. When a chain is
        at hand, Many_Body_Chain.is_hermitian() answers the same question
        without that caveat, taking this proof when it succeeds and
        probing numerically when it does not."""
        from .multioperatortk import canonical
        return canonical.is_hermitian(self)
    def is_antihermitian(self):
        """Check if this operator is anti-Hermitian, one-sided in the
        same way is_hermitian() is"""
        from .multioperatortk import canonical
        return canonical.is_antihermitian(self)
    def is_zero(self):
        """Check if this operator is zero, one-sided in the same way
        is_hermitian() is"""
        from .multioperatortk import canonical
        return canonical.is_zero(self)
    def copy(self):
        """Return a cheap copy of this operator.

        Terms are never mutated in place once they are part of self.op
        (multiply_scalar, multiply_MO, etc. always build fresh term
        lists instead), so sharing the term objects between the
        original and the copy and only duplicating the outer list is
        safe, and much cheaper than copy.deepcopy.
        """
        out = MultiOperator.__new__(MultiOperator)
        out.op = list(self.op)
        out.name = self.name
        out.i = self.i
        return out
    def get_dagger(self):
        return get_dagger(self)
    def __neg__(self):
        return (-1)*self
    def __sub__(self,a):
        return self + (-1)*a
    def __rsub__(self,a):
        return -self + a
    def __add__(self,a):
        """Sum operation"""
        if a is None: return self.copy() # return the Hamiltonian
        elif type(a)==MultiOperator: # if it is a multioperator
          # what copy() gives, without its list(self.op), which the line
          # after it threw away: half the cost of H = H + term
          out = MultiOperator.__new__(MultiOperator)
          out.name = self.name
          out.op = self.op + a.op # sum the two operators
          out.i = len(out.op)-1 # increase the index
          # No clean() here: the drop is relative to the largest
          # coefficient of the whole list (see _filter_small), so it can
          # only be decided once the list is complete, and calling clean()
          # (an O(len(op)) rescan) on every "+" is what made building a
          # Hamiltonian one term at a time (H = H + term, used pervasively
          # across this codebase) quadratic. Filtering happens lazily,
          # once, right before terms are consumed (write()/to_terms()).
          return out # return the sum
        elif isnumber(a): # if it is a number
            return self+a*identity() # return identity
        elif type(a).__name__ in ("StaticOperator","MPO"): # an MPO of toMPO()
            return NotImplemented # its own __radd__ and __rsub__
        else:
            # a bare `raise` here reported "RuntimeError: No active
            # exception to reraise", which names neither operand
            raise TypeError("cannot add a "+type(a).__name__+" to a "
                    "MultiOperator: expected another MultiOperator or a "
                    "number, got "+repr(a))
    def __radd__(self,a): return self.__add__(a)
    def __rmul__(self,a):
        """Multiply by a number"""
        return self.__mul__(a)
    def __truediv__(self,a):
        if isnumber(a): # number
          return (1./a)*self
        else:
            raise TypeError("cannot divide a MultiOperator by a "
                    +type(a).__name__+": only division by a number is "
                    "defined, got "+repr(a))
    def multiply_scalar(self,a):
        if not isnumber(a): # number
            raise TypeError("MultiOperator.multiply_scalar takes a number, "
                    "got a "+type(a).__name__+": "+repr(a))
        out = self.copy()
        # Build fresh term lists rather than mutating out.op[i][0] in
        # place: out.copy() shares the term objects with self (see
        # copy()), so mutating them here would silently corrupt self too.
        out.op = [[o[0]*a]+o[1:] for o in self.op]
        return out
    def __mul__(self,a):
        """Compute the product between two multioperators"""
        if type(a)==MultiOperator: return self.multiply_MO(a)
        elif type(a)==np.ndarray:
            # deliberately refused rather than broadcast: numpy would
            # otherwise element-wise multiply the array by this object
            # through its own __rmul__, silently producing an array of
            # MultiOperators instead of the operator the caller meant
            raise TypeError("cannot multiply a MultiOperator by a numpy "
                    "array (shape "+str(a.shape)+"): multiply by a number, "
                    "or build the sum of terms explicitly")
        elif isnumber(a): return self.multiply_scalar(a)
        else: return NotImplemented
    def multiply_MO(self,a):
        # self.op gets fully replaced below, so there is no point copying
        # it first (the old code's self.copy() here just deepcopied self.op
        # only to immediately discard it) - build a fresh, empty object.
        out = MultiOperator.__new__(MultiOperator)
        out.name = self.name
        sop,aop = self.op,a.op
        out.op = [[io[0]*jo[0]]+io[1:]+jo[1:] for io in sop for jo in aop]
        out.i = len(out.op)-1
        return out # return operator
    def clean(self):
        """Remove terms with zero weight, relative to the largest
        coefficient of this operator (see _filter_small)"""
        self.op = _filter_small(self.op)
        self.i = len(self.op)-1
    def write(self,name=None):
        """Write in a file"""
        if name is None: name = self.name+".in"
        if use_jordan_wigner: m = jordan_wigner(self)
        else: m = self
        write(m,name)
    def to_terms(self,jordan_wigner_transform=True,native_strings=False):
        """
        Return this operator as [(coeff, [(name,1-based-site),...]), ...],
        for the in-process pybind11 extension (mpscpp2/bindings.cc). This is
        exactly what write()/get_dict() already compute (Jordan-Wigner
        transform, 1-based site indices), just returned as Python objects
        instead of being written to a file/tasks.in dict.

        `jordan_wigner_transform=False` skips the Jordan-Wigner step (the
        1-based shift and the small-coefficient filtering still happen),
        returning the operator names exactly as the caller built them
        ("Cdagup", "Cup", ...) instead of their JW-transformed
        ("Adagup", "F", "Aup", ...) form. Needed by infinitechain.py: the
        `jordan_wigner()` used here is the *finite*-chain transform, whose
        strings run from site 1 of the chain, and an infinite chain has no
        site 1 -- its backends (pyitensor/idmrg.py's _term_site_matrices and
        mpscpp3/chain_session.h's idmrg_classify_terms) thread a *local*,
        translation-invariant string between a term's own two endpoints
        instead, and so need the untransformed names. Passing the
        finite-chain form there both breaks the documented "at most 2
        distinct sites per term" contract (each explicit F factor lands on
        its own site) and hardcodes a string anchored at a site that does
        not exist.

        `native_strings=True` keeps the names of every term that is a
        product of exactly two of C and Cdag (a hopping or a pairing, both
        parity even), and transforms every other term as usual: ITensor's
        AutoMPO threads the string of such a term itself, since a name
        that starts with C is fermionic there, instead of reading it
        factor by factor. groundstate.native_strings decides when the
        Hamiltonian of a v3 session takes it. A parity-odd term (a bare
        C) and a four-fermion term always keep the explicit string.
        """
        if use_jordan_wigner and jordan_wigner_transform:
            m = jordan_wigner(self,native_strings=native_strings)
        else: m = self
        return [(complex(term[0]),[(name,i+1) for (own,i) in term[1:]
                                   for name in _SQUARES.get(own,(own,))])
                for term in _filter_small(m.op)]
    def get_dict(self):
        """Return the dictionary to be used in tasks.in"""
        d = dict()
        ii = 0
        d[self.name+"_n"] = str(len(self.op)) # write the coefficient
        for iop in self.op: # loop over operators
          name = self.name+"_operator_"+str(ii)
          d[name+"_coefficient_real"] = str(iop[0].real) # write the coefficient
          d[name+"_coefficient_imag"] = str(iop[0].imag) # write the coefficient
          d[name+"_nterms"] = len(iop)-1 # write the coefficient
          ii += 1 # increase counter
          for i in range(len(iop)-1): # loop over terms of the product
              o = iop[i+1] # get the term
              name0 = name+"_term_"+str(i)+"_name"
              name1 = name+"_term_"+str(i)+"_site"
              d[name0] = o[0]
              d[name1] = o[1]
        return d


def zero():
    return MultiOperator(term=True,c=0.0)


def msum(ops):
    """Sum an iterable of MultiOperator objects (bare 0/None entries are
    treated as no-ops) in a single linear pass over all their terms.

    This is the bulk equivalent of writing "h = h + term" in a loop: doing
    that N times is O(N^2) (each "+" copies/concatenates the whole term
    list built so far), while collecting the terms and summing once here
    is O(total number of terms). Prefer this in any loop that assembles
    an operator out of many pieces (long-range couplings, sums over
    site/orbital indices, ...).
    """
    terms = []
    name = None
    for o in ops:
        if o is None: continue
        if isnumber(o):
            if o==0: continue
            o = o*identity()
        if name is None: name = o.name
        terms.extend(o.op)
    out = MultiOperator(term=False)
    if name is not None: out.name = name
    out.op = terms
    out.i = len(terms)-1
    return out


def identity():
    op = MultiOperator(term=True,c=1.0)
    op.add_operator("Id",1)
    return op

def MO2list(self):
    """Convert a multioperator into a list"""
    out = []
    for iop in _filter_small(self.op): # loop over operators, dropping
        o = []                         # any near-zero-weight ones
        o.append(iop[0].real) # real part
        o.append(iop[0].imag) # imaginary part
        for otmp in iop[1:]: # loop over terms
          o.append(otmp[0])
          o.append(otmp[1]+1)
        out.append(o)
    return out


def write(MO,name):
    """Write a multioperator in a file"""
    write_ampo(MO2list(MO),name) # write in a file


def write_ampo(out,name):
    f = open(name,"w")
    f.write(str(len(out))+"\n") # number of lines
    for o in out:
      n = (len(o)-2)//2 # number of terms
      if n>=n_mpo_max:
          raise ValueError("write_ampo: a term with %d operators exceeds "
                  "the %d-operator limit the C++ backend was compiled with "
                  "(n_mpo_max); raise it there and recompile"%(n,n_mpo_max))
      f.write(str((len(o)-2)//2)+"\n") # number of terms
      for io in o:
          f.write(str(io)+"  ")
      f.write("\n")
    f.close()



def obj2MO(a,name="multioperator"):
    """
    Convert an input in a multioperator
    """
    if isinstance(a, (list,tuple)): # if it is a list/tuple of [name,site]
        mo = MultiOperator(name=name) # create object
        for ia in a:
            mo.add_operator(ia[0],ia[1])
        return mo
    elif type(a)==MultiOperator:
        a.name = name
        return a
    elif isnumber(a):
        out = a*identity()
        out.name = name # a bare number has no name of its own to keep
        return out
    else:
        # a bare `raise` here reported "RuntimeError: No active exception
        # to reraise", which names neither the function nor what it got --
        # and this is reachable from public API: gs_energy_generalized(A=)
        # (groundstate.py), vev(), mpsalgebra and infinitechain all funnel
        # a user-supplied operator through here, so e.g. handing one of
        # them the already-built operator toMPO() returns landed here
        raise TypeError("obj2MO: expected a list/tuple of (name,site) "
                "pairs, a MultiOperator, or a number, got a "
                +type(a).__name__+": "+repr(a))



def list2MO(l):
    """Convert a list into a multioperator"""
    mo = MultiOperator(c=l[0]) # create output
    for i in range(1,len(l)):
        mo.add_operator(l[i][0],l[i][1])
    return mo




# An ED state is multiplied by a MultiOperator term by term (apply_to_vector)
# rather than through the assembled matrix. A switch only so that the
# matrix route can be measured against it.
matrix_free_apply = True

_IDENTITY = object() # what _monomial returns for an identity matrix
_monomial_cache = dict() # id(matrix) -> (weakref, columns, values)


def _monomial(F):
    """(columns, values) of a square sparse matrix with at most one stored
    entry per row, as two arrays over the rows (value 0 where a row is
    empty); _IDENTITY for a diagonal of ones (the "Id" factor, built anew
    on every call); None for any other matrix. Kept per matrix object,
    since a chain's stored single-site operators come back in every
    term."""
    import weakref
    from scipy.sparse import issparse
    if not issparse(F) or F.shape[0]!=F.shape[1]: return None
    if F.format=="dia" and len(F.offsets)==1 and F.offsets[0]==0 \
            and F.data.shape[1]>=F.shape[0] \
            and np.all(F.data[0,:F.shape[0]]==1):
        return _IDENTITY
    key = id(F)
    got = _monomial_cache.get(key)
    if got is not None and got[0]() is F: return got[1],got[2]
    R = F.tocsr() # a copy unless it is csr already
    nper = np.diff(R.indptr)
    if nper.size and nper.max()>1: return None
    rows = np.flatnonzero(nper) # the rows with an entry
    col = np.zeros(R.shape[0],dtype=np.intp)
    val = np.zeros(R.shape[0],dtype=R.data.dtype)
    col[rows] = R.indices[R.indptr[rows]]
    val[rows] = R.data[R.indptr[rows]]
    try:
        ref = weakref.ref(F,lambda r,k=key: _monomial_cache.pop(k,None))
    except TypeError: return col,val # cannot be kept, still usable
    _monomial_cache[key] = (ref,col,val)
    return col,val


def apply_to_vector(MO,obj,v):
    """MO@v on the basis of obj, term by term, without assembling the
    matrix of MO. A product term c*F1@...@Fk of factors with at most one
    stored entry per row has one entry per row too, at col_k[...
    col_1[i]] with the value c*v1[i]*v2[col_1[i]]*..., so its action on
    v is a gather, (M v)[i] = m_i v[col_i]; an identity factor is
    skipped. Returns None when a factor is of another kind (spin 1, a
    dense operator), and the caller assembles the matrix then. The sum
    over terms is in another order than in MO2matrix(MO)@v, so the two
    agree to rounding."""
    v = np.asarray(v)
    if v.ndim!=1: return None
    n = v.shape[0]
    terms = []
    for iop in _filter_small(MO.op):
        reps = []
        for t in iop[1:]:
            F = obj.get_operator(t[0],t[1])
            if F.shape[0]!=n: return None
            r = _monomial(F)
            if r is None: return None
            if r is not _IDENTITY: reps.append(r)
        terms.append((iop[0],reps))
    out = np.zeros(n,dtype=np.result_type(v.dtype,np.complex128))
    for c,reps in terms:
        if not reps: out += c*v ; continue # a number times the identity
        col,val = reps[0]
        val = c*val
        for (cb,vb) in reps[1:]:
            val = val*vb[col]
            col = cb[col]
        out += val*v[col]
    return out


# The full-space matrix of a MultiOperator is built from the small local
# matrices of its factors (edtk/sectorbuild.py, full_matrix) where the ED
# object describes them, rather than from products of full-space single-site
# matrices. A switch only so that the product route can be measured against
# it.
local_build = True


def MO2matrix(MO,obj):
    """Given a certain object containing the method "get_operator",
    return a matrix"""
    if local_build and hasattr(obj,"local_operator"):
        from .edtk import sectorbuild
        out = sectorbuild.full_matrix(obj,MO)
        if out is not None: # stored as the product route below stores it
            fmt = getattr(obj.get_identity(),"format",None)
            return out.tocsc() if fmt=="csc" else out
    Id = obj.get_identity() # identity, built once
    out = 0.0*Id # initialize
    # the format a product (c*Id)@F comes out in: csc from a csc identity,
    # csr from any other sparse one (dia, csr)
    fmt = "csc" if getattr(Id,"format",None)=="csc" else "csr"
    from scipy.sparse import issparse
    # This is a consumption point (like write()/to_terms()), so drop
    # near-zero-coefficient terms here too -- e.g. the "0*identity()"
    # placeholder that "0 + MultiOperator" (the "h = 0; h = h + term"
    # idiom used pervasively across this codebase) creates via __radd__,
    # which would cost a full-space matrix for a contribution of zero.
    for iop in _filter_small(MO.op): # loop over components
        if len(iop)==1: # a bare number times the identity
            otmp = iop[0]*Id
        else:
            # the coefficient times the first factor, in the format
            # (c*Id)@first factor had, rather than that product: the same
            # entries without a sparse product per term. c*F is a new
            # matrix, so the cached operator get_operator returns is not
            # touched. Where the old product reversed the stored order of
            # each row (spin-1 and mixed-spin chains) the order differs,
            # which moves H@v by rounding only
            # (tests/test_ed_operator_build.py)
            term = iop[1]
            otmp = iop[0]*obj.get_operator(term[0],term[1])
            if issparse(otmp) and issparse(Id): otmp = otmp.asformat(fmt)
            for i in range(2,len(iop)): # rest of the product
                term = iop[i] # get this term
                otmp = otmp@obj.get_operator(term[0],term[1]) # multiply
        out = out + otmp
    return out # return matrix


_spinful_fermion_names = {"Cup","Cdagup","Cdn","Cdagdn"}


_LADDER_NAMES = ("C","Cdag")


def jordan_wigner(MO,native_strings=False):
    """Use Jordan Wigner transformationin a multioperator. With
    native_strings a product of exactly two of C and Cdag is left as it
    is (see MultiOperator.to_terms)."""
    from .multioperatortk import jordanwigner
    from .multioperatortk import jordanwigner_spinful
    # Accumulate into a flat Python list and wrap once at the end, instead
    # of "m = m + mi" per term: the latter goes through the public "+"
    # (copy + list concat) once per term of MO.op, which turns this loop
    # into an accidental O(n^2) even though the work is inherently O(n).
    outterms = []
    for opi in MO.op: # loop over operators
        n = len(opi)-1 # number of terms in the product
        c = opi[0] # take the complex value
        mi = None # None means "term unchanged", set below if JW applies
        ls = [opi[kk+1][0] for kk in range(n)] # names of operators
        if any(l in _spinful_fermion_names for l in ls):
            # Native spinful-fermion sites (fermionchain.py's
            # Spinful_Fermionic_Chain_Native): always use the generic
            # per-factor dressing, there is no separate optimized 2-/
            # 4-point path for this operator family (see
            # jordanwigner_spinful.py's docstring for why the generic
            # recipe is already exact, not an approximation).
            inds = [opi[kk+1][1] for kk in range(n)]
            mi = c*jordanwigner_spinful.product2jw(ls,inds)
        else:
          try:
            if (n==1): # one point operator
                i = opi[1][1]
                if "C" in ls or "Cdag" in ls:
                    mi = c*jordanwigner.one_fermion(ls[0],i)
            elif (n==2): # two point operators
                i,j = opi[1][1],opi[2][1]
                if native_strings and ls[0] in _LADDER_NAMES \
                        and ls[1] in _LADDER_NAMES:
                    pass # left to the AutoMPO, which threads the string
                elif "C" in ls or "Cdag" in ls:
                    mi = c*jordanwigner.two_fermions(ls[0],i,ls[1],j)
            elif (n==4): # four point operators
                i,j,k,l = opi[1][1],opi[2][1],opi[3][1],opi[4][1]
                if "C" in ls or "Cdag" in ls:
                    mi = c*jordanwigner.four_fermions(ls[0],i,ls[1],j,ls[2],
                            k,ls[3],l)
            else:
                if "C" in ls or "Cdag" in ls: raise NotImplementedError("Jordan-Wigner for more than four fermionic operators") # not implemented
          except: # brute force
            inds = [opi[kk+1][1] for kk in range(n)]
            mi = c*jordanwigner.product2jw(ls,inds)
        if mi is None: outterms.append(list(opi)) # term unchanged
        else: outterms.extend(mi.op) # flatten in the transformed terms
    out = MultiOperator(term=False)
    out.op = outterms
    out.i = len(outterms)-1
    return out



_dagger_name = {"C":"Cdag","Cdag":"C","A":"Adag","Adag":"A",
                "Cup":"Cdagup","Cdagup":"Cup","Cdn":"Cdagdn","Cdagdn":"Cdn",
                "Aup":"Adagup","Adagup":"Aup","Adn":"Adagdn","Adagdn":"Adn",
                "Sp":"Sm","S+":"S-","Sm":"Sp","S-":"S+",
                "Sig":"SigDag","Tau":"TauDag","SigDag":"Sig","TauDag":"Tau"}

# The phase each name's dagger carries on top of the renaming above, so
# that name^dagger = phase * _dagger_name.get(name,name). Only needed for
# a name whose adjoint is a multiple of itself rather than another name:
# ISy is i*Sy, anti-Hermitian, so ISy^dagger = -ISy. Without it ISy was
# taken as Hermitian and every correlator daggering it (KPM, EX, TD, TDZ)
# came out exactly minus itself. A name in neither table is self-adjoint,
# which every other name the site types define is (Sx, Sz, N, F, the
# projectors, Sx2, ...).
_dagger_phase = {"ISy":-1.0}

def get_dagger(self,conjugate=True):
    """Return the dagger of a multioperator"""
    # Same accumulation fix as jordan_wigner(): build the flat term list
    # directly instead of combining one term at a time with "+".
    outterms = []
    for opi in self.op: # loop over terms
        n = len(opi) # number of terms in the product
        c = np.conjugate(opi[0]) # coefficient
        newterm = [c] # initialize
        for i in range(n-1,0,-1): # reversed: (AB...)^dagger = ...B^dagger A^dagger
            name = opi[i][0] # name
            jj = opi[i][1] # index
            name2 = _dagger_name.get(name,name)
            if name in _dagger_phase: c = c*_dagger_phase[name]
            newterm.append([name2,jj])
        newterm[0] = c
        outterms.append(newterm)
    out = MultiOperator(term=False)
    out.op = outterms
    out.i = len(outterms)-1
    return obj2MO(out) # return MO








