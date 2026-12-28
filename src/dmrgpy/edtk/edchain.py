from ..algebra import algebra
from .. import multioperator
from .. import entropy
import copy
import scipy.sparse as sparse
import scipy.sparse.linalg as slg
from .one2many import one2many
import numpy as np


def _operator_label(name):
    """A short, readable description of the operator a sector rejected.
    MultiOperator has no __repr__ of its own, and the default
    "<...object at 0x...>" says nothing, so name the terms instead."""
    if name is None: return "unnamed"
    if isinstance(name,str): return name
    op = getattr(name,"op",None)
    if op is None: return type(name).__name__
    terms = []
    for iop in op[0:4]: # a few terms is enough to recognize it by
        terms.append("*".join(str(t[0])+"["+str(t[1])+"]" for t in iop[1:]))
    out = " + ".join(t for t in terms if len(t)>0)
    if len(op)>4: out = out+" + ..."
    return out if len(out)>0 else type(name).__name__


def _diagonal_of(Q,name):
    """Diagonal of a conserved-charge operator, as a real array over the
    ED basis. A conserved quantity of a chain is diagonal in the
    occupation/Sz product basis by construction; anything else cannot
    define a sector as a set of basis states, so say so rather than
    quietly using its diagonal."""
    # never densified: the charge operator lives on the *full* Hilbert
    # space, so Q.todense() here would be a dim x dim complex array (2 GB
    # at the 14-site chains ED already handles comfortably) for something
    # that only ever needs its diagonal
    if sparse.issparse(Q):
        d = np.asarray(Q.diagonal()).ravel().copy()
        R = (Q - sparse.diags(d,format="csr")).tocoo()
        offdiag = np.max(np.abs(R.data)) if R.nnz>0 else 0.0
    else:
        Q = np.asarray(Q)
        d = np.diag(Q).copy()
        offdiag = np.max(np.abs(Q-np.diag(d)))
    if offdiag>1e-8:
        raise ValueError("the conserved quantity "+str(name)+" is not "
                "diagonal in the ED basis, so it does not define a sector")
    if np.max(np.abs(d.imag))>1e-8:
        raise ValueError("the conserved quantity "+str(name)+" is not real")
    return d.real


def _same_sector(a,b):
    """Whether two conserved sectors (dicts, or None for no sector) are
    the same, by value (statefile._same_sector)"""
    from ..statefile import _same_sector as same
    return same(a,b)


def _sector_label(sec):
    return str(dict(sec)) if sec else "none (the full space)"


def edoperator_matrix(MBO,op):
    """The matrix of the EDOperator op, for the ED object MBO. One built in
    another conserved sector is in another basis, also when the dimensions
    agree, and is refused with ValueError. The sectors are compared by
    value, as in EDchain.state_vector. An MPO of toMPO() is built from its
    recipe."""
    if is_mpo(op): return op.ed_matrix(MBO)
    mine = getattr(MBO,"conserved_sector",None)
    its = getattr(op.MBO,"conserved_sector",None)
    if op.MBO is not MBO and not _same_sector(mine,its):
        raise ValueError("this operator was built in the conserved sector %s "
                "and this chain is in %s, so its matrix is in another basis; "
                "build it again with toMPO(mode=\"ED\")"
                % (_sector_label(its),_sector_label(mine)))
    return op.SO


def is_mpo(op):
    """Whether op is an MPO operator of the DMRG backends (toMPO()), which
    the ED builds from its recipe (StaticOperator.ed_matrix)"""
    from ..multioperatortk.staticoperator import StaticOperator
    return isinstance(op,StaticOperator)


def is_built(op):
    """Whether op is an operator of toMPO(), of ED or of the DMRG backends,
    for edoperator_matrix"""
    return type(op)==EDOperator or is_mpo(op)


def _check_excited_keywords(name,method,solver):
    """The keywords of the DMRG excited-state search that an exact solve
    accepts and does not need: scale= and noise= of the penalty search,
    nguard= of method="state_averaged" (excited.py). Anything else raises
    TypeError, as on DMRG. These used to fall into a **kwargs: lowest_states
    swallowed every keyword, so a misspelled one ran, while
    lowest_eigenvalues refused purify= and scale=, which DMRG takes
    (2026-12-06 hole hunt, edstate-2)."""
    from ..excited import EXCITED_METHODS
    if method not in EXCITED_METHODS:
        raise ValueError("%s: unknown method %r, expected one of %s"
                         % (name,method,EXCITED_METHODS))
    allowed = {"nguard"} if method=="state_averaged" else {"scale","noise"}
    unknown = sorted(set(solver)-allowed)
    if unknown:
        raise TypeError("%s() got unexpected keyword argument(s) %s for "
                "method=%r" % (name,", ".join(unknown),method))


# get_diagonalized_hamiltonian diagonalizes a real Hamiltonian in real
# arithmetic. A switch only so that the complex route can be measured
# against it.
real_dense_eigh = True

# In a conserved sector, the matrix of a MultiOperator is built on the
# sector's basis states directly (edtk/sectorbuild.py) rather than on the
# full Hilbert space and then sliced. A switch only so that the slicing
# route can be measured against it.
direct_sector_build = True


class EDchain():
    """Generic class for an ED chain"""
    def __init__(self):
        self.operators = dict() # empty dictionary
        self._created = dict() # local matrices of create_operator
        self.localdim = [] # empty list
        self.computed_gs = False
        self.e0 = None # the solved ground energy; lowest_energy() reads it
        self.Identity = None # placeholder for identity
        self.EDHamiltonian = None # initialize as None
        self.Diagonalized_Hamiltonian = None # initialize as None
        self._kpm_emax_cache = None # (e0,emax) cache for the KPM dynamical correlator
        # Conserved-sector (quantum-number) targeting, off by default --
        # see set_conserved_sector() below and Many_Body_Chain.
        # set_conserved_sector(), which is the public entry point.
        self.conserved_sector = None # dict {name: target}, or None
        self._sector_cols = None # sorted full-space indices of the sector
        self._sector_charge = None # dict {name: (kind, charge table)}
        self._sector_moduli = dict() # {name: n} of the charges modulo n
    ##########################################
    # the product basis, digit by digit      #
    ##########################################
    # An ED basis state is a list of local digits, one per site, at the
    # full-space index sum_s digit_s*stride_s. The default is the order of
    # a Kronecker product, the last site running fastest; a class with
    # another order overrides digit_strides. A class that can describe a
    # single-site name by small matrices on the digits implements
    # local_operator, and then its operators are built inside a conserved
    # sector without the full space (edtk/sectorbuild.py).
    _maxdim = None # largest space this class builds, None for no cap
    def check_index_range(self):
        """Refuse a full space whose basis index does not fit in int64"""
        if self.full_dimension()>=2**62:
            raise ValueError("this chain has %d basis states, more than a "
                    "64-bit basis index holds, so ED cannot list a sector "
                    "of it; use DMRG instead" % self.full_dimension())
    def digit_strides(self):
        """Stride of every digit in the full-space index, as int64"""
        self.check_index_range()
        d = [int(x) for x in self.localdim]
        st = np.ones(len(d),dtype=np.int64)
        for s in range(len(d)-2,-1,-1): st[s] = st[s+1]*d[s+1]
        return st
    def full_dimension(self):
        """Dimension of the full Hilbert space, with no matrix built"""
        out = 1
        for x in self.localdim: out *= int(x)
        return out
    def local_operator(self,name,i):
        """The single-site name at site i as a sum of tensor products of
        local matrices: a list of products, each a list of (digit, d x d
        array). None when this class has no local description. Here, the
        names given to create_operator()"""
        if name=="Id": return [[]]
        a = self._created.get((name,i))
        return None if a is None else [[(i,a)]]
    def check_full_space(self):
        """Refuse to build on a full space above this class's cap"""
        if self._maxdim is None: return
        dim = self.full_dimension()
        if dim>self._maxdim:
            raise ValueError("Hilbert space dimension %d exceeds the maximum "
                    "allowed for ED (%d); set a conserved sector or use DMRG "
                    "instead" % (dim,self._maxdim))
    def full_from_local(self,products):
        """The full-space matrix of a sum of local tensor products"""
        from . import sectorbuild
        self.check_full_space()
        st = self.digit_strides()
        terms = []
        for prod in products:
            mats = dict()
            for (k,M) in prod:
                if not 0<=k<len(st): raise ValueError("no site %r on a "
                        "chain of %d" % (k,len(st)))
                mats[k] = mats[k]@M if k in mats else np.asarray(M)
            terms.append((1.0,[sectorbuild._Local(mats[k],st[k],
                    self.localdim[k],k) for k in sorted(mats)]))
        return sectorbuild.place_terms(self,terms).tocsc()
    ##########################################
    # conserved-sector (quantum number) mode #
    ##########################################
    def set_conserved_sector(self,qns,charges=None,moduli=None):
        """Confine this ED chain to one quantum-number sector.

        `qns` is a dict {name: target} (or None/{} to switch the sector
        off) and `charges` a dict {name: MultiOperator} giving the
        many-body operator each conserved quantity is measured by -- both
        supplied by the Many_Body_Chain this object was built for (see
        Many_Body_Chain.get_sector_charge_operators). `moduli` is
        {name: n} for the charges that are fixed modulo n only (the
        fermion parity, the clock charge of the parafermions).

        A conserved charge is diagonal in the ED product basis, so a
        sector is a set of basis states, kept as their sorted full-space
        indices (_sector_cols). Every many-body operator this object
        assembles from a MultiOperator is built on those states, so the
        eigensolver, the expectation values, the correlators and the
        dynamics all run inside the sector and nowhere else.

        When the charges are sums of single-site terms and the class has
        a local description of its operators, the states are enumerated
        site by site and the operators built by digit arithmetic
        (edtk/sectorbuild.py): nothing of the size of the full space is
        formed, and the cap of the class applies to the sector dimension.
        Otherwise the charges are read on the full space.
        """
        from . import sectorbuild
        # any cached matrix/spectrum was built for the previous sector
        self.EDHamiltonian = None
        self.Diagonalized_Hamiltonian = None
        self._kpm_emax_cache = None
        self.computed_gs = False
        self.e0 = None # the stored energy was that of the previous sector
        self._lowest_energy = None
        self.conserved_sector = None # cleared first: the charge operators
        self._sector_cols = None     # below must be assembled unrestricted
        self._sector_charge = None
        self._sector_moduli = dict(moduli or {})
        if not qns: return # sector targeting off, nothing else to do
        charges = charges or dict()
        if not charges:
            raise NotImplementedError(
                "this ED backend defines no conserved quantities, so it "
                "cannot target the sector "+str(dict(qns)))
        unknown = [k for k in qns if k not in charges]
        if len(unknown)>0:
            raise ValueError(
                "unknown conserved quantity "+str(unknown)+" for this chain; "
                "it offers "+str(sorted(charges)))
        tables = None
        if direct_sector_build:
            tables = dict()
            for k in sorted(qns):
                t = sectorbuild.local_charge(self,charges[k])
                if t is None: tables = None ; break
                tables[k] = ("local",t)
        if tables is not None: # site by site, nothing on the full space
            cols = sectorbuild.sector_states(self,qns,
                    {k:tables[k][1] for k in tables},maxdim=self._maxdim,
                    moduli=self._sector_moduli)
        else: # the charges read on the full space
            self.check_full_space()
            sel = None
            tables = dict()
            for k in sorted(qns):
                Q = multioperator.MO2matrix(charges[k],self) # full space
                q = _diagonal_of(Q,k) # values on the basis states
                tables[k] = ("full",q)
                d = q-float(qns[k])
                if k in self._sector_moduli:
                    d = d-self._sector_moduli[k]*np.rint(
                            d/self._sector_moduli[k])
                si = np.abs(d)<1e-6
                sel = si if sel is None else (sel & si)
            cols = np.flatnonzero(sel).astype(np.int64)
        if len(cols)==0:
            raise ValueError(
                "empty sector "+str(dict(qns))+": no basis state of this "
                "chain carries those quantum numbers")
        self._sector_charge = tables
        self._sector_cols = cols
        self.conserved_sector = {k:qns[k] for k in qns}
    def sector_charge_of(self,k,idx):
        """The conserved quantity k on the full-space basis states idx, a
        charge modulo n as 0,...,n-1"""
        from . import sectorbuild
        kind,t = self._sector_charge[k]
        idx = np.asarray(idx,dtype=np.int64)
        if kind=="full": q = t[idx]
        else: q = sectorbuild.charge_values(t,self.digit_strides(),idx)
        n = self._sector_moduli.get(k)
        return q if n is None else np.rint(q)%n
    def sector_dimension(self):
        """Dimension of the space this chain actually works in -- the size
        of the conserved sector if one is set, the full Hilbert space
        otherwise"""
        if self._sector_cols is None:
            self.check_full_space() # every caller builds on this space
            return self.full_dimension()
        return len(self._sector_cols)
    def sector_nonconserving(self,A,tol=1e-10):
        """Names of the conserved quantities the full-space many-body
        matrix A does not commute with (empty when no sector is set). The
        charges are diagonal, so this is just "does A connect two basis
        states of different charge", checked on A's own nonzero entries."""
        if self._sector_charge is None: return []
        M = A.tocoo() if sparse.issparse(A) else sparse.coo_matrix(np.asarray(A))
        if M.nnz==0: return []
        data = np.asarray(M.data)
        # relative threshold: a term that cancelled exactly against
        # another one (the S+S+/S-S- pair of Sx.Sx+Sy.Sy) leaves rounding
        # dust behind, and that dust is not a symmetry violation
        big = np.abs(data)>tol*max(np.max(np.abs(data)),1.0)
        rows,cols = np.asarray(M.row)[big],np.asarray(M.col)[big]
        out = []
        for k in sorted(self._sector_charge):
            if np.any(np.abs(self.sector_charge_of(k,rows)
                             -self.sector_charge_of(k,cols))>1e-9):
                out.append(k)
        return out
    def sector_restrict(self,A,name=None):
        """Restrict an assembled full-space many-body operator to the
        conserved sector, refusing the ones that do not conserve it.

        Refusing rather than silently projecting matches what the DMRG
        backends do with a flux-violating operator, and it is not merely
        cosmetic: P.A.P is exact for a static expectation value but
        wrong for anything that applies A and then propagates (the KPM
        correlator of C/S+ inside a fixed-charge sector would come back as
        a clean, wrong zero instead of an error."""
        if self._sector_cols is None: return A # no sector, nothing to do
        self._refuse_nonconserving(self.sector_nonconserving(A),name)
        sel = self._sector_cols
        return A[sel,:][:,sel] # the sector's submatrix
    def _refuse_nonconserving(self,bad,name):
        if len(bad)>0:
            raise ValueError(
                "this operator ("+_operator_label(name)+") does not conserve "
                +str(bad)+", which the conserved sector "
                +str(self.conserved_sector)+" fixes. Measure it after "
                "clearing the sector with set_conserved_sector().")
    def operator_matrix(self,MO,name=None):
        """The matrix of the MultiOperator MO in this chain's basis: the
        full space, or the conserved sector when one is set, where an
        operator that changes a fixed charge is refused.

        In a sector the matrix is built on the sector's basis states
        directly (edtk/sectorbuild.py). The refusal is decided on the
        entries that connect the sector to the rest, summed over all terms,
        in both directions; an operator that changes a charge only between
        states outside the sector is zero in it, and is not refused. An
        operator with a factor that has no local description is built on
        the full space and sliced."""
        if name is None: name = MO
        if self._sector_cols is not None and direct_sector_build:
            from . import sectorbuild
            got = sectorbuild.sector_matrix(self,MO)
            if got is not None:
                A,bad = got
                self._refuse_nonconserving(bad,name)
                return A
            if self._maxdim is not None \
                    and self.full_dimension()>self._maxdim:
                miss = sectorbuild.first_without_local(self,MO)
                raise ValueError("the ED backend cannot build %s in the "
                        "conserved sector %s: its factor %r on site %r is "
                        "known only on the full Hilbert space, whose "
                        "dimension %d is above the cap of %d"
                        % (_operator_label(name),self.conserved_sector,
                           miss[0],miss[1],self.full_dimension(),
                           self._maxdim))
        return self.sector_restrict(multioperator.MO2matrix(MO,self),name)
    def sector_embed(self,v):
        """Scatter a vector living in the conserved sector back into the
        full Hilbert space, padding with the zeros the sector forbids"""
        if self._sector_cols is None: return v
        self.check_full_space()
        out = np.zeros(self.full_dimension(),dtype=np.complex128)
        out[self._sector_cols] = v
        return out
    def get_operator(self,name,i=0):
        """Return an operator"""
        if type(name)==multioperator.MultiOperator: # input is a MO
            return self.operator_matrix(name)
        elif type(name)==str: # string
            return self.operators[(name,i)] # return the operator
        elif is_built(name):
            return edoperator_matrix(self,name)
        else: # unrecognized type
            raise TypeError("the ED backend cannot build an operator from "
                    "%r (%s): expected a MultiOperator, an EDOperator or a "
                    "single-site name" % (name,type(name).__name__))
    def get_hamiltonian(self):
        """Return the Hamiltonian"""
        if self.EDHamiltonian is None:
            h = self.hamiltonian
            out = self.get_operator(h) # return operator
            self.EDHamiltonian = out
            return out
        else: return self.EDHamiltonian
    def get_diagonalized_hamiltonian(self):
        """Return Hamiltonian in diagonal form, eigenvalues and eigenvectors.

        A Hamiltonian whose stored entries are all real is diagonalized in
        real arithmetic, several times cheaper, and the eigenvectors are
        returned complex128 as before. Inside a degenerate level the real
        eigh picks another basis than the complex one; every consumer
        (the Lehmann sums of edtk/dynamics.py at T=0 and T>0) sums over
        whole levels, so it does not depend on it."""
        if self.Diagonalized_Hamiltonian is None:
            from . import eigenblocks
            h = self.get_hamiltonian()
            if h.shape[0]<=algebra.maxsize: # the cap of the dense view
                be = eigenblocks.of_ed(self) # None when H is one block
                if be is not None:
                    self.Diagonalized_Hamiltonian = (be.e,be.dense())
                    return self.Diagonalized_Hamiltonian
            h = self.get_hamiltonian() # get the Hamiltonian
            hr = algebra._real_matrix(h) if real_dense_eigh else None
            if hr is not None: # real symmetric: real eigenvectors
                emu,vs = algebra.eigh(hr)
                vs = np.asarray(vs).astype(np.complex128)
            else: emu,vs = algebra.eigh(h) # eigenvectors and eigenvalues
            self.Diagonalized_Hamiltonian = (emu,vs) # store
            return (emu,vs)
        else: return self.Diagonalized_Hamiltonian
    def gs_energy(self):
        """Return ground state energy. A chain that has not solved solves
        once for the energy and the state together (get_gs_array), so a
        gs_energy() followed by a read of the state costs one solve, not
        two; after a solve the stored energy is returned. A state set with
        set_gs() does not change the answer, the lowest eigenvalue."""
        if not self.computed_gs:
            self.get_gs_array()
            return self.e0
        if self.e0 is not None: return self.e0
        return self.get_excited(n=1)[0] # a set state, and no solve yet
    def get_gs(self,array_mode=True):
        """Get the ground state"""
#        if array_mode: 
#            print("This will be deprecated")
#            return self.get_gs_array()
#        else: 
        return State(self.get_gs_array(),self)
    def get_gs_array(self):
        """Get ground state wavefunction"""
        if self.computed_gs: return self.wf0
        else: 
#          print("Computing GS")
#          e0,wf0 = algebra.ground_state(self.get_hamiltonian())
          # n=1: the deflated solver pays one round per level asked for,
          # and only the lowest one is kept
          (es,ws) = algebra.lowest_states(self.get_hamiltonian(),n=1)
          e0 = es[0]
          wf0 = ws[0]
          self.wf0 = wf0
          self.e0 = e0
          self.computed_gs = True
          self._injected_state = False # a solve replaces a set_gs() state
          return self.wf0
    def state_given(self):
        """Whether the state that is measured was given with set_gs()"""
        return getattr(self,"_injected_state",False)
    def level_matrix(self):
        """The matrix whose lowest level is the ground state of this chain"""
        return self.get_hamiltonian()
    def level_blocks(self):
        """The BlockEigen that holds the ground level submode="ED" averages
        over at T=0, for a Hermitian H; None when a state was given with
        set_gs(), which is then the one that is measured"""
        if getattr(self,"_injected_state",False): return None
        from .eigenblocks import all_pairs
        return all_pairs(self)
    def lowest_energy(self):
        """The lowest eigenvalue of the Hamiltonian, without touching the
        stored state: the bottom of the KPM window whatever state is
        measured. e0 is that number once this chain has solved; after a
        set_gs() on a chain that never did, it used to be None, and the ED
        KPM, TD, CVM and ROOTN routes raised TypeError on it."""
        if self.e0 is not None: return self.e0
        if getattr(self,"_lowest_energy",None) is None:
            (es,ws) = algebra.lowest_states(self.get_hamiltonian(),n=1)
            e0 = complex(es[0]) # complex for a non-Hermitian H, as self.e0
            self._lowest_energy = e0 if e0.imag else e0.real
        return self._lowest_energy
    def vev(self,op,T=0.,npow=1,wf=None,**kwargs):
        """Return a vacuum expectation value <GS|op^npow|GS>, or
        <wf|op^npow|wf>/<wf|wf> for an explicit state wf: the state is read
        as the ray wf/||wf|| (groundstate.unit_copy), as on every DMRG
        backend (vev.py::multi_vev), and a zero state raises ValueError.
        It used to return the raw <wf|op^npow|wf>, off by the factor
        <wf|wf> (2026-12-06 hole hunt, edstate-1). A state of another
        conserved sector than this object's raises ValueError rather than
        being read in the wrong basis (edstate-3).

        kwargs are read only at T>0, where they go to thermal_vev_ex (n=);
        at T=0 an unknown keyword raises TypeError, as on DMRG. A
        near-miss such as wf0= used to be dropped, and the call answered
        for the ground state (edstate-2).

        npow is a real parameter here rather than something swallowed by
        **kwargs: Many_Body_Chain.vev(MO,npow=n,mode="ED") forwards it
        straight into this method, the DMRG side honours it
        (vev.py::multi_vev -> Chain::vev), and gs_energy_fluctuation()
        is built out of sqrt(|<H^2>-<H>^2|), so dropping it here turned
        that into sqrt(|<H>-<H>^2|) -- a number with no meaning that is
        large and plausible-looking rather than ~0 on an exact
        eigenstate. npow==0 returns 1.0, matching multi_vev's own early
        return for the same case.
        """
        npow = int(npow)
        if npow<0:
            raise ValueError("npow must be >= 0, got "+repr(npow))
        if T==0.: # zero temperature
            if kwargs:
                raise TypeError("vev() got unexpected keyword argument(s) "
                        +", ".join(sorted(kwargs))+" (a state is wf=)")
            if npow==0: return 1.0 # <GS|1|GS>, same as vev.py::multi_vev
            if wf is None: wf0 = self.get_gs_array()
            else:
                from ..groundstate import unit_copy
                wf0 = unit_copy(State(self.state_vector(wf,"vev"),self)).v
            if npow==1 and type(op)==EDOperator and op.MBO is self:
                out = op.expectation(wf0) # no matrix, where it can
                if out is not None: return out
            op = self.MO2matrix(op) # return operator
            # apply the operator npow times to the state rather than
            # forming op^npow: the matrix is (sector) Hilbert-space sized
            # and sparse, the state is a single vector
            wf = wf0
            for i in range(npow-1): wf = op@wf
            return algebra.braket_wAw(wf,op,wi=wf0)
        else: # finite temperature
            if wf is not None:
                raise ValueError("vev: wf= and T>0 exclude each other")
            if npow!=1: # the matrix of the power, for the trace
                if npow==0: return 1.0
                op1 = op = self.MO2matrix(op)
                for i in range(npow-1): op = op1@op
            from ..vevtk.thermalvev import thermal_vev_ex
            return thermal_vev_ex(self,op,T=T,**kwargs) # return thermal VEV
    def _check_states_fit(self,name,n,h):
        """More states than the space of the solve holds (the sector, if
        one is set) raise ValueError, as on DMRG (excited.py, which counts
        the full space). The ED answer used to be cut to the dimension
        with no word (2026-12-06 hole hunt, left open); a caller that
        grows n until a level closes stops at sector_dimension()."""
        dim = h.shape[0]
        if n>dim:
            raise ValueError("%s: asked for %d states, but the space of "
                    "this chain (conserved sector %s) has dimension %d"
                    % (name,n,_sector_label(getattr(self,"conserved_sector",
                                                    None)),dim))
    def get_excited(self,n=2,purify=True,method="penalty",**solver):
        """The n lowest eigenvalues, one per eigenstate. The keywords are
        those of the DMRG get_excited (excited.py), so one call runs on
        both; the solver keywords change nothing on an exact solve, and an
        unknown keyword raises TypeError (see _check_excited_keywords)."""
        _check_excited_keywords("get_excited",method,solver)
        h = self.get_hamiltonian()
        self._check_states_fit("get_excited",n,h)
        return algebra.lowest_eigenvalues(h,n=n)
    def get_excited_states(self,n=2,purify=True,method="penalty",**solver):
        """The n lowest eigenvalues and their eigenstates, with the
        keywords of the DMRG get_excited_states, as get_excited above."""
        _check_excited_keywords("get_excited_states",method,solver)
        h = self.get_hamiltonian()
        self._check_states_fit("get_excited_states",n,h)
        (es,ws) = algebra.lowest_states(h,n=n)
        ws = [State(w,self) for w in ws] # transform to states
        return (es,ws)
    def state_vector(self,wf,what="this call"):
        """The vector of the ED state wf in this object's basis.

        An ED State keeps the ED object it was solved on, and so its
        conserved sector. A State of another sector is written on this
        chain's space (_from_sector), and refused with ValueError naming
        both when it has weight outside of it, also when the two sectors
        have the same dimension (Sz=+k and Sz=-k, Nf=k and Nf=n-k), where
        the vector used to be read in the wrong basis with no error (2026-12-06 hole
        hunt, edstate-3). The sectors are compared by value, never by
        object: set_hamiltonian() rebuilds the ED object, and a state of
        the same sector stays valid. A bare array has no sector and is
        taken by its dimension."""
        if isinstance(wf,State):
            mine = getattr(self,"conserved_sector",None)
            its = getattr(wf.MBO,"conserved_sector",None)
            here = getattr(self,"site_codes",None)
            there = getattr(wf.MBO,"site_codes",None)
            # a native spinful site (code 1) is two spinless ones (code 0)
            # in the order of the interleaved chain, in one ED basis
            modes = lambda s: [c for x in s for c in ((0,0) if x==1 else (x,))]
            if here is not None and there is not None \
                    and modes(here)!=modes(there):
                raise ValueError("%s: this state belongs to a chain with "
                        "sites %s and this chain has sites %s, so its vector "
                        "is in another basis" % (what,list(there),list(here)))
            v = wf.v
            if wf.MBO is not self and not _same_sector(mine,its):
                v = self._from_sector(v,wf.MBO,what)
        elif isinstance(wf,np.ndarray): v = wf
        else: raise TypeError("%s: an ED state must be an ED State or an "
                "array, got %s" % (what,type(wf).__name__))
        dim = self.sector_dimension()
        if np.asarray(v).shape[0]!=dim:
            raise ValueError("%s: the state has dimension %d and the space "
                    "of this chain (conserved sector %s) has dimension %d"
                    % (what,np.asarray(v).shape[0],
                       _sector_label(getattr(self,"conserved_sector",None)),
                       dim))
        return v
    def _from_sector(self,v,ed,what):
        """The vector v of the sector of the ED object ed, a chain with the
        same sites, in the space of this one. Weight outside the sector of
        this chain is refused, as mpsinterop.SECTOR_IMPORT_TOL does for an
        MPS"""
        v = np.asarray(v).reshape(-1)
        cols = getattr(ed,"_sector_cols",None)
        if cols is not None and len(cols)==len(v): # on the full space
            self.check_full_space()
            full = np.zeros(self.full_dimension(),dtype=np.complex128)
            full[cols] = v
            v = full
        mine = self._sector_cols
        if mine is None or len(v)!=self.full_dimension(): return v
        out = v[mine]
        total = np.sum(np.abs(v)**2)
        from ..mpsinterop import SECTOR_IMPORT_TOL
        if total>0. and total-np.sum(np.abs(out)**2)>SECTOR_IMPORT_TOL*total:
            raise ValueError("%s: the state, of the conserved sector %s, "
                    "has weight outside the sector %s of this chain. "
                    "Measure it in its own sector, or compute it again in "
                    "this one"
                    % (what,_sector_label(ed.conserved_sector),
                       _sector_label(self.conserved_sector)))
        return out
    def create_operator(self,a,i=None,name=None):
        """Create the different operators"""
        ns = self.localdim # local dimensions
        if name is None: raise ValueError("create_operator needs a name")
        if i is None: raise ValueError("create_operator needs a site index i")
        if a.shape[0]!=ns[i]: raise ValueError("create_operator: matrix of "
                "dimension %d does not match the local dimension %d of "
                "site %d" % (a.shape[0],ns[i],i))
        # create operators in each site
        ids = [np.identity(n,dtype=np.complex128) for n in ns] # identities
        op = one2many(ids,a,i) # one to many body
        self.operators[(name,i)] = op # store in the dictionary
        # ...and its local matrix, which local_operator() describes it by
        self._created[(name,i)] = np.array(a,dtype=np.complex128)
        self.__dict__.pop("_local_cache",None) # sectorbuild's cache
    def get_identity(self):
        if self.Identity is None:
            self.check_full_space()
            self.Identity = sparse.identity(self.full_dimension(),
                    dtype=np.complex128,format="csc")
        return self.Identity
    def get_dynamical_correlator(self,**kwargs):
        from . import dynamics
        return dynamics.get_dynamical_correlator(self,**kwargs)
    def get_distribution(self,**kwargs):
        """Return a certain distribution"""
        from . import distribution
        return distribution.get_distribution(self,**kwargs)
    def exponential(self,h,wf):
        """exp(h)|wf>, with h built in this object's sector (state_vector
        refuses a state of another one)"""
        v = self.state_vector(wf,"exponential")
        h = sparse.csr_matrix(self.MO2matrix(h)) # convert to matrix
        dim = h.shape[0]
        # the cost of expm_multiply grows with the norm of h, and that of
        # the dense exponential is about 10 dim^3
        if dim<=algebra.maxsize and \
                algebra._infinity_norm(h)*h.nnz>10.*float(dim)**3:
            return State(algebra.expm(h)@v,self)
        return State(slg.expm_multiply(h,v),self)
    def get_ED_obj(self): return self
    def MO2matrix(self,m): 
        if is_built(m): return edoperator_matrix(self,m)
        if multioperator.isnumber(m): # a number times the identity
            m = multioperator.MultiOperator(c=m)
        return self.operator_matrix(m)
    def overlap(self,wf1,wf2):
        # State() rather than a bare wf1.dot(wf2): an mps.MPS reaching
        # here (a caller that resolved the backend from self.mode rather
        # than from the wavefunction) would otherwise recurse forever,
        # since MPS.dot calls back into Many_Body_Chain.overlap. Failing
        # in the constructor names the problem instead.
        return State(wf1,self).dot(State(wf2,self))
    def applyoperator(self,A,wf): 
        wf = State(wf,self)
        return A*wf #return self.MO2matrix(A)@wf
    def random_state(self):
        """Return a random state"""
        n = self.sector_dimension() # dimension (of the sector, if one is set)
        v = np.random.random(n)-.5 + 1j*(np.random.random(n)-.5)
        return State(v,self).normalize() # return the state
    def is_hermitian(self,A):
        """Whether A is Hermitian, decided exactly on its matrix in this
        chain's basis (restricted to the sector, if one is set). It needs
        nothing from get_dagger(), so it is exact for names off
        canonical.py's parity table too, and it makes an ED State's MBO
        answer the question disentangle_manifold asks of it (2026-09-24c
        audit, finding 18)."""
        return algebra.is_hermitian(self.MO2matrix(A))
    def is_zero_operator(self,A):
        """Whether A is the zero operator, decided exactly on its matrix in
        this chain's basis (restricted to the sector, if one is set), and
        relative to A's own size: ||A||_F <= 1e-10*cmax*||Id||_F, cmax the
        largest raw coefficient of A, the same rtol as is_hermitian above.
        It used to be |Tr(A A^dagger)| < 1e-8, absolute, so a difference
        A^dagger-B of two operators below about sqrt(2e-8/dim) in size
        passed as zero whatever the pair (2026-09-25b audit, finding 16).
        An operator with no terms, or only zero coefficients, is zero; an
        EDOperator carries no coefficients to scale by, so only an exactly
        zero matrix is zero there."""
        m = self.obj2matrix(A)
        if isinstance(A,multioperator.MultiOperator):
            cmax = max([abs(t[0]) for t in A.op]+[0.])
            scale = cmax*np.sqrt(m.shape[0]) # cmax*||Id||_F
        else: scale = 0.
        return algebra.is_zero_matrix(m,scale)
    def obj2matrix(self,a):
        return obj2matrix(self,a)
    def applyinverse(self,A,wf):
        """Apply inverse, A is the matrix, wf the wavefunction"""
        return wf.applyinverse(A)




class State():
    """This is a dummy class to contain states"""
    def __init__(self,v,MBO):
        if isinstance(v,State):
            self.v = v.v.copy()
            self.MBO = v.MBO
        else:
            self.v = v # store the vector
            self.MBO = MBO # store the many-body object
        self.mode = "ED" # exact diagonalization mode
    def save(self,name):
        """Write this vector to the file `name` (.npz is added when
        missing), to be read back with chain.load_state(name). The state
        does not know its chain, so the file has no site list;
        chain.save_state(wf,name) writes one."""
        from .. import statefile
        return statefile.save_state(self,name)
    def __rmul__(self,a):
        """Multiply by something"""
        from ..algebra.algebra import ismatrix
        if type(a)==multioperator.MultiOperator: # multioperator
            w = None
            # term by term on the vector, with no matrix assembled, where
            # no conserved sector is set (sector_restrict, which refuses an
            # operator that changes the charge, works on the matrix)
            if multioperator.matrix_free_apply \
                    and getattr(self.MBO,"_sector_cols",None) is None:
                w = multioperator.apply_to_vector(a,self.MBO,self.v)
            if w is None:
                A = self.MBO.MO2matrix(a)  # get the matrix
                w = A@self.v # multiply
            return type(self)(w,self.MBO) # create a new object
        elif multioperator.isnumber(a):
            w = a*self.v # multiply
            return type(self)(w,self.MBO) # create a new object
        elif ismatrix(a):
            if a.shape[1]!=self.v.shape[0] \
                    and getattr(self.MBO,"conserved_sector",None):
                # a many-body matrix built on the full Hilbert space met a
                # wavefunction confined to a sector: the usual cause is an
                # operator that changes the conserved charge (C, S+), which
                # has no representation inside the sector at all
                raise ValueError(
                    "this matrix acts on the full Hilbert space (dimension "
                    +str(a.shape[1])+") but the wavefunction lives in the "
                    "conserved sector "+str(self.MBO.conserved_sector)
                    +" (dimension "+str(self.v.shape[0])+"). Clear the sector "
                    "with set_conserved_sector() to apply it.")
            w = a@self.v
            return type(self)(w,self.MBO) # create a new object
        else: raise TypeError("cannot multiply an ED State by "
                "an object of type %s" % type(a).__name__) # not implemented
    def __radd__(self,a): return self + a # sum() starts from 0
    def __add__(self,a):
        if multioperator.isnumber(a) and a==0: return self # as MPS
        if isinstance(a,State):
            if self._orthogonal_sectors(a,"the sum"):
                raise ValueError("the sum of two ED states of the "
                        "conserved sectors %s and %s is in neither"
                        % (_sector_label(self.MBO.conserved_sector),
                           _sector_label(a.MBO.conserved_sector)))
            return type(self)(self.v + a.v,self.MBO)
        from ..mpssum import MPSSum
        if isinstance(a,MPSSum): return NotImplemented # MPSSum.__radd__
        raise TypeError("cannot add an object of type %s "
                "to an ED State" % type(a).__name__)
    def get_fermionic_parity(self,**kwargs):
        from ..fermionicparity import get_fermionic_parity
        return get_fermionic_parity(self,**kwargs) # parity of the state
    def get_conjugate(self):
        out = self.copy()
        out.v = np.conjugate(self.v) # conjugate wavefunction
        return out
    def __mul__(self,x):
        if multioperator.isnumber(x): 
            return type(self)(x*self.v,self.MBO)
        else: raise TypeError("cannot multiply an ED State by "
                "an object of type %s" % type(x).__name__)
    def __truediv__(self,a):
        if multioperator.isnumber(a): # number
          return (1./a)*self
        else: raise TypeError("cannot divide an ED State by "
                "an object of type %s" % type(a).__name__)
    def __sub__(self,a):
        return self + (-1)*a
    def __neg__(self):
        return (-1)*self
    def overlap(self,a):
        if isinstance(a,State): # state object
            return self.dot(a)
        else: raise TypeError("overlap of an ED State with an "
                "object of type %s" % type(a).__name__) # not implemented
    def copy(self):
        from copy import deepcopy
        return deepcopy(self)
    def _orthogonal_sectors(self,a,what):
        """True when self and the State a live in conserved sectors that
        fix the same charges to different values, so that they are exactly
        orthogonal; False when the sectors are the same. Any other pair
        (a sector against the full space, or two sectors that fix
        different charges) has no common basis here and raises ValueError.
        The vectors used to be contracted entry by entry whatever their
        sectors: the ground states of Sz=+2 and Sz=-2 on 6 spins gave an
        overlap of 0.439 for an exact 0 (2026-12-06 hole hunt,
        edstate-3)."""
        sa = getattr(self.MBO,"conserved_sector",None)
        sb = getattr(a.MBO,"conserved_sector",None)
        if self.MBO is a.MBO or _same_sector(sa,sb): return False
        if sa and sb and set(sa)==set(sb): return True
        raise ValueError("%s of two ED states of the conserved sectors %s "
                "and %s, which have no common basis"
                % (what,_sector_label(sa),_sector_label(sb)))
    def dot(self,a):
        if isinstance(a,State) and self._orthogonal_sectors(a,"overlap"):
            return 0.0j # charge eigenstates of different charge
        return np.sum(np.conjugate(self.v)*a.v)
    def aMb(self,M,b): return self.dot(M*b)
    def normalize(self,tol=1e-8):
        """The normalized state, or None, with the same printed warning
        as MPS.normalize, when the norm is not above `tol`.

        The same signature and contract as mps.py's MPS.normalize, which
        docs/user_guide.md documents for every backend: this one took no
        tol, so the documented wf.normalize(tol=1e-8) raised TypeError on
        mode="ED", and it returned None silently (2026-09-25b audit,
        finding 22). `tol` is an absolute floor on the norm, and the None
        return is a protocol, not only a failure: krylov.gram_smith_single
        relies on it to drop a linearly dependent vector, whose input it
        normalizes to 1 first, so the floor is relative there. A caller
        whose state has another scale -- H|psi> with H in small units --
        either passes tol relative to that scale or divides by the norm
        itself; lowering the default instead would normalize a state that
        is zero by cancellation into roundoff noise."""
        norm = np.sqrt(self.dot(self).real) # norm
        if norm>tol: return self/norm
        else:
            print("WARNING, state is not normalizable. Returning None")
            return None
    def norm(self):
        """sqrt(<psi|psi>), as MPS.norm."""
        return np.sqrt(self.dot(self).real)
    def get_dm(self,**kwargs):
        """The one-body density matrix, dmtk/densitymatrix.py"""
        from ..dmtk.densitymatrix import dm
        return dm(self,**kwargs)
    def get_entropy(self,b=None):
        """The entanglement entropy at the bond right of the site b, or its
        mean over the bonds"""
        if b is None:
            return np.mean(entropy.all_bond_entropies(self.MBO,self))
        return self.get_bond_entropy(b)
    def get_bond_entropy(self,i,j=None):
        """The entanglement entropy at the bond of two adjacent sites"""
        return entropy.bond_entropy(self.MBO,self,i,i+1 if j is None else j)
    def get_site_entropy(self,i):
        """The entropy of a site with the rest"""
        return entropy.site_entropy(self.MBO,self,i)
    def get_pair_entropy(self,i,j):
        """The entropy of two sites with the rest"""
        return entropy.pair_entropy(self.MBO,self,i,j)
    def get_mutual_information(self,i,j):
        """The mutual information of two sites"""
        return entropy.mutual_information(self.MBO,self,i,j)
    def get_CFT_central_charge(self):
        return entropy.central_charge(self)
    def _on_full_space(self):
        """The state of a conserved sector on the space of every sector,
        where the C of the ED object act"""
        if getattr(self.MBO,"_sector_cols",None) is None: return self
        ed = copy.copy(self.MBO)
        ed.set_conserved_sector(None)
        return type(self)(ed.state_vector(self,"a state of a sector"),ed)
    def get_correlation_matrix(self,**kwargs):
        from .. import entanglement
        wf = self._on_full_space()
        return entanglement.get_correlation_matrix(wf.MBO,wf=wf,**kwargs)
    def get_correlation_entropy_density(self,**kwargs):
        from .. import entanglement
        wf = self._on_full_space()
        return entanglement.get_correlation_entropy_density(wf.MBO,
                 wf=wf,**kwargs)
    def get_correlation_entropy(self,**kwargs):
        from .. import entanglement
        return entanglement.get_correlation_entropy_from_wf(
                 self._on_full_space(),**kwargs)
    def get_four_correlation_tensor(self,**kwargs):
        """ED has no MPS to sweep or fold, so only ctmode="explicit"
        applies. It is forced rather than defaulted -- but via kwargs, so a
        caller who passes ctmode explicitly gets a clear error (or, for
        "explicit", just works) instead of TypeError: got multiple values
        for keyword argument 'ctmode', which is what a hardcoded keyword
        used to raise for any caller that named the mode at all."""
        from .. import entanglement
        ctmode = kwargs.pop("ctmode", "explicit")
        if ctmode not in (None, "explicit"):
            raise ValueError(
                "get_four_correlation_tensor: ctmode={!r} is not available "
                "for an ED-backed wavefunction; only \"explicit\" is".format(
                    ctmode))
        return entanglement.get_four_correlation_tensor(self,
                                    ctmode="explicit",**kwargs)
    def applyinverse(self,a,delta=None,maxn=None):
        """A^-1|self>, solved exactly. delta= and maxn= are the tolerance
        and the iteration cap of the DMRG solve
        (mpsalgebra.applyinverse_dmrg), taken by name so that one call runs
        on both and a misspelled keyword raises TypeError; they used to
        fall into a **kwargs that nothing read (2026-12-06 hole hunt,
        edstate-2)."""
        if multioperator.isnumber(a): return (1./a)*self # a times identity
        if type(a)==multioperator.MultiOperator or is_mpo(a):
            A = self.MBO.MO2matrix(a)  # get the matrix
        elif type(a)==EDOperator: # multioperator
            A = a.SO  # get the matrix
            if isinstance(a.MBO,EDchain): # in the space of the operator
                v = a.MBO.state_vector(self,"applyinverse")
                return type(self)(algebra.applyinverse(A,v),a.MBO)
        else: raise TypeError("applyinverse takes a MultiOperator "
                "or an EDOperator, got %s" % type(a).__name__)
        w = algebra.applyinverse(A,self.v)
        return type(self)(w,self.MBO) # create a new object



def obj2matrix(self,a):
    """ Transform to a matrix, self is an MBO and a the object to transform"""
    if type(a)==multioperator.MultiOperator or multioperator.isnumber(a):
        return self.MO2matrix(a)  # get the matrix
    elif is_built(a): # an operator of toMPO()
        return edoperator_matrix(self,a)  # get the matrix
    else: raise TypeError("obj2matrix takes a MultiOperator or "
            "an EDOperator, got %s" % type(a).__name__)




class EDOperator():
    """This is a dummy class for operators, so that it resembles the
    tensor network Static Operator. Useful for testing purposes"""
    def __init__(self,MO,MBO):
        """Init, takes as input a multioperator, or a number c for c
        times the identity, and the MBO"""
        self.MBO = MBO # store the many-body object
        self._SO = None # the matrix, see SO
        self._terms = None # its terms, while it is not built
        self._read = False # whether expectation() was called
        if multioperator.isnumber(MO): MO = multioperator.MultiOperator(c=MO)
        if type(MO)==multioperator.MultiOperator: # multioperator
            # on the full space the terms are resolved here, which refuses a
            # wrong name or site, and the matrix is built when SO is read:
            # an expectation value does not need it (EDchain.vev)
            if isinstance(MBO,EDchain) and MBO._sector_cols is None \
                    and multioperator.local_build:
                from . import sectorbuild
                self._terms = sectorbuild.full_terms(MBO,MO)
            if self._terms is None: # generate the static operator
                self.SO = MBO.get_operator(MO)
        elif is_built(MO):
            self.SO = edoperator_matrix(MBO,MO).copy() # dummy copy
        else:
            raise TypeError(
                "EDOperator takes a MultiOperator or an operator of "
                "toMPO(), got "+type(MO).__name__+". An operator built on "
                "julia_live cannot be reused under mode=\"ED\"; build it "
                "with toMPO(mode=\"ED\"), or pass the MultiOperator "
                "itself.")
    @property
    def SO(self):
        """The matrix of the operator"""
        if self._SO is None:
            from . import sectorbuild
            A = sectorbuild.place_terms(self.MBO,self._terms)
            fmt = getattr(self.MBO.get_identity(),"format",None)
            self.SO = A.tocsc() if fmt=="csc" else A # as MO2matrix
        return self._SO
    @SO.setter
    def SO(self,A): self._SO,self._terms = A,None
    def expectation(self,v):
        """<v|O|v> for a vector v, from the terms of an operator whose
        matrix is not built yet; None when it takes the matrix, which is
        so from the second call on: an operator that is kept pays for it"""
        if self._terms is None or self._read: return None
        self._read = True
        from . import sectorbuild
        return sectorbuild.expectation(self.MBO,self._terms,v)
    def __add__(self,a):
        if multioperator.isnumber(a): # adding a number
            out = self.copy() # make a copy
            # identity of the operator's own dimension, which is the
            # conserved sector's rather than the full Hilbert space's
            # whenever this operator was built inside one
            o = self.SO + a*sparse.identity(self.SO.shape[0],
                                            dtype=np.complex128)
            out.SO = o.copy()
            return out # return 
        elif type(a)==EDOperator:
            out = self.copy() # make a copy
            out.SO = self.SO + edoperator_matrix(self.MBO,a)
            return out
        else:
            raise TypeError("cannot add an object of type %s "
                    "to an EDOperator" % type(a).__name__)
    def __radd__(self,a): return self + a # commutative
    def __sub__(self,a): return self + (-1)*a # commutative
    def __rsub__(self,a): return -self + a # commutative
    def __neg__(self): return (-1)*self  # use product
    def __mul__(self,v):
        from ..multioperator import MultiOperator
        if isinstance(v,State): # input is a state
            if isinstance(self.MBO,EDchain): # refuse another sector's state
                return State(self.SO@self.MBO.state_vector(v,"an operator "
                        "applied to a state"),self.MBO)
            return State(self.SO@v.v,self.MBO)
        elif type(v)==EDOperator: # input is an MPO
            out = self.copy() # copy
            out.SO = self.SO@edoperator_matrix(self.MBO,v) # matrix product
            return out
        elif multioperator.isnumber(v): # adding a number
            out = self.copy() # copy
            out.SO = v*self.SO # scalar multiplication
            return out
        elif type(v)==MultiOperator: # input is a multioperator
            return self*EDOperator(v,self.MBO)
        else: 
            raise TypeError("cannot multiply an EDOperator by "
                    "an object of type %s" % type(v).__name__)
    def __rmul__(self,v):
        from ..multioperator import MultiOperator
        if type(v)==MultiOperator: # input is a multioperator
            return EDOperator(v,self.MBO)*self
        elif multioperator.isnumber(v): # adding a number
            return self*v
        else: raise NotImplementedError("cannot multiply an object of "
                "type %s by an EDOperator" % type(v).__name__)
    def copy(self):
        from copy import deepcopy
        return deepcopy(self)
    def trace(self):
        from ..algebra.algebra import trace
        return trace(self.SO)
    def is_hermitian(self):
        from ..algebra.algebra import is_hermitian
        return is_hermitian(self.SO)
    def is_zero(self,tol=1e-12):
        """Whether no matrix element is above tol"""
        return bool(np.max(np.abs(sparse.csr_matrix(self.SO).data),
                           initial=0.)<=tol)
    def lowest_eigenvalue(self):
        """The lowest eigenvalue, for a Hermitian operator"""
        from ..algebra.algebra import lowest_eigenvalues
        return float(np.real(lowest_eigenvalues(self.SO,n=1)[0]))
    def get_dagger(self):
        out = self.copy()
        from ..algebra.algebra import dagger
        out.SO = dagger(self.SO)
        return out









