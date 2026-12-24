from scipy.sparse import issparse
from scipy.sparse import csc_matrix as csc
import scipy.linalg as dlg
import scipy.sparse.linalg as slg
import numpy as np


det = dlg.det

maxsize = 2000
# ARPACK convergence tolerance for the ED path. 0 means machine precision,
# which is also scipy's own eigsh default; see _deflated_lowest_hermitian
# below for why anything looser is actively harmful here.
tol = 0.0 # ARPACK tolerance; 0 = machine precision


# Spare eigenpairs asked of ARPACK beyond what the caller wants, so the last
# requested Ritz pair is not the one being relied on. Used ONLY by the
# non-Hermitian branch of lowest_states, which cannot deflate (see there);
# it was measured to recover degenerate copies that a bare request loses.
# The Hermitian branch does not over-request: once deflation is doing the
# work, spare pairs are pure cost, since a round accepts only its own lowest
# level anyway. Measured on the ferromagnetic chain below, n=3 at dim 4096
# went 1.71 s -> 0.21 s on removing it, with all 18 checked (model, N, n)
# cases still exact -- and ED ground states run through lowest_states(n=3).
_extra_states = 10


def _ncv(k,n):
  """Krylov subspace size for an ARPACK call asking for `k` eigenpairs of an
  `n`-dimensional matrix.

  4*k, floored at scipy's own default of 20 (never go BELOW it: forcing
  ncv=16 for k=4 measured worse than leaving it alone) and capped at the
  matrix dimension."""
  return min(max(4*k,20),n)


def _arpack_k(n,dim):
  """How many eigenpairs to ask ARPACK for, in order to return `n`."""
  return min(n+_extra_states,dim-1)


def _matvec(h,x):
  """h@x as a flat 1D array, whatever h is (sparse, ndarray or matrix)."""
  return np.asarray(h@x).reshape(-1)


def _infinity_norm(h):
  """max_i sum_j |h_ij| of a sparse or dense matrix, an upper bound of its
  spectral radius (the largest single element is not one: a hopping
  chain's elements are t while its many-body spectrum grows with the
  length). NaN/inf propagate, so a non-finite matrix is never rescaled."""
  rows = abs(h).sum(axis=1)
  return float(np.max(np.asarray(rows))) if h.shape[0]>0 else 0.


def _off_zero(h,hinf):
  """(h - c, c) with c = 2*hinf, hinf the infinity norm of h (c = 1 for
  h = 0): the eigenvalues of h - c have a real part between -3*hinf and
  -hinf, in any units of h, and none is zero. ARPACK starts from
  the operator applied to its start vector, which has no weight left on an
  eigenvector of eigenvalue exactly zero (the vacuum of fermions with a
  positive chemical potential cost): such a level never comes out, and the
  next one is returned in its place. The shift does not change the
  Krylov space."""
  c = 2.*hinf if hinf>0. else 1.
  if issparse(h):
    from scipy.sparse import identity
    return h - c*identity(h.shape[0],dtype=np.float64,format="csr"),c
  return np.asarray(h) - c*np.identity(h.shape[0]),c


def hermitian_edge(h,k=1,which="SA"):
  """(w,v): the k lowest ("SA") or highest ("LA") eigenpairs of a sparse
  Hermitian h by ARPACK, sorted by energy, with the spectrum moved off zero
  (_off_zero), so that a level at exactly zero is not lost. Degenerate
  levels can come with too few members, as with any eigsh call."""
  hs,c = _off_zero(h if which=="SA" else -h,_infinity_norm(h))
  w,v = slg.eigsh(hs,k=k,which="SA",tol=0.)
  w = w + c
  if which!="SA": w = -w
  o = np.argsort(w)
  return w[o],v[:,o]


# Solve a Hermitian matrix with real entries in real arithmetic (see
# _deflated_lowest_hermitian). A switch only so that the complex route can
# be measured against it.
real_arpack = True


def _real_matrix(h):
  """The real part of h as a float64 matrix of the same kind, when the
  imaginary part of every stored entry is exactly zero, else None. No
  tolerance: a matrix with any imaginary entry, however small, stays on
  the complex route."""
  if issparse(h):
    if h.dtype.kind!="c": return h.astype(np.float64)
    if h.format not in ("csr","csc","coo","dia","bsr"): h = h.tocsr()
    if np.any(h.data.imag): return None
    # an owned copy: h.real shares a strided view of h's data, and an
    # in-place sort of it would reorder the real parts of h itself
    return h.real.copy()
  if not isinstance(h,np.ndarray): return None # a LinearOperator
  if h.dtype.kind!="c": return np.asarray(h,dtype=np.float64)
  if np.any(h.imag): return None
  return np.ascontiguousarray(np.asarray(h.real))


def _deflated_lowest_hermitian(h,n):
  """Lowest `n` eigenpairs of a Hermitian `h`, DEGENERATE LEVELS INCLUDED.

  A plain slg.eigsh(h,k=n) silently loses members of a degenerate
  multiplet: it stops once the Ritz pairs it holds are converged, which a
  single copy of a degenerate eigenvalue satisfies, so the remaining copies
  are never produced. Measured on a ferromagnetic spin-1/2 Heisenberg
  chain, whose ground multiplet is exactly (N+1)-fold by SU(2), at N=12
  (dim 4096, above `maxsize` and so on this path): asking for n=4 returned
  1 of the 4 ground-level copies, n=8 returned 3 of 8, n=16 returned 4 of
  13.

  This is the ED path -- the one used to decide whether a DMRG result is
  right -- so dropping levels HERE is worse than dropping them in the
  method under test. It already caused a wrong bug report: mode="ED"
  appeared to return "distinct levels only" while mode="DMRG" returned
  multiplet members, and DMRG was blamed for duplicating states (see
  docs/ed_vs_dmrg_degenerate_multiplets.md).

  Tuning does not fix it. Across (N=12,14) x (n=8,16), tol, ncv and
  over-requesting each repaired some cases and broke others -- ncv=8k gave
  8 of 8 at N=12/n=8 but 6 of 8 at N=14/n=8, and ncv=k+40 did the reverse.
  There is no setting of them that is uniformly right, because none of them
  gives ARPACK a REASON to produce a second copy of an eigenvalue it has
  already converged.

  Deflation does. Each round solves for the lowest level of

      P h P + sigma |V><V|,       P = 1 - |V><V|

  where V spans the eigenvectors found so far and sigma sits above the
  whole spectrum of h. Any remaining copy of an already-found level is now
  the LOWEST eigenvalue of that operator, i.e. exactly the extremal case
  Lanczos is reliable at, so it has to come out. These details are
  load-bearing:

    * the list is complete only when a round proves it. A round returns
      true eigenpairs, but a copy of a lower level can be missing among
      them, and taking the list of one round on faith admits an excited
      state in its place (6 of 8 instead of 8 of 8). So once n levels are
      there, the n-1 lowest are deflated and the lowest level of the rest
      is solved for: it is the n-th one, or a missing one, which is added,
      and the proof is run again. Nothing is missing below the n-th level
      then, since it would have come out as the lowest.
    * accept a pair only if it passes a real residual check against `h`.
      eigsh returns k Ritz pairs whether or not the trailing ones
      converged.
    * re-orthogonalize against everything already found before accepting.
    * park above the top of the spectrum, sigma = max(E0+10(1+|E0|),
      2*hinf+1) with hinf the infinity norm, a bound of every |E|: a Ritz
      value above sigma-1 is then a parked copy and never a level. With
      the first term alone, E0=0 and a gap of 18 lost every excited level.
    * solve for h - c with the whole spectrum below zero (_off_zero), since
      ARPACK cannot return an eigenvalue that is exactly zero.

  Verified elementwise against dense eigvalsh (max error ~5e-14, vectors
  orthonormal and eigen-residual <1e-13) at dim 4096 for n=1,4,8,16 on a
  ferromagnetic chain, an antiferromagnetic one, a random-field chain with
  no degeneracy at all, and an interacting spinless-fermion chain.

  The cost is one ARPACK call for the n levels, one for the proof and one
  more for each time that a copy was missing. Until 2026-12-24 every round
  kept its lowest level only, which took one call per level: 16 levels of a
  12-site chain without degeneracy took 16 calls and 6.1 s, and 2 calls and
  0.3 s now. When all n are members of the lowest level of the first round
  there is no level below to look for, and no proof is run.

  The routine runs at unit scale: a matrix whose infinity norm is below 1
  is first multiplied by the power of two that brings that norm into
  [1,2), and the levels are divided back exactly (vectors are
  scale-free); at a norm of 1 or more nothing is scaled and the code runs
  as it always did. Four constants below are absolute
  energies -- the residual acceptance 1e-7*(1+|ev|), the degenerate-
  partner window 1e-8*(1+|emin|), the parking sigma >= es[0]+10*(1+|es[0]|)
  and the parked-copy skip at sigma-1 -- and in small units two of them
  failed in complementary ways, both measured on the 12-site ferromagnet
  written as s*(-sum S.S) (2026-09-25b audit, finding 20): the window
  accepted the lowest magnon as a missing copy of the ground multiplet
  once its gap 0.034*s fell below 1e-8 (s below 2.9e-7, silently, in up
  to 6 of 8 calls), and sigma parked found levels near an absolute +10
  over a spectrum of order s, where ARPACK's relative stopping rule could
  not be met next to them: a deflated round then did not converge (a hang
  of hours at maxiter=1e6, from s of about 3e-4 down). The four have to
  move together, which scaling the matrix does at once: scaling sigma
  alone put the skip below the whole spectrum and returned short lists,
  scaling the window alone exposed more stalled rounds. The infinity norm
  bounds the spectral radius, so sigma stays above the spectrum. A
  constant offset still inflates |es[0]| and the norm alike, as before.

  A matrix whose stored entries have an imaginary part exactly zero (any
  Hamiltonian written without Sy-odd or complex terms) is solved in real
  arithmetic: eigsh on a real symmetric matrix is the Lanczos of dsaupd,
  where a complex one goes to the general Arnoldi of znaupd, and every
  round is about 4 times cheaper. A real symmetric matrix has a real
  orthonormal eigenbasis, so the deflation is the same one. The levels
  are the same to rounding; a vector is the same ray up to a global
  phase, and inside a degenerate level it may be another member, which
  ARPACK already picks arbitrarily. The vectors are returned complex128,
  as before, and the residual check stays against h itself.
  """
  hinf = _infinity_norm(h)
  if 0.<hinf<1.:
    k = 1-np.frexp(hinf)[1] # hinf*2**k in [1,2); a power of two is exact
    es,vs = _deflated_lowest_hermitian(np.ldexp(1.,int(k))*h,n)
    return np.ldexp(es,-int(k)),vs
  dim = h.shape[0]
  hs = _real_matrix(h) if real_arpack else None # None: complex arithmetic
  real = hs is not None
  if not real: hs = h
  hs,c0 = _off_zero(hs,hinf) # the matrix the rounds work with, h - c0
  dt = np.float64 if real else np.complex128
  # with the ED device switch on, the Krylov solve of each round runs on
  # the device; everything around it below is the same code
  from ..edtk import device
  hdev = device.upload(hs,dt) if device.on_device(dim) else None
  es,vs = [],[] # levels and (orthonormal) eigenvectors found so far
  sigma = None # where deflated levels get parked; set after the first round
  k = min(n,dim-1) # no over-request: see _extra_states
  proven = False # no level is missing below the n-th
  missing = False # the last proof found one
  while not proven and k>0:
    # the round that looks for a missing level leaves the n-th one in
    keep = sorted(range(len(es)),key=lambda i: es[i])[:n-1] \
            if len(es)>=n else range(len(es))
    m = len(keep)
    if m==0: A = hs # nothing to deflate yet
    else:
      V = np.array([vs[i] for i in keep]).T # (dim,m)
      if real: V = np.ascontiguousarray(V.real) # real vectors, see above
      Vh = np.conjugate(V.T)
      def mv(x,V=V,Vh=Vh,sg=sigma-c0):
        x = np.asarray(x).reshape(-1)
        c = Vh@x
        y = _matvec(hs,x-V@c) # (h-c0) P x
        y = y - V@(Vh@y) # P (h-c0) P x
        return y + sg*(V@c) # ... + (sigma-c0) |V><V| x
      A = slg.LinearOperator((dim,dim),matvec=mv,dtype=dt)
    complete = len(es)>=n # this round is the proof, unless it finds one
    rtol = max(tol,PROOF_TOL) if complete and not missing else tol
    def arpack(A=A,k=k,rtol=rtol):
      return slg.eigsh(A,k=k,which="SA",maxiter=int(maxiter),tol=rtol,
                       ncv=_ncv(k,dim))
    if hdev is None: e,vec = arpack()
    else: # the same round on the device (edtk/device.py), V padded to n
      Vp = np.zeros((dim,n),dtype=dt)
      if m>0: Vp[:,:m] = V
      e,vec = device.lowest_hermitian(hdev,Vp,sigma-c0 if m>0 else 0.,k,
                                      dt,arpack)
    e = e.real + c0 # levels of h
    if complete:
      top = sorted(es)[n-1]
      low = min([x for x in e if sigma is None or x<=sigma-1.0],default=None)
      if low is None or low>=top-1e-8*(1.0+abs(top)): break # proven
      # a level was missing, and more of its copies may be: they are solved
      # for at the full accuracy, in place of the levels above it
      if not missing:
        missing = True
        k = max(2,sum(x>low+1e-8*(1.0+abs(low)) for x in sorted(es)[:n]))
        k = min(k,dim-1-m)
        continue
    got = 0
    for j in np.argsort(e):
      if sigma is not None and e[j]>sigma-1.0: continue # a deflated copy
      w = vec[:,j].astype(dt)
      if vs: # re-orthogonalize against everything already found
        V = np.array(vs).T
        if real: V = V.real
        w = w - V@(np.conjugate(V.T)@w)
      nw = np.linalg.norm(w)
      if nw<1e-6: continue # numerically inside the found space already
      w = (w/nw).astype(np.complex128) # returned complex, as always
      hw = _matvec(h,w)
      ev = np.real(np.conjugate(w)@hw) # Rayleigh quotient
      if np.linalg.norm(hw-ev*w)>1e-7*(1.0+abs(ev)): continue # not converged
      es.append(ev) ; vs.append(w) ; got += 1
    if sigma is None and len(es)>0: # above every level, see above
      sigma = max(es[0]+10.0*(1.0+abs(es[0])),2.0*hinf+1.0)
    if got==0: # no progress this round, stop rather than spin
      if complete:
        import warnings
        warnings.warn("lowest_states: a level below the %d returned may be "
                "missing: a Ritz pair at %g did not converge"%(n,low))
      break
    # the lowest level of the first round is the ground level, and n members
    # of it leave no room for a missing one (n=1 included)
    proven = len(es)>=n and \
            sorted(es)[n-1]<=min(es)+1e-8*(1.0+abs(min(es)))
    if len(es)<n: k = min(n-len(es),dim-1-len(es))
    else: k,missing = 1,False # the proof
  if len(es)<n: # say so rather than hand back a short list silently
    import warnings
    warnings.warn("lowest_states: only %d of the %d requested levels "
            "converged; the returned list is short, not padded"%(len(es),n))
  order = np.argsort(np.array(es))[:n]
  return np.array([es[i] for i in order]),[vs[i] for i in order]


maxiter = 1e6 # maximum number of iterations

# ARPACK tolerance of the round of _deflated_lowest_hermitian that looks for
# a missing level, relative to |E-c| of about 3 norms of h. A vector with a
# residual r holds a level at a distance g below it with an amplitude of at
# most r/g, so a level more than 1e-8 below cannot hide in it. At machine
# precision this round can stall for minutes where the n-th level sits in a
# cluster of levels split by 1e-10; the levels returned do not come from it.
PROOF_TOL = 1e-12



def braket_wAw(w,A,wi=None):
  """
  Compute the braket of a wavefunction
  """
  if wi is None: wi = w
  if issparse(A): # sparse matrices
    return (np.conjugate(wi)@A@w) # modern way
  else: # matrices and arrays
      if len(w.shape)==1: return (np.conjugate(wi)@A@w) # modern way
      else: return (np.conjugate(wi)@A@w)[0,0] # modern way



def dagger(m):
  return np.conjugate(m.T)


def braket_ww(w,wi):
  """
  Compute the braket of two wavefunctions
  """
  w = matrix2vector(w) # convert to vector
  wi = matrix2vector(wi) # convert to vector
  return (np.conjugate(w)@wi) # modern way




def disentangle_manifold(wfs,A):
  """
  Disentangles the wavefunctions of a degenerate manifold
  by expressing them in terms of eigenvalues of an input operator
  """
  ma = get_representation(wfs,A) # get the matrix form of the operator
  wfsout = [] # empty list
  evals,evecs = dlg.eigh(ma) # diagonalize

  evecs = evecs.transpose() # transpose eigenvectors
  for v in evecs: # loop over eigenvectors
    wf = wfs[0]*0.0j
    for (i,iv) in zip(range(len(v)),v): # loop over components
      wf += iv*wfs[i] # add contribution
    wfsout.append(wf.copy()) # store wavefunction
  return wfsout



def get_representation(wfs,A):
    """
    Gets the matrix representation of a certain operator
    """
    n = len(wfs) # number of eigenfunctions
    ma = np.zeros((n,n),dtype=np.complex128) # representation of A
    sa = csc(A) # sparse matrix
    for i in range(n):
      vi = csc(np.conjugate(wfs[i])) # first wavefunction
      for j in range(n):
        vj = csc(wfs[j]).transpose() # second wavefunction
        data = (vi@sa@vj).todense()[0,0]
        ma[i,j] = data
    return ma





## routines for diagonalization ##

error = 1e-7



accelerate = False

def eigh(m):
    """Wrapper for linalg"""
    m = todense(m)
    o = dlg.eigh(m)
    return o

def eigvalsh(m):
    """Wrapper for linalg"""
    m = todense(m)
    return dlg.eigvalsh(m)


def matrix2vector(v):
    """Transform a matrix into a vector"""
    if issparse(v): # sparse matrix
      v = v.todense() # convert to conventional matrix
    v = np.array(v) # convert to array
    if len(v.shape)==1: return v
    else: return v.reshape(v.shape[0]*v.shape[1])


def ground_state(h,nmax=maxsize):
  """Get a ground state"""
  info = False
  if h.shape[0]>nmax:
    if info: print("Calling ARPACK")
    try: 
      eig,eigvec = slg.eigsh(h,k=10,which="SA",maxiter=int(maxiter),
                             ncv=_ncv(10,h.shape[0]))
    except:
      eig,eigvec = slg.eigsh(h,k=10,which="SA",maxiter=int(maxiter),tol=tol,
                             ncv=_ncv(10,h.shape[0]))
    eig = np.sort(eig)
  else:
    if info: print("Full diagonalization")
    eig,eigvec = dlg.eigh(todense(h))
  return eig[0],eigvec.transpose()[0]


def todense(m):
    """Turn a matrix dense"""
    if issparse(m):
        if m.shape[0]>maxsize: raise ValueError("Matrix dimension %d exceeds the maximum %d for a dense conversion" % (m.shape[0],maxsize))
        else: return m.todense()
    else: return m


# From this dimension on a dense Hermitian solve looks for the symmetry
# blocks of the matrix first (edtk/eigenblocks.py): below it one eigh costs
# less than the search
BLOCK_MIN_DIM = 200


def _lowest_blocks(h):
  """(blocks, their dense matrices) of a Hermitian h of BLOCK_MIN_DIM states
  or more that splits into symmetry blocks, else None"""
  from ..edtk import eigenblocks
  if h.shape[0]<BLOCK_MIN_DIM or not eigenblocks.use_blocks: return None
  blocks = eigenblocks.find_blocks(h)
  if blocks is None: return None
  return blocks,eigenblocks._dense_blocks(h,blocks)


def _block_levels(h,n):
  """The n lowest eigenvalues of a Hermitian h, each block solved apart, or
  None when h is one block. Every member of a level is there, since each
  block gives its own n lowest."""
  got = _lowest_blocks(h)
  if got is None or n<1: return None
  es = [dlg.eigvalsh(hb,subset_by_index=[0,min(n,len(b))-1])
        for b,hb in zip(*got)]
  return np.sort(np.concatenate(es))[:n]


def _block_states(h,n):
  """The n lowest eigenpairs of a Hermitian h from its symmetry blocks, as
  lowest_states returns them, or None when h is one block, or when two of
  the n+1 lowest levels are closer than 1e-6 of the infinity norm of h.
  Inside a degenerate level the blocks would give another basis than the
  dense solve of h; outside of one, a state is the same ray on both."""
  got = _lowest_blocks(h)
  if got is None: return None
  blocks,hs = got[0],list(got[1])
  es = [dlg.eigvalsh(hb,subset_by_index=[0,min(n+1,len(hb))-1]) for hb in hs]
  at = np.concatenate([np.full(len(e),i) for i,e in enumerate(es)])
  e = np.concatenate(es)
  o = np.argsort(e,kind="stable")[:n+1]
  if np.any(np.diff(e[o])<=1e-6*_infinity_norm(h)): return None
  e,at = e[o][:n],at[o][:n]
  vs = np.zeros((len(e),h.shape[0]),dtype=np.complex128)
  for i in np.unique(at): # only the blocks these levels are in
    k = np.flatnonzero(at==i) # its lowest levels, ascending
    e[k],w = dlg.eigh(hs[i],subset_by_index=[0,len(k)-1])
    vs[np.ix_(k,blocks[i])] = w.T
  return e,vs


def lowest_eigenvalues(h,n=10):
  """Get a ground state"""
  info = False
  if h.shape[0]>maxsize: # for sparse use arpack
      eig,vs = lowest_states(h,n=n)
  else:
    if info: print("Full diagonalization")
    if ishermitian(h):
      # real symmetric: real arithmetic, the same levels to rounding (the
      # values only, so no choice of vectors inside a level is involved)
      hr = _real_matrix(h) if real_arpack else None
      a = h if hr is None else hr
      eig = _block_levels(a,n)
      if eig is None: eig = dlg.eigvalsh(todense(a))
    else:
      eig = dlg.eigvals(h.todense())
      eig,eigvec = sorteigen(eig,eig)
  return np.array(eig[0:n])


def lowest_states(h,n=10,**kwargs):
  """Get a ground state"""
  nmax = maxsize
  info = False
  if h.shape[0]>nmax:
    if info: print("Calling ARPACK")
    if ishermitian(h): # Hermitian matrix
      # Deflation, NOT a single eigsh call: the latter drops members of
      # degenerate levels. See _deflated_lowest_hermitian.
      return _deflated_lowest_hermitian(h,n)
    else: 
      # No deflation here: the projector trick above relies on eigenvectors
      # being orthogonal, which a non-Hermitian matrix's are not. This
      # branch keeps the over-request-and-truncate approach, so a degenerate
      # level can still lose copies -- non-Hermitian ED is not the path used
      # to validate DMRG, and a correct non-Hermitian version needs
      # biorthogonal (left/right) deflation rather than this one.
      from ..edtk import device
      if device.on_device(h.shape[0]):
        device._warn_host("the non-Hermitian ED eigensolver")
      k = _arpack_k(n,h.shape[0])
      hs,c0 = _off_zero(h,_infinity_norm(h)) # a level at zero is lost
      eig,eigvec = slg.eigs(hs,k=k,which="SR",maxiter=int(maxiter),tol=tol,
                            ncv=_ncv(k,h.shape[0]))
      eig = eig + c0
      eig,eigvec = sorteigen(eig,eigvec.T)
      return (eig[0:n],eigvec[0:n])
  else:
    if info: print("Full diagonalization")
    if ishermitian(h): # Hermitian matrix
      # in float64 for a real h, and only the levels asked for: 8 times
      # faster than all the vectors of the complex matrix at 1000 states
      hr = _real_matrix(h)
      a = h if hr is None else hr
      if n<1: return np.zeros(0),np.zeros((0,a.shape[0]),dtype=np.complex128)
      got = _block_states(a,int(n))
      if got is not None: return got
      a = np.asarray(todense(a))
      eig,vs = dlg.eigh(a,subset_by_index=[0,min(int(n),a.shape[0])-1])
      return eig,vs.T.astype(np.complex128)
    else: # non Hermitian matrix
      eig,vs = dlg.eig(h.todense())
      eig,vs = sorteigen(eig,vs.T)
      return eig[0:n],vs[0:n]

lowest_eigenvectors = lowest_states


def biorthogonal_ground_state(h,**kwargs):
    """Return (e0,vr,vl), the ground state of a (possibly non-Hermitian)
    matrix h as a biorthogonal right/left pair: h@vr = e0*vr and
    dagger(h)@vl = conj(e0)*vl, normalized so that conj(vl)@vr = 1 (the
    convention needed by braket_ww-style expectation values). e0 is the
    eigenvalue of smallest real part in lowest_states' order
    (eigen_order), and vr its right eigenvector as lowest_states returns
    it.

    The left state is chosen by its eigenvalue, never by a sort of its
    own: the eigenvalues of dagger(h) are conj(E), so the same ordering
    applied to them takes, on a level of smallest real part shared by a
    complex-conjugate pair, the left state of the other member, which is
    biorthogonal to vr. In the dense case both come from one
    scipy.linalg.eig(h,left=True,right=True); above maxsize the left one
    is the eigenvector of dagger(h) whose eigenvalue is nearest conj(e0).
    On a degenerate level vl is the projection of vr on the left
    eigenspace, the left eigenvector of largest overlap with vr, which
    is zero only for a defective level (above maxsize, on the copies of
    the level that ARPACK returns). A pair that is still (near)
    orthogonal raises ValueError."""
    if ishermitian(h): # left and right eigenvectors are the same
        er,vsr = lowest_states(h,n=1,**kwargs)
        vr = matrix2vector(vsr[0])
        return er[0],vr,_biorthonormal_left(vr,vr.copy())
    if h.shape[0]>maxsize: # ARPACK, as lowest_states takes it
        er,vsr = lowest_states(h,n=1,**kwargs)
        e0,vr = er[0],matrix2vector(vsr[0])
        dim = h.shape[0]
        k = _arpack_k(1,dim)
        hd = dagger(h)
        hd,c0 = _off_zero(hd,_infinity_norm(hd))
        el,vls = slg.eigs(hd,k=k,which="SR",maxiter=int(maxiter),
                          tol=tol,ncv=_ncv(k,dim))
        el = el + c0
        d = np.abs(el-np.conjugate(e0))
        sel = np.flatnonzero(d<=max(_level_tolerance(el),d.min()))
        vl = _left_in_eigenspace(vr,vls[:,sel])
        return e0,vr,_biorthonormal_left(vr,vl)
    w,VL,VR = dlg.eig(np.asarray(todense(h)),left=True,right=True)
    k0 = eigen_order(w)[0]
    e0,vr = w[k0],VR[:,k0]
    # the left eigenspace of e0: the left vectors of every eigenvalue
    # equal to it at the accuracy of the ordering
    sel = np.flatnonzero(np.abs(w-e0)<=_level_tolerance(w))
    vl = _left_in_eigenspace(vr,VL[:,sel])
    return e0,vr,_biorthonormal_left(vr,vl)


def _left_in_eigenspace(vr,VL):
    """The left eigenvector in the span of the columns of VL (the left
    eigenvectors of one level) of largest overlap with vr: the projection
    of vr on that span. On a single vector it is that vector, rescaled."""
    U,s,_ = np.linalg.svd(VL,full_matrices=False)
    # the direction of a nearly dependent column carries its rounding
    # error times s[0]/s, so only s above 1e-6*s[0] is kept: vl then stays
    # a left eigenvector to about 1e-10 of its norm
    U = U[:,s>1e-6*s[0]]
    return U@(np.conjugate(U.T)@vr)


def _biorthonormal_left(vr,vl):
    """vl rescaled so that conj(vl)@vr = 1, vr as the eigensolver returns
    it (of unit norm). Raises when |<vl|vr>| of the unit vl is below
    1e-8."""
    nl = np.linalg.norm(vl)
    if nl>0.: vl = vl/nl
    norm = np.conjugate(vl)@vr
    if np.abs(norm)<1e-8:
        raise ValueError("Right and left ground states are (near) "
                "orthogonal, <vl|vr> = "+str(norm)+" - biorthogonal "
                "normalization failed")
    return vl/np.conjugate(norm)


def _level_tolerance(eig):
    """Two eigenvalues whose real parts differ by at most this are one
    level of the ordering: 1e-10 of the largest |E|. A dense or ARPACK
    eigenvalue is accurate to a few eps times that, times its condition
    number, so a complex-conjugate pair, whose real parts are equal in
    exact arithmetic, always falls in one group, and a physical split of
    the real parts is resolved down to 1e-10 of the spectrum's scale."""
    eig = np.asarray(eig)
    return 1e-10*float(np.max(np.abs(eig))) if eig.size else 0.


def eigen_order(eig,tol=None):
    """The indices of eig, smallest real part first, and the imaginary
    part ascending among eigenvalues whose real parts are equal at
    _level_tolerance, or at tol when given (a caller whose eigenvalues
    carry a larger error, as Ritz values on MPS). The groups are formed after a sort by real part,
    each starting at its smallest member, so a tie cannot be split by the
    edge of a rounding bin. The imaginary part only breaks a tie: any
    weight on it in a single key, Re + w*Im, puts a level whose real part
    lies above the minimum ahead of it once its imaginary part is lower
    by more than 1/w times the difference."""
    eig = np.asarray(eig)
    re,im = eig.real,eig.imag
    idx = np.argsort(re,kind="stable")
    if tol is None: tol = _level_tolerance(eig)
    out = []
    i = 0
    while i<len(idx):
        j = i+1
        while j<len(idx) and re[idx[j]]<=re[idx[i]]+tol: j += 1
        group = idx[i:j]
        out.extend(group[np.argsort(im[group],kind="stable")])
        i = j
    return np.array(out,dtype=int)


def sorteigen(eig,vs):
    """Return sorted eigenvalues and eigenvectors, in eigen_order: the
    smallest real part first, the imaginary part ascending only within a
    tie. vs is any sequence indexed like eig (rows of an array, a list of
    MPS); it comes back as a list."""
    eig = np.asarray(eig)
    order = eigen_order(eig)
    return eig[order],[vs[i] for i in order]



def ishermitian(m):
    """Check if a matrix is Hermitian, relative to its own size.

    The same test as is_hermitian() below, so that the ED routes that
    decide on either one take the same branch on the same matrix: the two
    used to be an absolute 1e-6 on max|m-m^dagger| here and an absolute
    1e-8 on ||m-m^dagger||_F^2 there, which disagreed with each other
    (at c=3e-6 on 1j*c*Sz0) and depended on the units H is written in
    (2026-09-24c audit, finding 12)."""
    return is_hermitian(m)

def expm(m):
    """Compute exponential"""
    m = todense(m)
    return dlg.expm(m)


def inv(m):
    """Inverse"""
    m = todense(m)
    return dlg.inv(m)



def expm(m):
    m = todense(m)
    return dlg.expm(m) # exponential matrix

#def expm(m):
#    m = todense(m)
#    es,vs = dlg.eig(m)
#    d = np.zeros(m.shape,dtype=np.complex128)
#    for i in range(len(es)): d[i,i] = np.exp(es[i])
#    R = vs.T
#    Rh = np.conjugate(R.T)
#    U = Rh@d@R
#    return U



def ismatrix(m):
    return type(m)==np.ndarray or issparse(m) or type(m)==np.matrix





def smooth_gauge(w1,w2):
  """Perform a gauge rotation so that the second set of waves are smooth
  with respect to the first one"""
  m = uij(w1,w2) # matrix of wavefunctions
  U, s, V = np.linalg.svd(m, full_matrices=True) # sing val decomp
  R = np.conjugate(U@V).T # rotation matrix
  wnew = [w.copy()*0. for w in w2] # new WF
  wold = [w.copy() for w in w2] # old WF
  for ii in range(R.shape[0]):
    for jj in range(R.shape[0]):
      wnew[ii] = wnew[ii] + R[jj,ii]*wold[jj]
  return wnew



def uij(wf1,wf2):
  m = np.matrix(np.zeros((len(wf1),len(wf2)),dtype=np.complex128))
  for i in range(len(wf1)):
    for j in range(len(wf2)):
      m[i,j] = wf1[i].dot(wf2[j])
  return m


def trace(A):
    """Compute trace"""
    if issparse(A): return A.trace()
    else: return np.trace(A)



def frobenius_norm(m):
    """Frobenius norm of a dense or sparse matrix"""
    if issparse(m):
        from scipy.sparse.linalg import norm as spnorm
        return spnorm(m)
    return np.linalg.norm(np.asarray(m))


def is_hermitian(h,rtol=1e-10):
    """Whether ||h-h^dagger||_F <= rtol*||h||_F: a relative test, so that
    the answer is a property of the operator and not of its units. For a
    matrix assembled from a Hermitian operator the difference is at
    roundoff, far below rtol; the zero matrix counts as Hermitian."""
    return bool(frobenius_norm(h - dagger(h)) <= rtol*frobenius_norm(h))


def is_zero_matrix(h,scale,rtol=1e-10):
    """Whether ||h||_F <= rtol*scale. A zero test has no scale of its own,
    so the caller supplies one: the size a genuinely nonzero operator of
    the same origin would have (edchain.is_zero_operator passes its
    largest coefficient times ||Id||_F). This used to be |Tr(h h^dagger)|
    < 1e-8, absolute on the squared Frobenius norm, i.e. carrying the
    square of the operator's units and the Hilbert-space dimension, so a
    difference of two operators below about sqrt(2e-8/dim) in size passed
    as zero (2026-09-25b audit, finding 16). rtol is algebra.is_hermitian's.
    The zero matrix is zero at any scale, including scale=0."""
    return bool(frobenius_norm(h) <= rtol*scale)



# Above this dimension a sparse linear solve is iterative. The LU of a
# Hamiltonian with long-range terms fills in: on spinless fermions with
# all-to-all hopping it took 0.9 s at 4096 states, 36 s at 16384 and about
# 40 minutes at 65536, where restarted GMRES took 4 to 15 s. Below it the LU
# stays, since GMRES stalls next to a level (40 s at 4096 states for a
# shift of 1e-6, against 0.5 s).
DIRECT_MAX_DIM = 8192
# The relative residual ||A x - b||/||b|| GMRES aims at, and the one above
# which its answer is returned with a warning
ITERATIVE_RTOL = 1e-13
ITERATIVE_WARN = 1e-10
# The bytes the GMRES basis may hold; the restart length follows from it
GMRES_BASIS_BYTES = 1 << 30


def applyinverse(A,b):
    """A^-1 b. A dense or small A is solved directly (an LU factorization),
    a sparse A above DIRECT_MAX_DIM by restarted GMRES to the relative
    residual ITERATIVE_RTOL. A GMRES answer above ITERATIVE_WARN is
    returned with a warning that gives its residual."""
    if A.shape[0]<30: return inv(A)@b
    if not issparse(A) or A.shape[0]<=DIRECT_MAX_DIM:
        return slg.spsolve(A,b)
    import warnings
    b = np.asarray(b)
    bn = np.linalg.norm(b)
    dt = np.result_type(A.dtype,b.dtype)
    if bn==0.: return np.zeros(A.shape[0],dtype=dt)
    A = A.tocsr()
    restart = int(max(20,min(100,GMRES_BASIS_BYTES//(np.dtype(dt).itemsize*A.shape[0]))))
    x,_ = slg.gmres(A,b,rtol=ITERATIVE_RTOL,atol=0.,restart=restart,
                    maxiter=200)
    res = np.linalg.norm(A@x - b)/bn
    if res>ITERATIVE_WARN:
        warnings.warn("applyinverse (ED): GMRES stopped at a relative "
            "residual of %.1e on %d states; the sparse LU, exact but slow "
            "at this size, is taken below algebra.DIRECT_MAX_DIM = %d"
            % (res,A.shape[0],DIRECT_MAX_DIM),RuntimeWarning,stacklevel=2)
    return x









