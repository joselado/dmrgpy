# Root-N Krylov-space correction-vector method
# Nocera & Alvarez, "Root-N Krylov-space correction-vectors for spectral
# functions with the density matrix renormalization group", arXiv:2204.03165
#
# Standard correction vector: x(w+i eta) = (w-H+E0+i eta)^{-1} O|GS>.
# The root-N idea builds this in N steps instead of one: at each step the
# *current* vector seeds a small Lanczos/Krylov subspace of H, and the
# fractional-power resolvent (w-H+E0+i eta)^{-1/N} is applied within that
# subspace, feeding the result forward as the seed for the next step. With
# N=1 this is exactly the "conventional" Krylov-space correction-vector
# method (Nocera, PRE 2016) that root-N is compared against in the paper.
#
# This module implements the method directly against a dense/sparse
# Hamiltonian (as used by the ED backend) rather than against an MPS: no
# multi-target state-averaging is needed here because there is no bond
# dimension to manage, so this is a numerically exact realization of the
# root-N recursion up to the Krylov-subspace truncation of dimension nkry
# at each step (nkry playing the role the paper's bond dimension m plays
# for the MPS/DMRG case).
import warnings

import numpy as np
import scipy.sparse


# Relative breakdown thresholds of the two Lanczos basis builders of
# submode="ROOTN": this one (ED vectors, exact products) and rootndmrg.py's
# _lanczos_basis_mps (MPS vectors, every H application truncated, hence the
# looser factor). Both compare beta against ||H q_0||, see is_breakdown.
BREAKDOWN_RTOL_ED = 1e-12
BREAKDOWN_RTOL_MPS = 1e-10


def is_breakdown(beta,href,rtol):
    """Whether a Lanczos step has reached an invariant subspace: the new
    direction's norm `beta` against `href` = ||H q_0||, the norm of H
    applied to the (normalized) seed, which is the Krylov problem's own
    energy scale.

    Both builders used to test beta against an absolute constant (1e-12
    here, 1e-10 on the MPS route), while beta carries the units of H: for
    a Hamiltonian written as s*H it is s times the unit-scale value, so
    once the seed's energy spread fell below the constant the basis
    stopped at the seed alone and the spectrum became one Lorentzian of
    weight |B|GS>|^2, 1.75 to 1.85 of the peak off, on ED from s of about
    2e-12 and on v3 from about 2e-10 (2026-09-25b audit, finding 21). At
    unit scale href is of order one and the rule is the old one to within
    that factor. `<=` rather than `<` keeps href=0 (H q_0 = 0 exactly)
    safe: only an exactly zero beta breaks there. A break that fires too
    late costs nothing -- a normalized roundoff direction enters T with an
    off-diagonal near zero and decouples from the seed -- so the threshold
    only has to keep the division by beta away from an exact zero."""
    return beta<=rtol*href


def lanczos_basis(H,v0,k):
    """Build an orthonormal Lanczos basis of size <=k for the Hermitian
    operator H (anything supporting H@v), starting from seed v0, and
    return (Q,T): Q's columns are the basis vectors, T is the resulting
    real symmetric tridiagonal projection of H onto that basis. Full
    reorthogonalization against every previous vector is used (not just
    the classic three-term recurrence) since k is always small (tens of
    vectors) here, so the O(k) extra work per step is negligible and it
    avoids the well known loss of orthogonality of plain Lanczos.
    If an invariant subspace is hit before k vectors are built (beta
    zero relative to ||H q_0||, see is_breakdown), the basis is simply
    truncated there -- this is the exact subspace already, not an
    error."""
    n = v0.shape[0]
    q = v0/np.linalg.norm(v0)
    Q = [q]
    alphas = []
    betas = []
    beta = 0.0
    href = None # ||H q_0||, the scale beta is compared against
    q_prev = np.zeros(n,dtype=complex)
    for j in range(k):
        w = H@Q[j] - beta*q_prev
        if href is None: href = np.linalg.norm(w) # j=0: w is H q_0
        alpha = np.vdot(Q[j],w).real # real for Hermitian H
        alphas.append(alpha)
        w = w - alpha*Q[j]
        for q_i in Q: # full reorthogonalization
            w = w - np.vdot(q_i,w)*q_i
        beta = np.linalg.norm(w)
        if j==k-1: break # T already has k rows/cols, no need for q_{k}
        if is_breakdown(beta,href,BREAKDOWN_RTOL_ED): break # invariant subspace
        betas.append(beta)
        q_prev = Q[j]
        Q.append(w/beta)
    nb = len(Q)
    T = np.diag(alphas)
    for j in range(nb-1):
        T[j,j+1] = betas[j]
        T[j+1,j] = betas[j]
    Q = np.array(Q).T # (n,nb)
    return Q,T


def apply_fractional_resolvent(H,v,omega,e0,eta,N,nkry):
    """Apply (omega-H+e0+i*eta)^{-1/N} to v, approximated within a Lanczos
    subspace of dimension nkry seeded by v itself. Returns the vector and
    the dimension reached, below nkry when the subspace is invariant and
    the step exact."""
    Q,T = lanczos_basis(H,v,nkry)
    es,V = np.linalg.eigh(T) # T real symmetric -> V real orthogonal
    coords = np.conjugate(Q).T@v # v's coordinates in the Lanczos basis
    gamma = V.T@coords # coordinates in T's eigenbasis (V real, no conjugate needed)
    f = 1./((omega-es+e0+1j*eta)**(1./N))
    gamma = f*gamma
    coords = V@gamma
    return Q@coords,Q.shape[1]


# The convergence of submode="ROOTN" in nkry, shared by this module and
# rootndmrg.py. The error of the N Krylov steps is read off the resolvent
# element G itself, complex, so that two curves that cross do not pass for
# converged: G is computed in two spaces, and their distance relative to
# |G| is compared with KRYLOV_TOL. The norm of the vectors would be the
# wrong thing to watch, since their errors are nearly orthogonal to <GS|A
# and it overestimates the error of G by orders of magnitude. Where G is
# small by symmetry or distance the scale is KRYLOV_FLOOR times
# ||A x|| >= |G|, x the correction vector.
KRYLOV_START = 20 # the first dimension when nkry is None
KRYLOV_GROWTH = 1.5 # the next one, in units of the one before
KRYLOV_TOL = 1e-2
KRYLOV_FLOOR = 0.1
KRYLOV_CAP = 150 # the largest one when nkry is None (ED)


def krylov_change(g,h,size):
    """|g-h| of two values of the resolvent element, relative to g"""
    scale = max(abs(g),KRYLOV_FLOOR*size)
    return abs(g-h)/scale if scale>0. else 0.


def converged_resolvent(solve,nkry,cap,check):
    """The resolvent element at one frequency and its change with the
    Krylov dimension. solve(k) returns (G, ||A x||, exact), exact when
    every step closed on an invariant subspace. The value at the first
    dimension is compared with the one at `check` times it (above it on
    ED, where a product costs little, below it on MPS). With nkry=None the
    dimension grows from KRYLOV_START until the change is at most
    KRYLOV_TOL, up to cap; a given nkry is kept. Returns (G, dimension,
    change)."""
    fixed = nkry is not None
    k = int(nkry) if fixed else KRYLOV_START
    if k<1: raise ValueError("nkry must be at least 1, got %r" % (nkry,))
    g,size,exact = solve(k)
    if exact: return g,k,0.
    kc = int(round(check*k))
    if kc<1 or kc==k: return g,k,np.inf # nothing to compare with
    gc,_,exactc = solve(kc)
    change = krylov_change(g,gc,size)
    if fixed: return g,k,change
    if kc>k: # the larger space is the better answer
        g,k = gc,kc
        if exactc: return g,k,0.
    while change>KRYLOV_TOL and k<cap:
        kn = min(cap,int(KRYLOV_GROWTH*k))
        gn,size,exact = solve(kn)
        change = 0. if exact else krylov_change(gn,g,size)
        g,k = gn,kn
    return g,k,change


def warn_unconverged(es,ks,changes,nkry,cap,other,stacklevel=3):
    """One warning per call, naming nkry, for the frequencies where the
    resolvent still changes with the Krylov dimension."""
    bad = [j for j,c in enumerate(changes) if not c<=KRYLOV_TOL]
    if not bad: return
    worst = max(bad,key=lambda j: np.nan_to_num(changes[j],nan=np.inf))
    if nkry is None: cure = ("nkry stopped growing at %d; give a larger "
            "nkry or a larger delta, or take %s" % (ks[worst],other))
    else: cure = ("raise nkry (now %d), or leave it out and it grows up to "
            "%d" % (int(nkry),cap))
    warnings.warn("ROOTN: the resolvent is not converged in the Krylov "
            "dimension nkry: it still changes by %.2g of its value at "
            "omega=%.4g between two dimensions, above %g at %d of %d "
            "frequencies; %s" % (changes[worst],np.asarray(es)[worst],
            KRYLOV_TOL,len(bad),len(changes),cure),
            RuntimeWarning,stacklevel=stacklevel)


def _phase(v,tol=1e-10):
    """The phase p with v = p*(real vector), None when there is none"""
    s = np.sum(v*v)
    if not abs(s)>0.: return None
    p = np.sqrt(s/abs(s))
    if np.linalg.norm((np.conj(p)*v).imag)>tol*np.linalg.norm(v): return None
    return p


def mirror_factor(H,wf0,A,B):
    """The number s with G(z*) = s conj(G(z)) for a Hermitian H and
    G(z) = <GS|A (z-H)^-1 B|GS>, None when it is not proven. With
    a = A^dagger|GS> and b = B|GS>: s = 1 for a = b (an adjoint pair), and
    for a real H with a and b each a phase p_a, p_b times a real vector,
    s = (conj(p_a) p_b)^2. The recursion inherits it: the Lanczos matrix
    of any seed is real, so the -eta pass repeats the +eta one with
    conjugate coefficients."""
    a,b = A.conj().T@wf0,B@wf0
    na,nb = np.linalg.norm(a),np.linalg.norm(b)
    if na==0. or nb==0. or np.linalg.norm(a-b)<=1e-13*nb: return 1.
    data = H.tocsr().data if scipy.sparse.issparse(H) else H
    if not isinstance(data,np.ndarray): return None
    if np.iscomplexobj(data) and np.any(data.imag): return None
    pa,pb = _phase(a),_phase(b)
    if pa is None or pb is None: return None
    return (np.conj(pa)*pb)**2


def _resolvent(H,wf0,e0,A,B,omega,eta,N,nkry):
    """(G, ||A x||, exact), see converged_resolvent"""
    v = B@wf0 # phi = O_j|GS>, the p=0 seed
    if not np.linalg.norm(v)>0.: return 0j,0.,True
    exact = True
    for p in range(N):
        v,m = apply_fractional_resolvent(H,v,omega,e0,eta,N,nkry)
        exact = exact and m<nkry
    w = A@v
    return np.vdot(wf0,w),float(np.linalg.norm(w)),exact # <GS|A|x>


def rootn_resolvent(H,wf0,e0,A,B,omega,eta,N=8,nkry=20):
    """Raw resolvent matrix element <GS|A (omega-H+E0+i*eta)^{-1} B|GS>
    computed with the root-N Krylov method: N sequential applications of
    the 1/N-power resolvent, each within its own nkry-dimensional Lanczos
    subspace re-seeded from the previous step's vector. `eta` may be of
    either sign (the retarded and advanced resolvents differ only by
    that sign; the principal branch of z^(1/N) keeps arg(z) inside
    (-pi/N,pi/N], so raising it back to the N-th power recovers z itself
    on both sides of the real axis)."""
    return _resolvent(H,wf0,e0,A,B,omega,eta,N,nkry)[0]


def rootn_correlator(H,wf0,e0,A,B,es,eta,N=8,nkry=None):
    """Dynamical correlator of the pair (A,B) at the frequencies es, in
    dmrgpy's house convention (see src/dmrgpy/dynamics.py's module
    docstring): the complex Lehmann density
    i*(G^R-G^A)/(2*pi) = sum_n M_n*eta/(pi*((omega-D_n)^2+eta^2)),
    with M_n = <GS|A|n><n|B|GS>.

    G^A is the recursion at -i*eta. Where mirror_factor proves
    G^A = s conj(G^R), an adjoint pair or a real problem, one pass gives
    both; any other pair takes the two passes, since for a complex M_n
    -Im(G^R)/pi is not the density and breaks the sum rule
    integral dw = <GS|A B|GS>.

    nkry=None grows the Krylov dimension at each frequency until the
    resolvent is converged, up to KRYLOV_CAP; a given nkry is kept. A
    warning names nkry where it is not converged (converged_resolvent)."""
    s = mirror_factor(H,wf0,A,B)
    out,ks,changes = [],[],[]
    for omega in es:
        gp,k,change = converged_resolvent(lambda k: _resolvent(H,wf0,e0,
                A,B,omega,eta,N,k),nkry,KRYLOV_CAP,KRYLOV_GROWTH) # retarded
        if s is not None: gm = s*np.conj(gp)
        else: gm = _resolvent(H,wf0,e0,A,B,omega,-eta,N,k)[0] # advanced
        out.append(1j*(gp-gm)/(2.*np.pi))
        ks.append(k); changes.append(change)
    warn_unconverged(es,ks,changes,nkry,KRYLOV_CAP,"submode='INV'",
                     stacklevel=4)
    return np.array(out)


def rootn_correction_vector(H,wf0,e0,A,B,omega,eta,N=8,nkry=None):
    """rootn_correlator at one frequency"""
    return rootn_correlator(H,wf0,e0,A,B,[omega],eta,N=N,nkry=nkry)[0]
