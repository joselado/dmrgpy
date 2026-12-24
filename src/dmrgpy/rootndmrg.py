from __future__ import print_function
import numpy as np
from . import operatornames


def dynamical_correlator(self,es=np.linspace(-1.,10,100),
        delta=1e-1,name=None,N=8,nkry=None,i=0,j=0):
    """
    Compute the dynamical correlator using the root-N Krylov-space
    correction-vector method (Nocera & Alvarez, arXiv:2204.03165).

    This mirrors src/dmrgpy/algebra/rootn.py's ED implementation exactly
    (same recursion, same Lanczos-then-diagonalize-then-apply-fractional-
    power recipe), but builds the Krylov subspace out of *global* MPS
    vectors (obtained via repeated MPO application, i.e. Hmpo*v with
    truncation) instead of numpy vectors -- reusing the same backend-
    agnostic MPS algebra (self.toMPO, MPS +/scalar-*/.dot()) that cvm.py
    already uses, so this runs on itensor_version in (2,3,"python")
    exactly like CVM, with no backend-specific code at all.

    Why not a per-bond local sweep (which is how DMRG/TDVP usually
    implement "apply an operator to an MPS")? An earlier attempt tried
    exactly that in mpscpp3/chain_session.h (a TDVP-style single-MPS
    sweep, building each bond's effective Hamiltonian from that same
    MPS's own current tensors) and it produced wrong (sign-flipping,
    unstable) results when cross-checked against algebra/rootn.py's exact
    ED answer on a small chain. The root cause: unlike TDVP (a well-
    defined local Trotter step) or ground-state DMRG (repeated local
    energy minimization provably converges to the global minimum),
    reapplying a Lanczos-based function of H one bond at a time, using
    the *same* partially-updated MPS as both the source of the local
    environment and the thing being progressively overwritten, does not
    correctly realize "apply f(H) once" globally -- later bonds see a
    mix of already-updated and not-yet-updated neighbors. Getting a
    per-bond version right would need something like ITensor's own
    fitApplyMPO (mpoalgs.cc), which keeps the fixed input and the
    evolving ansatz as two separate objects with their own environments
    -- but that machinery is written for an explicit site-factorized MPO
    operator, not a Krylov-subspace-approximated nonlinear function of H,
    so it doesn't transfer directly either. The global-Krylov approach
    here sidesteps all of this by only ever using already-tested,
    already-correct whole-MPS primitives (MPO application, inner
    products, MPS addition) -- exactly the ones cvm.py's conjugate
    gradient already relies on -- at the cost of every Lanczos step
    costing a full (truncated) MPO application rather than a cheap local
    tensor contraction.

    nkry is the Krylov dimension of each of the N steps. None (the
    default) starts at 20 and grows it at each frequency until the
    resolvent moves by less than algebra/rootn.py's KRYLOV_TOL, up to
    KRYLOV_CAP; a given value is kept. The call warns, naming nkry, at the
    frequencies where the resolvent is not converged in it.
    """
    if delta<0.0: raise ValueError("delta must be non-negative, got %s" % delta)
    # <GS|A(...)B|GS>, A used as-is (no dagger), matching cvm.py's /
    # algebra.rootn's convention. str2MO rather than the bare type check +
    # bare `raise` this used to have: the submode only ever *applies* A and
    # B (B*wf0 / A*v below), so the already-built operators toMPO() returns
    # work here unchanged.
    #
    # i/j are the sites of a string name, as in cvm.dynamical_correlator,
    # whose signature this now matches. They used to fall into a **kwargs
    # with no consumer and str2MO took its own i=j=0, so on the lower-level
    # get_dynamical_correlator_MB(name="ZZ", i=1, j=1) route ROOTN returned
    # C[Sz_0,Sz_0] bit for bit, the shape the 2026-09-24 audit's finding 10
    # fixed for TD and TDZ; the same **kwargs accepted a misspelled nkry.
    A,B = operatornames.str2MO(self,name,i=i,j=j)
    wf0 = self.get_gs() # ground state (also sets self.e0)
    out,ks,changes = _curve(self,A,B,es,delta,N,nkry,wf0)
    _warn_nkry(es,ks,changes,nkry)
    return es,np.array(out)


# The largest Krylov dimension nkry=None reaches here: a step costs a
# truncated MPO application and a sum of every vector so far, so the cost
# grows up to quadratically
KRYLOV_CAP = 60
# On MPS the value is checked against a smaller space, which costs half of
# the pass, and not against a larger one as on ED
KRYLOV_CHECK = 0.7


def _warn_nkry(es,ks,changes,nkry):
    from .algebra.rootn import warn_unconverged
    warn_unconverged(es,ks,changes,nkry,KRYLOV_CAP,"submode='CVM' (where "
            "maxm truncates the Krylov vectors, raise it too)",stacklevel=4)


def _curve(self,A,B,es,eta,N,nkry,wf0,Hmpo=None,seed=None):
    """The correlator at the frequencies es, with the Krylov dimension and
    the change of the resolvent at each (converged_resolvent). `seed` is
    a _seed_basis of B|GS> the caller already has."""
    from .algebra.rootn import converged_resolvent
    if Hmpo is None: Hmpo = self.toMPO(self.hamiltonian) # shared by all
    phi = B*wf0 if seed is None else seed[0]
    if not abs(phi.dot(phi))>0.: # B|GS> = 0
        return [0j for e in es],[0 for e in es],[0. for e in es]
    # The first of the N steps starts from B|GS> at every frequency and for
    # both signs of eta, so its Lanczos basis is shared. A basis of size k
    # is the start of every larger one bit for bit (_seed_basis opens its
    # own stream of draws), so a value does not depend on the grid.
    seeds = {} if seed is None else {len(seed[3]):seed}
    def seed_of(k):
        big = [m for m in seeds if m>=k]
        if not big:
            seeds[k] = _seed_basis(self,Hmpo,phi,k)
            big = [k]
        v,nrm,Q,alphas,betas = seeds[min(big)]
        return v,nrm,Q[:k],alphas[:k],betas[:k-1]
    s = _mirror_sign(self,A,B,wf0)
    out,ks,changes = [],[],[]
    for e in es:
        def solve(k,eta=eta):
            return _resolvent(self,A,e,eta,N,k,wf0,Hmpo,seed_of(k))
        gp,k,change = converged_resolvent(solve,nkry,KRYLOV_CAP,
                                          KRYLOV_CHECK) # retarded
        gm = s*np.conj(gp) if s is not None else solve(k,-eta)[0] # advanced
        out.append(1j*(gp-gm)/(2.*np.pi))
        ks.append(k); changes.append(change)
    return out,ks,changes


# The tolerance conjugation_symmetry takes here: the imaginary part of the
# state is at most a twentieth of it
MIRROR_TOL = 1e-5


def _mirror_sign(self,A,B,wf0):
    """The sign s of G(z*) = s conj(G(z)), None when it is not proven: 1
    for a Hermitian H and an adjoint pair, and conjugation_symmetry's for
    a problem that is real in the site basis (cvmexplicit.py). Then the
    pass at -i*eta repeats the one at +i*eta with conjugate coefficients,
    since the Lanczos matrix of every seed is real."""
    from .multioperator import MultiOperator
    from .multioperatortk import canonical
    if type(A) is not MultiOperator or type(B) is not MultiOperator:
        return None
    if not self.is_hermitian(self.hamiltonian): return None
    if canonical.is_dagger_pair(A,B): return 1
    # conjugating a state of a conserved sector reverses its charges
    if getattr(self,"conserved_sector",None): return None
    if type(self.hamiltonian) is not MultiOperator: return None
    from .cvmexplicit import conjugation_symmetry
    return conjugation_symmetry(self,A,B,wf0,MIRROR_TOL)


def _seed_basis(self,Hmpo,v,nkry):
    """(v, its norm and its Lanczos basis), the first step of every root-N
    recursion that starts from v, with one generator for its sketched
    operations (sketchstream.py)"""
    from .sketchstream import sketch_stream
    with sketch_stream(self):
        basis = tuple(_lanczos_basis_mps(self,Hmpo,v,nkry))
    return (v,np.sqrt(v.dot(v).real))+basis


def rootn_resolvent(self,A,B,omega,eta,N=8,nkry=20,wf0=None,Hmpo=None,
        seed=None):
    """Raw resolvent matrix element <GS|A(omega-H+E0+i*eta)^{-1}B|GS>,
    built as N sequential fractional-power Lanczos steps (see module
    docstring). The MPS analogue of algebra/rootn.py's rootn_resolvent.

    `eta` may be of either sign: the retarded and advanced resolvents
    differ only by that sign, and the recursion is valid on both sides of
    the real axis (see _apply_fractional_resolvent_mps' own note on the
    principal branch). `seed` is _seed_basis of B|GS>, shared by every
    frequency."""
    if wf0 is None: wf0 = self.get_gs()
    else: # a state of another backend, chain or storage
        from . import mpsinterop
        wf0 = mpsinterop.native(self,wf0)
    if Hmpo is None: Hmpo = self.toMPO(self.hamiltonian)
    if seed is None: seed = _seed_basis(self,Hmpo,B*wf0,nkry)
    return _resolvent(self,A,omega,eta,N,nkry,wf0,Hmpo,seed)[0]


def _resolvent(self,A,omega,eta,N,nkry,wf0,Hmpo,seed):
    """(G, ||A x||, exact) of the recursion from `seed`, x its last vector
    and exact when every step closed on an invariant subspace
    (algebra/rootn.py's converged_resolvent)"""
    e0 = self.e0
    v = seed[0] # phi = O_j|GS>, the p=0 seed
    exact = True
    # One generator for the sketched applies and sums of the N steps
    # (sketchstream.py), seeded again for every resolvent: a stream over
    # the frequencies would make the value at one frequency depend on the
    # grid, and the -eta pass would no longer be the conjugate of the +eta
    # one bit for bit
    from .sketchstream import sketch_stream
    with sketch_stream(self):
        for p in range(N):
            v,m = _apply_fractional_resolvent_mps(self,Hmpo,v,omega,e0,eta,
                    N,nkry,basis=seed[1:] if p==0 else None)
            exact = exact and m<nkry
    w = A*v
    return wf0.dot(w),float(np.sqrt(abs(w.dot(w)))),exact # <GS|A|x>


def rootn_correction_vector(self,A,B,omega,eta,N=8,nkry=None,
        wf0=None,Hmpo=None,seed=None):
    """
    Dynamical correlator of the pair (A,B) at frequency `omega`, in
    dmrgpy's house convention (see src/dmrgpy/dynamics.py's module
    docstring): the complex Lehmann density
    i*(G^R-G^A)/(2*pi) = sum_n M_n*eta/(pi*((omega-D_n)^2+eta^2)),
    with M_n = <GS|A|n><n|B|GS>.

    G^A is the recursion at -i*eta. Where _mirror_sign proves
    G^A = s conj(G^R), an adjoint pair or a problem that is real in the
    site basis, one pass gives both. Any other pair takes the two passes:
    the recursion applies a *function* of H, so unlike the linear system
    of cvm.py the advanced resolvent does not come out of the retarded
    one, and -Im(G^R)/pi alone equals the density only for real M_n (on a
    4-site complex-hopping chain with A = Cdag_0, B = C_2 it is
    5.720e-01 away, on a peak of 0.6135).

    nkry as in dynamical_correlator.
    """
    if wf0 is None: wf0 = self.get_gs()
    else: # a state of another backend, chain or storage
        from . import mpsinterop
        wf0 = mpsinterop.native(self,wf0)
    out,ks,changes = _curve(self,A,B,[omega],eta,N,nkry,wf0,Hmpo=Hmpo,
                            seed=seed)
    _warn_nkry([omega],ks,changes,nkry)
    return out[0]


# The passes of classical Gram-Schmidt in each Lanczos step of the one-sum
# route (_one_sum_applies): the second takes out what the truncation of the
# first left along the basis
REORTH_PASSES = 2


def _one_sum_applies(self):
    """Whether a Lanczos step sums its reorthogonalization as one truncated
    sum of all the terms (the session's sum_mps_weighted, which takes the
    random sketch of compress_method), instead of one truncated pairwise
    sum per term. On itensor_version="python", and on 3 outside a conserved
    sector, unless compress_method="deterministic", which keeps the old
    pairwise route."""
    return (self.itensor_version in ("python",3)
            and getattr(self,"compress_method","auto")!="deterministic"
            and (self.itensor_version=="python"
                 or not getattr(self,"conserved_sector",None)))


def _weighted_sum(self,wfs,coefs):
    """sum_k coefs[k]*wfs[k] truncated once, at the chain's maxm and
    cutoff, by the session's sum_mps_weighted"""
    from .mpsalgebra import push_sweep_params
    from . import mps
    push_sweep_params(self)
    h = self._session.sum_mps_weighted([w.cpp_handle for w in wfs],
                                       [complex(c) for c in coefs])
    return mps.MPS(self,cpp_handle=h).copy()


def _lanczos_basis_mps(self,Hmpo,v,nkry):
    """MPS analogue of algebra/rootn.py's lanczos_basis: build an
    orthonormal Lanczos basis of MPS vectors for Hmpo seeded by v, and
    the resulting real tridiagonal (alphas,betas). Every MPO application
    (Hmpo*q) truncates via the chain's ordinary self.maxm/self.cutoff,
    exactly like every other MPS operation in this codebase -- nkry plays
    the role of the paper's bond dimension m (see algebra/rootn.py's own
    module docstring).

    The invariant-subspace break compares beta against ||H q_0||, through
    the same algebra/rootn.py is_breakdown rule the ED builder uses (with
    its looser MPS factor): it was an absolute beta<1e-10, so on s*H the
    basis collapsed to the seed from s of about 2e-10 on v3, a hundred
    times earlier than the ED twin (2026-09-25b audit, finding 21).

    Where _one_sum_applies, a step forms w = H q_k - sum_i c_i q_i, with
    c_i = <q_i|H q_k>, as one truncated sum of all the terms, REORTH_PASSES
    times, where the pairwise route truncates once per term: about 13
    truncated sums per step at nkry=20."""
    from .algebra.rootn import is_breakdown, BREAKDOWN_RTOL_MPS
    nrm = np.sqrt(v.dot(v).real)
    q = (1./nrm)*v
    Q = [q]
    alphas = []
    betas = []
    qprev = None
    beta = 0.0
    href = None # ||H q_0||, the scale beta is compared against
    one_sum = _one_sum_applies(self)
    for it in range(nkry):
        w = Hmpo*Q[-1]
        if href is None: href = np.sqrt(abs(w.dot(w).real)) # H q_0
        if one_sum:
            if it==nkry-1: # only alpha is read off the last step
                alphas.append(Q[-1].dot(w).real)
                break
            for p in range(REORTH_PASSES):
                c = [qi.dot(w) for qi in Q]
                if p==0: alpha = c[-1].real # real for Hermitian H
                w = _weighted_sum(self,[w]+Q,[1.0]+[-x for x in c])
            alphas.append(alpha)
        else:
            if qprev is not None: w = w - beta*qprev
            alpha = Q[-1].dot(w).real # real for Hermitian H
            alphas.append(alpha)
            w = w - alpha*Q[-1]
            for qi in Q: w = w - qi.dot(w)*qi # full reorthogonalization
        if it==nkry-1: break
        beta = np.sqrt(abs(w.dot(w).real))
        if is_breakdown(beta,href,BREAKDOWN_RTOL_MPS): break # invariant subspace
        betas.append(beta)
        qprev = Q[-1]
        Q.append((1./beta)*w)
    return Q,np.array(alphas),np.array(betas)


def _apply_fractional_resolvent_mps(self,Hmpo,v,omega,e0,eta,N,nkry,
        basis=None):
    """Apply (omega-H+e0+i*eta)^{-1/N} to the MPS v, approximated within a
    Lanczos subspace of dimension nkry seeded by v itself -- same
    recipe/derivation as algebra/rootn.py's apply_fractional_resolvent,
    operating on MPS objects instead of numpy vectors.

    `eta` is carried through with its sign, so this serves the advanced
    (eta<0) recursion as well as the retarded one. No branch handling is
    needed for that: z = omega-e+e0+1j*eta never touches the negative
    real axis for eta!=0, numpy's principal branch puts arg(z**(1./N)) in
    (-pi/N,pi/N), and N-fold composition therefore lands back on arg(z)
    without ever crossing a cut -- including the eta<0, omega-e+e0<0
    quadrant, where arg(z) is in (-pi,-pi/2). Confirmed numerically on a
    4-site complex-hopping chain: the two-pass result agrees with
    algebra/rootn.py's exact ED answer to 8.2e-07 at N=6/nkry=16, the
    ordinary MPS/Lanczos error of this route, not the ~0.5 a wrong sheet
    would give. Returns the MPS and the dimension of the basis, below nkry
    when it closed on an invariant subspace.

    `basis` is (norm of v, Q, alphas, betas) when the Lanczos basis of v is
    already built (_seed_basis)."""
    if basis is None:
        nrm = np.sqrt(v.dot(v).real)
        Q,alphas,betas = _lanczos_basis_mps(self,Hmpo,v,nkry)
    else: nrm,Q,alphas,betas = basis
    m = len(alphas)
    T = np.diag(alphas)
    for i in range(m-1):
        T[i,i+1] = betas[i]
        T[i+1,i] = betas[i]
    es,V = np.linalg.eigh(T) # T real symmetric -> V real orthogonal
    coords = np.zeros(m,dtype=complex)
    coords[0] = nrm # v's coordinates in this basis: Q[0]=v/nrm by construction
    gamma = V.T@coords # V real, no conjugate needed
    f = 1./((omega-es+e0+1j*eta)**(1./N))
    gamma = f*gamma
    coords = V@gamma
    if _one_sum_applies(self) and m>1:
        return _weighted_sum(self,Q,coords),m
    vnew = coords[0]*Q[0]
    for i in range(1,m): vnew = vnew + coords[i]*Q[i]
    return vnew,m
