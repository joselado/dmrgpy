from __future__ import print_function
import numpy as np
from . import operatornames


def dynamical_correlator(self,es=np.linspace(-1.,10,100),
        delta=1e-1,name=None,N=8,nkry=20,i=0,j=0):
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
    Hmpo = self.toMPO(self.hamiltonian) # built once, shared across frequencies/steps
    # the first of the N steps starts from B|GS> at every frequency and for
    # both signs of eta, so its Lanczos basis is built once
    seed = _seed_basis(self,Hmpo,B*wf0,nkry)
    out = []
    for e in es:
        o = rootn_correction_vector(self,A,B,e,delta,wf0=wf0,Hmpo=Hmpo,
                N=N,nkry=nkry,seed=seed)
        out.append(o)
    return es,np.array(out)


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
    e0 = self.e0
    if seed is None: seed = _seed_basis(self,Hmpo,B*wf0,nkry)
    v = seed[0] # phi = O_j|GS>, the p=0 seed
    # One generator for the sketched applies and sums of the N steps
    # (sketchstream.py), seeded again for every resolvent: a stream over
    # the frequencies would make the value at one frequency depend on the
    # grid, and the -eta pass would no longer be the conjugate of the +eta
    # one bit for bit
    from .sketchstream import sketch_stream
    with sketch_stream(self):
        for p in range(N):
            v = _apply_fractional_resolvent_mps(self,Hmpo,v,omega,e0,eta,N,
                    nkry,basis=seed[1:] if p==0 else None)
    return wf0.dot(A*v) # <GS|A|x>


def rootn_correction_vector(self,A,B,omega,eta,N=8,nkry=20,
        wf0=None,Hmpo=None,seed=None):
    """
    Dynamical correlator of the pair (A,B) at frequency `omega`, in
    dmrgpy's house convention (see src/dmrgpy/dynamics.py's module
    docstring): the complex Lehmann density
    i*(G^R-G^A)/(2*pi) = sum_n M_n*eta/(pi*((omega-D_n)^2+eta^2)),
    with M_n = <GS|A|n><n|B|GS>.

    Both resolvents are computed, at +i*eta and -i*eta, which is why this
    runs the root-N recursion twice -- exactly as algebra/rootn.py's ED
    implementation of the same submode does, and for the same reason.
    There is no shortcut: unlike the correction-vector method (cvm.py),
    whose linear system for -eta is the same system with the right-hand
    side negated, the root-N recursion applies a *function* of H, so the
    -eta pass genuinely re-seeds N new Lanczos subspaces. Nor does
    conjugation help, since conj(G^R_{A,B}) = G^A_{B^dag,A^dag} is the
    advanced resolvent of a *different* operator pair; it collapses to
    G^A_{A,B} only for A = B^dag, which is precisely the case in which
    the two conventions already coincide.

    This used to return -Im(G^R)/pi from the +eta pass alone, half the
    work, which equals the above only for real M_n (i.e. A = B^dag) and
    otherwise carries a dispersive term whose principal-value tails break
    the integral dw = <GS|A B|GS> sum rule. Measured on a 4-site
    complex-hopping fermionic chain with A = Cdag_0, B = C_2: the
    mode="DMRG" answer sat 5.720e-01 away from the complex density (on a
    correlator peak of 0.6135) and 4.8e-08 from the old convention, i.e.
    submode="ROOTN" returned a different observable depending on `mode`,
    while mode="ED" submode="ROOTN" was already 7.9e-16 from the density.
    With both passes it is 8.2e-07 from the density on that pair (at
    N=6/nkry=16), i.e. on the convention up to this route's own
    MPS/Lanczos error. For A = B^dag nothing moves at all -- and the
    returned value is then exactly real, not merely real to roundoff,
    whenever H is real: the -eta pass is the bitwise complex conjugate of
    the +eta one, so 1j*(gp-conj(gp))/(2*pi) has an identically zero
    imaginary part. (2026-09 audit, finding #5.)
    """
    if wf0 is None: wf0 = self.get_gs()
    else: # a state of another backend, chain or storage
        from . import mpsinterop
        wf0 = mpsinterop.native(self,wf0)
    if Hmpo is None: Hmpo = self.toMPO(self.hamiltonian)
    if seed is None: seed = _seed_basis(self,Hmpo,B*wf0,nkry)
    gp = rootn_resolvent(self,A,B,omega,eta,N=N,nkry=nkry,
            wf0=wf0,Hmpo=Hmpo,seed=seed) # retarded
    gm = rootn_resolvent(self,A,B,omega,-eta,N=N,nkry=nkry,
            wf0=wf0,Hmpo=Hmpo,seed=seed) # advanced
    return 1j*(gp-gm)/(2.*np.pi)


# The passes of classical Gram-Schmidt in each Lanczos step of the one-sum
# route (_one_sum_applies): the second takes out what the truncation of the
# first left along the basis
REORTH_PASSES = 2


def _one_sum_applies(self):
    """Whether a Lanczos step sums its reorthogonalization as one truncated
    sum of all the terms (the session's sum_mps_weighted, which takes the
    random sketch of compress_method), instead of one truncated pairwise
    sum per term. On itensor_version="python" and 3 outside a conserved
    sector, unless compress_method="deterministic", which keeps the old
    pairwise route."""
    return (self.itensor_version in ("python",3)
            and getattr(self,"compress_method","auto")!="deterministic"
            and not getattr(self,"conserved_sector",None))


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
    """Apply (omega-H+e0+i*eta)^{1/N} to the MPS v, approximated within a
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
    ordinary MPS/Lanczos error of this route (see
    rootn_correction_vector's docstring), not the ~0.5 a wrong sheet
    would give.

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
        return _weighted_sum(self,Q,coords)
    vnew = coords[0]*Q[0]
    for i in range(1,m): vnew = vnew + coords[i]*Q[i]
    return vnew
