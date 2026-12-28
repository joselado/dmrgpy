"""The shells of an NRG read off the bond basis of a DMRG state, and the
hand-over from a DMRG head to an NRG tail (milestones N2 and N3 of
docs/nrg_mps_kondo_plan.md).

A matrix product state of a Wilson chain is an NRG in disguise
(Verstraete et al., cond-mat/0504305): its left isometries A_0 ... A_p map
the Fock space of sites 0..p onto chi_p states, the left basis of bond p,
and that basis plays the part of the kept states of the shell p. Saberi,
Weichselbaum and von Delft (arXiv:0804.0193) showed that a DMRG ground
state of a Wilson chain holds the NRG kept states of every shell when its
bond dimension is large enough. Here the chain is ysr.spin_chain_on_metal
(ysr.kondo_chain for ns = 1 has the same layout): spins on sites
0..ns-1, the Wilson chain on ns..ns+n-1, so Wilson site k is site
p = ns + k of the MPS, and the shell k of nrgspectral (the spins and the
Wilson sites 0..k) is the left block of bond p.

What is computed. Any operator O that acts on sites 0..p only is written
in the left basis by contracting the MPO the backend exports
(task.mpo_arrays on "python", Chain.mpo_site_arrays on v3, the arrays
TASK uses) with the left isometries of task.mixed_gauge, after a
compression that brings the MPO to bond dimension 1 right of p; each MPO
tensor right of p must then be a multiple of the identity, which is
checked. So the site conventions and the Jordan-Wigner strings are those of
the backend, with no copy of them here. The block Hamiltonian H_p is the
sum of the terms of H with every factor on sites <= p.

Labels. The tail of N3 needs the left basis graded by the charge and S^z
of the block. N_p and S^z_p are written in the left basis and diagonalized
together; their eigenvalues must be integers (half-integers for S^z) to
GRADE_TOL, or graded_basis raises. The left basis is graded when the state
has a definite total N and S^z and the cut at maxm does not split a
degenerate set of Schmidt values across labels. A plain solve of a doublet
or a triplet is an arbitrary member of the multiplet, so head_state solves
in the sector (Nf, 2Sz) and promotes the state to dense indices.

What a shell from DMRG is and is not. The block Hamiltonian in the left
basis is P H_p P, P the projector on the chi_p states. Its eigenvalues are
upper bounds of the lowest exact ones of H_p (Cauchy interlacing), and the
sum of its k lowest equals that of H_p exactly when the basis holds the k
lowest eigenstates. flow_diagram reports these levels, in units of the
scale omega_p of the shell, so a comparison with the exact NRG of
nrgspectral at the same shell measures the basis error. The left basis
holds at most the dimension of the right part of the chain, 4^m for m
sites after p.

The hand-over (handover_shell). At bond p the block Hamiltonian, the
labels, the two matrices of f_{p s} the next hopping needs and the tip
vertices X^dag_sigma of ysr.tunneling_operators become an
nrgspectral.StartShell; the tail is then nrgspectral.spectral_poles on the
Wilson sites after p. The anticommutator {X, X^dag} is projected as one
operator, so the sum rule of the result is <{X, X^dag}> on the state the
shell is cut from, and the part of X^dag|GS> outside the left basis is
missing from the poles: missing_weight = sum_rule - total.
"""

import copy

import numpy as np

from . import nrgspectral

GRADE_TOL = 1e-8 # the eigenvalues of N_p and 2 S^z_p must be integers to this
IDENTITY_TOL = 1e-10 # an MPO tensor right of the block is c*identity to this
BLOCK_TOL = 1e-4 # the block Hamiltonian couples two labels by at most this
# (first order in the error of the state, whose energies it moves at second
# order; the size dropped is kept as info["off_block"] of the shell)


def _layout(fc):
    """ns (the spin sites, the 2S sites of a kondo_chain of spin S) and the
    sites of the Wilson chain of fc."""
    imp = list(getattr(fc, "impurity", []))
    wil = getattr(fc, "wilson", None)
    if wil is None:
        ch = getattr(fc, "channels", None)
        if not ch or len(ch) != 1:
            raise ValueError("nrgmps needs a chain of ysr.spin_chain_on_metal "
                             "or ysr.kondo_chain (one Wilson chain after the "
                             "spins)")
        wil = ch[0]
    wil = list(wil)
    if wil != list(range(len(imp), len(imp) + len(wil))):
        raise ValueError("nrgmps needs the Wilson chain right after the spins")
    return len(imp), wil


def _anisotropic(fc):
    """Whether the impurity of fc has a uniaxial anisotropy that breaks the
    spin rotations (kondo_chain with Dz and S > 1/2; a constant for spin
    1/2). The flip of all spins stays a symmetry."""
    return (getattr(fc, "Dz", 0.0) != 0.0
            and getattr(fc, "spin", None) is not None and fc.spin > 0.5)


def head_state(fc, Nf=None, Sz=None):
    """A copy of fc solved by DMRG in the sector (Nf electrons, 2S^z = Sz)
    and promoted to dense indices, so that its left bases are graded.
    The default is half filling, Nf = number of sites (one electron on
    every spin site and on average one per Wilson site), and Sz = Nf mod 2,
    the smallest |2S^z|, which holds a member of the ground multiplet at
    B = 0. Sz="auto" solves every 2S^z from -(ns+1) to ns+1 of the parity
    of Nf and keeps the lowest (the default when the spins are in a
    field, fc.B_imp != 0, and for a spin S > 1/2 with an anisotropy, where
    only 2S^z >= 0 is solved at B = 0). The solve starts from the warm solve of
    ysr._seed_impurity_charge, on both backends, since no term moves
    charge onto a spin site and a sector solve keeps the site charges of
    its start; every solved state is checked to hold one electron
    on every charge-frozen spin site (fc.penalized when the chain has an
    Anderson level, else all of them).

    With an Anderson level (ysr.anderson_spin_chain) the charge of the
    ground state need not be half filling away from ed = -U/2, so
    Nf="auto", the default there, solves Nf = n0 - 1, n0 and n0 + 1
    (n0 the number of sites) and keeps the lowest. Returns (chain, E0)."""
    from . import ysr
    from .mpsjulialive.twin import session_chain
    fc = session_chain(fc, "The DMRG head of the NRG")
    if fc.itensor_version not in ("python", 3):
        raise NotImplementedError("nrgmps: itensor_version=\"python\" or 3, "
                                  "got %r" % (fc.itensor_version,))
    ns, wil = _layout(fc)
    if Nf is None:
        Nf = "auto" if getattr(fc, "anderson", None) else ns + len(wil)
    if isinstance(Nf, str):
        if Nf != "auto":
            raise ValueError("Nf must be an integer or \"auto\", got %r"
                             % (Nf,))
        n0, best = ns + len(wil), None
        for nf in (n0 - 1, n0, n0 + 1):
            if not isinstance(Sz, (str, type(None))) and (nf - Sz) % 2:
                continue # a fixed 2Sz takes the charges of its parity only
            c, e = head_state(fc, Nf=nf, Sz=Sz)
            if best is None or e < best[1] - 1e-12*max(1.0, abs(e)):
                best = (c, e)
        return best
    if Sz is None:
        Sz = ("auto" if getattr(fc, "B_imp", 0.0) != 0.0 or _anisotropic(fc)
              else Nf % 2)
    if isinstance(Sz, str):
        if Sz != "auto":
            raise ValueError("Sz must be an integer (2S^z) or \"auto\", got %r"
                             % (Sz,))
        best = None
        lowest = -(ns + 1) if getattr(fc, "B_imp", 0.0) != 0.0 else 0
        for s2 in range(lowest, ns + 2):
            if (Nf - s2) % 2:
                continue
            c, e = head_state(fc, Nf=Nf, Sz=s2)
            if best is None or e < best[1] - 1e-12*max(1.0, abs(e)):
                best = (c, e)
        return best
    if (Nf - Sz) % 2:
        raise ValueError("Nf and 2Sz must have the same parity, got %r and %r"
                         % (Nf, Sz))
    c = copy.deepcopy(fc)
    c.set_conserved_sector(Nf=int(Nf), Sz=int(Sz))
    # On "python" too: its in-sector start is a sum of product states that
    # permute one set of site states, which can hold no state with one
    # electron on each of several spins, and the solve then stops at
    # _check_impurity_charge with a spin site empty or doubly occupied (a
    # head of 3 spins on 4 Wilson sites at 2Sz = 1, maxm 64, 20 sweeps).
    ysr._seed_impurity_charge(c, ns)
    e0 = float(np.real(c.gs_energy()))
    ysr._check_impurity_charge(c, getattr(c, "penalized", ns), "DMRG")
    keep_sweep_record(c, e0)
    c.promote_to_dense()
    c.head_sector = dict(Nf=int(Nf), Sz=int(Sz))
    return c, e0


class Export(object):
    """The ground state of a chain as left isometries (As[j], shape
    (chi_{j-1}, d, chi_j)) and a builder of MPO arrays for any
    MultiOperator (mpo(op)), on "python" and on 3. pad_bonds goes to
    task.mixed_gauge ("full" completes every left basis to the whole
    space of its block, for tests).

    The state is taken in a real gauge (real_export). real_residual is
    the residual of real_gauge and real_dropped the weight of the state
    that the real gauge removed, 1 - |<real|state>|^2. A residual above
    REAL_TOL is accepted when that weight is within the truncation of
    the solve (truncation_weight), and refused otherwise."""

    def __init__(self, fc, pad_bonds=None):
        from . import taskdmrg
        from .pyitensor import task, backend
        from .mpsjulialive.twin import session_chain
        fc = session_chain(fc, "The DMRG head of the NRG")
        if fc.itensor_version not in ("python", 3):
            raise NotImplementedError("nrgmps: itensor_version=\"python\" or "
                                      "3, got %r" % (fc.itensor_version,))
        taskdmrg.ground_state(fc)
        s = fc._session
        if fc.itensor_version == "python":
            from .pyitensor.chain import _mps_arrays_lpr
            Ms = _mps_arrays_lpr(s.wf0)
            self._mpo = lambda terms: task.mpo_arrays(s._mpo(terms))
        else:
            Ms = s.mps_site_arrays(s.gs_wavefunction())
            self._mpo = lambda terms: s.mpo_site_arrays(
                s.build_operator(terms))
        As, _, Cs = task.mixed_gauge([np.asarray(M) for M in Ms])
        As = [np.asarray(backend.to_host(A)) for A in As]
        Cs = [np.asarray(backend.to_host(C)) for C in Cs]
        As, self.real_residual, self.real_dropped = real_export(
            As, Cs, allowed=truncation_weight(fc, len(As) - 1))
        if pad_bonds is not None: # padded after the real gauge, so in reals
            As, _, _ = task.mixed_gauge(As, pad_bonds=pad_bonds)
            As = [np.ascontiguousarray(np.real(backend.to_host(A)))
                  for A in As]
        self.As = As
        self.L = len(self.As)

    def mpo(self, op):
        from .pyitensor import task, backend
        W = task.compress_mpo([np.asarray(w) for w in self._mpo(op.to_terms())])
        return [np.asarray(backend.to_host(w)) for w in W]

    def chi(self, p):
        return self.As[p].shape[2]

    def flipped(self, u):
        """The same Export with the state R|GS>, R the product of the local
        orthogonal matrix u on every site (spin_flip_matrix): the left
        isometries are u applied to the physical index of each tensor."""
        out = copy.copy(self)
        out.As = [np.ascontiguousarray(np.einsum("st,atb->asb", u, A))
                  for A in self.As]
        return out

    def overlap(self, other, p):
        """<a|b> between the left basis of bond p of self (bra) and of
        other (ket), a chi x chi' matrix."""
        Lm = np.ones((1, 1))
        for j in range(p + 1): # two pair contractions, chi^3 d (a single
            # three-operand einsum loops over all five indices, chi^4 d)
            X = np.tensordot(Lm, self.As[j].conj(), axes=(0, 0)) # b, s, c
            Lm = np.tensordot(X, other.As[j], axes=([0, 1], [0, 1])) # c, d
        return Lm

    def block_matrix(self, op, p, other=None):
        """<a|O|b> in the left basis of bond p (between sites p and p+1),
        O a MultiOperator with every factor on sites <= p. other: an Export
        whose left basis is the ket (default self)."""
        ket = self.As if other is None else other.As
        W = self.mpo(op)
        r = np.ones(1)
        for j in range(self.L - 1, p, -1): # right of the block: c * identity
            w = W[j]
            d = w.shape[1]
            T = np.einsum("asst->at", w)/d
            dev = w - T[:, None, None, :]*np.eye(d)[None, :, :, None]
            if np.max(np.abs(dev)) > IDENTITY_TOL*max(1.0, np.max(np.abs(w))):
                raise ValueError("block_matrix: the operator acts on site %d, "
                                 "right of the block 0..%d" % (j, p))
            r = T @ r
        Lm = np.ones((1, 1, 1))
        for j in range(p + 1):
            A = self.As[j]
            X = np.tensordot(Lm, A.conj(), axes=(0, 0)) # w, a', s, b
            X = np.tensordot(X, W[j], axes=([0, 2], [0, 1])) # a', b, t, w'
            Lm = np.tensordot(X, ket[j], axes=([0, 2], [0, 1])) # b, w', b'
        M = np.tensordot(Lm, r, axes=(1, 0))
        if np.iscomplexobj(M):
            if np.max(np.abs(M.imag)) > 1e-10*max(1.0, np.max(np.abs(M))):
                raise ValueError("block_matrix: a complex matrix in the left "
                                 "basis; nrgmps needs a real state")
            M = M.real
        return np.ascontiguousarray(M)


REAL_TOL = 1e-4 # the weighted left basis is closed under conjugation to this


def real_gauge(As, Cs=None, tol=REAL_TOL):
    """The left isometries As of a state that is real up to a global
    phase, in a real gauge: at every bond a real orthonormal basis close
    to the span of the left basis, and the matrix that relates the two
    moved into the next tensor; the last tensor loses the global phase.
    The "python" backend returns such a state in a complex gauge.

    The basis is the leading left singular vectors of [Re M, Im M], M the
    left basis of the bond written in the real gauge of the bonds before
    and weighted by the bond matrix of the state (Cs, the site-centre
    tensors of task.mixed_gauge, None for no weight). The weight matters:
    a direction with a Schmidt value of 1e-6 is fixed by the state only to
    about 1e-15/1e-6, and without it such directions fail the test below
    (residual 3.7e-4 on a 6-site chain whose state is real to 1e-15).

    Returns (real As, residual): the residual is the largest relative
    singular value beyond the bond dimension (zero for a weighted span
    closed under conjugation) and, last, the imaginary part left on the
    last tensor. It measures how far the state is from real, which for a
    solved state is the accuracy of the solve: the exact ground state of a
    real H in its sector is real, and a 7-site "python" solve at 20
    sweeps was real to 2.5e-7 with a residual of 1.1e-6. The real basis
    is the closest one to the weighted span, so it moves the left basis by
    about as much. Raises above tol (1e-4), which no state converged at
    its full bond dimension reaches. A truncated state of the complex
    sector solve of "python" does reach it (real_export), so Export
    calls with tol = inf and judges the result itself."""
    if all(not np.iscomplexobj(A) or not np.any(A.imag) for A in As):
        return [np.ascontiguousarray(np.real(A)) for A in As], 0.0
    out, res = [], 0.0
    G = np.ones((1, 1), dtype=complex)
    L = len(As)
    for j, A in enumerate(As):
        X = np.tensordot(G, A, axes=(1, 0))
        a, d, b = X.shape
        M = X.reshape(a*d, b)
        if j == L - 1:
            k = np.argmax(np.abs(M))
            ph = M.flat[k]/abs(M.flat[k])
            M = M/ph
            res = max(res, float(np.max(np.abs(M.imag))/np.max(np.abs(M))))
            out.append(np.ascontiguousarray(M.real.reshape(a, d, b)))
            break
        Mw = M
        if Cs is not None: # the bond matrix: C_j = A_j Lambda_j
            A2 = A.reshape(-1, b)
            Lam = A2.conj().T @ np.asarray(Cs[j]).reshape(-1, Cs[j].shape[2])
            Mw = M @ Lam
        U, S, _ = np.linalg.svd(np.concatenate([Mw.real, Mw.imag], axis=1),
                                full_matrices=False)
        if len(S) > b and S[0] > 0:
            res = max(res, float(S[b]/S[0]))
        Q = U[:, :b]
        G = Q.T @ M
        out.append(np.ascontiguousarray(Q.reshape(a, d, b)))
    if res > tol:
        raise RuntimeError("real_gauge: the left basis is not closed under "
                           "complex conjugation (residual %.2e): the state "
                           "is not real up to a phase" % res)
    return out, res


def _mps_inner(bra, ket):
    """<bra|ket> of two lists of site arrays (chi_left, d, chi_right), by
    pair contractions."""
    E = np.ones((1, 1))
    for A, B in zip(bra, ket):
        X = np.tensordot(E, np.conj(A), axes=(0, 0)) # ket bond, s, bra bond
        E = np.tensordot(X, B, axes=([0, 1], [0, 1])) # bra bond, ket bond
    return E[0, 0]


HEAD_ENERGY_TOL = 1e-9 # the kept sweep record is that of the state the chain
# holds while the energy of the chain is the solve's to this, relative to
# max(1, |E|)


def keep_sweep_record(c, e0):
    """Keep the sweep record of the sector solve of the head c, of energy
    e0, as c.head_sweep = dict(truncerr, energy), for truncation_weight.
    Call it after the solve and before promote_to_dense.

    The record of a solve is c.gs_certificate
    (groundstate.check_gs_convergence), and it does not survive the
    promotion: promote_to_dense marks the promoted copy as a set state,
    and the first read after it (groundstate._take_injected_state, which
    Export triggers through taskdmrg.ground_state) clears gs_certificate,
    as for every set state, and the session drops its own record with
    its energy. The promoted state is the solved one exactly, so its
    truncation is still that of the solve."""
    cert = getattr(c, "gs_certificate", None)
    t = cert.get("truncerr") if isinstance(cert, dict) else None
    c.head_sweep = (None if t is None
                    else dict(truncerr=float(t), energy=float(e0)))


def _sweep_record(fc):
    """The sweep record that describes the state fc holds: gs_certificate
    when the chain has one (a solve that was not promoted), else the
    record kept by keep_sweep_record while the energy of the chain is
    still that of the solve, so that a state set or solved later on the
    same chain does not inherit it. None otherwise."""
    cert = getattr(fc, "gs_certificate", None)
    if isinstance(cert, dict):
        return cert
    kept = getattr(fc, "head_sweep", None)
    e = getattr(fc, "e0", None)
    if not isinstance(kept, dict) or e is None:
        return None
    e = float(np.real(e))
    if abs(e - kept["energy"]) > HEAD_ENERGY_TOL*max(1.0, abs(kept["energy"])):
        return None
    return kept


def truncation_weight(fc, nbonds):
    """The weight that the truncation of the ground-state solve of fc
    explains: the largest discarded weight of its last sweep times the
    number of bonds, the bound that the sector projection of "python"
    uses (Chain._settle_in_sector). The record is fc.gs_certificate, or
    for a head promoted to dense indices the one kept by
    keep_sweep_record (_sweep_record). 0.0 for a state with no sweep
    record, such as one set by the caller."""
    cert = _sweep_record(fc)
    t = cert.get("truncerr") if isinstance(cert, dict) else None
    if t is None or not np.isfinite(t) or t <= 0.0:
        return 0.0
    return float(nbonds)*float(t)


def real_export(As, Cs, allowed=0.0):
    """The state of the left isometries As in a real gauge, for a
    hand-over: (real As, residual, dropped), with real_gauge and its
    residual, and dropped = 1 - |<real|state>|^2, the weight of the state
    that the real gauge removed (0.0 for arrays that are real already).

    Up to REAL_TOL the result is that of real_gauge, as before. Above it
    the state is accepted when dropped <= allowed, the weight that the
    truncation of its solve explains (truncation_weight), and its last
    tensor is normalized; otherwise the RuntimeError of real_gauge.

    Why a truncated state is not refused. The dense sector solve of
    "python" is complex (a start with complex coefficients, complex
    sweeps), and below the exact bond dimension its sweeps do not pin the
    phases of the weakly weighted directions: the residual was 6.9e-4,
    1.3e-4 and 3e-9 for three starts of a head at maxm 12 of 32, and
    4.3e-6 and 1.7e-4 after 20 and 40 sweeps. v3 sweeps in reals and
    never comes here. The part removed is the imaginary part of the state
    at its best phase (2.75e-7 of the weight at the residual 6.9e-4, with
    a truncation of 1.4e-3). For a real H and a real sector the real part
    of a variational state is one too, with an energy above that of the
    state by at most dropped/(1 - dropped) times its energy error (it was
    2.4e-7 lower there), and its block charges stay integers (to 1e-14).
    The start that came out real gave the same hand-over as the two that
    did not (split of the triplet 1.29, 1.29, 1.32 and curve error 0.122
    for all three on the plain basis).

    The scale is the truncation of the solve, not a Schmidt value: the
    largest residual sits on the last bond and the last tensor, where
    the four Schmidt values are all 0.5, so a tolerance relative to the
    smallest Schmidt value of a bond has no meaning there. A state that
    is not real up to a phase for another reason (a complex mixture of a
    degenerate level, dropped of order 0.1, or any state with no sweep
    record) is refused as before."""
    out, res = real_gauge(As, Cs, tol=np.inf)
    if res == 0.0:
        return out, 0.0, 0.0
    nr = float(np.real(_mps_inner(out, out)))
    n = float(np.real(_mps_inner(As, As)))
    dropped = 1.0
    if nr > 0.0 and n > 0.0:
        dropped = max(0.0, 1.0 - abs(_mps_inner(out, As))**2/(nr*n))
    if res > REAL_TOL:
        if not dropped <= allowed:
            raise RuntimeError(
                "real_gauge: the left basis is not closed under complex "
                "conjugation (residual %.2e) and the real gauge removes "
                "%.2e of the weight of the state, more than the truncation "
                "of its solve explains (%.2e): the state is not real up to "
                "a phase" % (res, dropped, allowed))
        out[-1] = out[-1]/np.sqrt(nr)
    return out, res, dropped


def block_hamiltonian(fc, p):
    """The terms of fc.hamiltonian with every factor on sites <= p, as a
    MultiOperator."""
    h = fc.hamiltonian.copy()
    h.op = [term for term in fc.hamiltonian.op
            if all(f[1] <= p for f in term[1:])]
    h.i = len(h.op) - 1
    return h


def block_charges(fc, p):
    """N and S^z of the sites 0..p."""
    N = fc.Nup[0] + fc.Ndn[0]
    Sz = fc.Sz[0]
    for j in range(1, p + 1):
        N = N + fc.Nup[j] + fc.Ndn[j]
        Sz = Sz + fc.Sz[j]
    return N, Sz


def graded_basis(Nm, Szm, tol=GRADE_TOL):
    """Diagonalize the block charge N and S^z together. Returns (V,
    labels): V orthogonal, its columns the graded basis, labels the
    (Q, 2Sz) of each column. Raises when an eigenvalue is not an integer
    (half-integer for S^z) to tol, meaning the left basis mixes labels."""
    q, V = np.linalg.eigh(0.5*(Nm + Nm.T))
    qi = np.round(q)
    if np.max(np.abs(q - qi), initial=0.0) > tol:
        raise RuntimeError("graded_basis: the charge of the left basis is "
                           "not an integer to %.1e (off by %.2e): the basis "
                           "mixes charges; solve in a sector (head_state) or "
                           "raise maxm" % (tol, np.max(np.abs(q - qi))))
    cols, labels = [], []
    for Q in np.unique(qi):
        ix = np.where(qi == Q)[0]
        Vq = V[:, ix]
        s = Vq.T @ Szm @ Vq
        s2, U = np.linalg.eigh(s + s.T) # 2 S^z
        si = np.round(s2)
        if np.max(np.abs(s2 - si), initial=0.0) > tol:
            raise RuntimeError("graded_basis: 2S^z of the left basis is not "
                               "an integer to %.1e (off by %.2e) at Q = %d: "
                               "the basis mixes S^z; solve in a sector "
                               "(head_state) or raise maxm"
                               % (tol, np.max(np.abs(s2 - si)), Q))
        cols.append(Vq @ U)
        labels += [(int(Q), int(x)) for x in si]
    return np.concatenate(cols, axis=1), labels


def _scale(eps, t, k, Lambda):
    """The scale of shell k, as nrgspectral.chain_poles takes it."""
    if k == 0:
        return np.sqrt(Lambda)*abs(t[0]) if len(t) and t[0] != 0 else 1.0
    return abs(t[k - 1])


def chain_derivative(fc, sites, deps, dt):
    """dH/dx of a Wilson chain on the sites of fc, as a MultiOperator:
    sum_k deps[k] N_k + sum_k dt[k] sum_s (f^dag_{k s} f_{k+1 s} + h.c.),
    with the onsite energies and the hoppings of the chain written as the
    ysr builders and nrgclustermps.cluster_head_chain write them, and
    (deps, dt) their derivatives with respect to x = z ln(Lambda)
    (wilsonchain.wilson_chain_dz, chain_dz). sites: the site of every
    Wilson site of the chain, in order; deps one value per site and dt one
    per bond. The couplings of the impurity and an onsite pairing do not
    depend on z, so this is dH/dx of the whole chain (adaptive
    broadening, docs/adaptive_broadening_plan.md, "dH/dz on the
    chain")."""
    sites = [int(x) for x in sites]
    deps = np.asarray(deps, dtype=float).ravel()
    dt = np.asarray(dt, dtype=float).ravel()
    if len(deps) != len(sites) or len(dt) != max(len(sites) - 1, 0):
        raise ValueError("chain_derivative needs one deps per site and one "
                         "dt per bond, %d and %d, got %d and %d"
                         % (len(sites), max(len(sites) - 1, 0), len(deps),
                            len(dt)))
    f0 = sites[0]
    h = 0.0*(fc.Nup[f0] + fc.Ndn[f0])
    for k, f in enumerate(sites):
        if deps[k] != 0.0:
            h = h + deps[k]*(fc.Nup[f] + fc.Ndn[f])
    for k in range(len(sites) - 1):
        a, b = sites[k], sites[k + 1]
        if dt[k] != 0.0:
            h = h + dt[k]*(fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
                           + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])
    return h


def chain_dz(fc, n=None):
    """The derivatives (deps, dt) of the Wilson chain of fc with respect
    to x = z ln(Lambda), from the parameters it stores (fc.wilson_params:
    Lambda, D, z, mesh): wilsonchain.wilson_chain_dz of n sites (default
    the chain of fc), with the default nint of wilson_chain, so that its
    first sites are the derivatives of the chain of fc and of every longer
    chain of the same mesh (tail_chain). None for a chain given by hand
    (wilson=), which stores no parameters."""
    from . import wilsonchain
    wp = getattr(fc, "wilson_params", None)
    if not wp:
        return None
    if n is None:
        n = len(wilson_parameters(fc)[0])
    return wilsonchain.wilson_chain_dz(int(n), Lambda=wp["Lambda"],
                                       band=(-wp["D"], wp["D"]), z=wp["z"],
                                       mesh=wp["mesh"])


def bath_derivative(fc):
    """dH/dx of every Wilson chain of fc, the sum of chain_derivative over
    fc.channels with the derivatives of chain_dz: the builders store
    wilson_params only when every bath is one chain at one twist
    (ysr._chain_on_metal, _shared_metal_chain), so each channel takes the
    same derivatives. None for a chain given by hand."""
    dz = chain_dz(fc)
    if dz is None:
        return None
    out = None
    for ch in fc.channels:
        d = chain_derivative(fc, ch, *dz)
        out = d if out is None else out + d
    return out


def wilson_parameters(fc):
    """(eps, t) of the Wilson chain of fc (fc.wilson_chain, stored by
    ysr.spin_chain_on_metal and ysr.kondo_chain)."""
    wc = getattr(fc, "wilson_chain", None)
    if wc is None:
        raise ValueError("nrgmps needs a chain of ysr.spin_chain_on_metal or "
                         "ysr.kondo_chain, which store fc.wilson_chain")
    return np.array(wc[0]), np.array(wc[1])


def flow_diagram(fc, bonds=None, nlev=40, Lambda=None, pad_bonds=None,
                 export=None):
    """The shells of the DMRG state of fc (head_state first, for a graded
    basis): for every Wilson site k in bonds (default all but the last),
    the lowest nlev eigenvalues of the block Hamiltonian in the left basis
    of bond p = ns + k, relative to its lowest one and in units of the
    scale omega_k of nrgspectral.chain_poles, with their labels (Q - Q0,
    2Sz), Q0 = ns + k + 1 being half filling of the block. Lambda (default
    fc's, from the ratio of the hoppings) sets omega_0. Returns a dict
    k -> dict(levels, labels, chi, omega, E0) with E0 the absolute lowest
    eigenvalue."""
    ns, wil = _layout(fc)
    eps, t = wilson_parameters(fc)
    if Lambda is None:
        Lambda = (abs(t[0]/t[2]) if len(t) > 2 else 4.0)
    ex = export if export is not None else Export(fc, pad_bonds=pad_bonds)
    if bonds is None:
        bonds = range(len(wil) - 1)
    out = {}
    for k in bonds:
        p = ns + k
        H = ex.block_matrix(block_hamiltonian(fc, p), p)
        Nop, Szop = block_charges(fc, p)
        V, labels = graded_basis(ex.block_matrix(Nop, p),
                                 ex.block_matrix(Szop, p))
        Hg = V.T @ H @ V
        E, lab = [], []
        for L in sorted(set(labels)):
            ix = [i for i, l in enumerate(labels) if l == L]
            e = np.linalg.eigvalsh(Hg[np.ix_(ix, ix)])
            E += list(e)
            lab += [(L[0] - (ns + k + 1), L[1])]*len(e)
        E = np.asarray(E)
        order = np.argsort(E, kind="stable")
        om = _scale(eps, t, k, Lambda)
        E0 = float(E[order[0]])
        out[k] = dict(levels=(E[order[:nlev]] - E0)/om,
                      labels=[lab[i] for i in order[:nlev]],
                      chi=ex.chi(p), omega=om, E0=E0)
    return out


JOIN_TOL = 1e-3 # a flipped direction joins the hand-over basis when at least this far outside it
JOINED_FLIP_SHORTCUT = True # _joined_basis takes two of the four blocks of
# an operator from the others: R = (x)u is real orthogonal, so
# <Ra|O|Rb> = <a|R^T O R|b>, the block of the image R^T O R (N and H at
# B = 0 unchanged, -S^z, f_up -> -f_dn, f_dn -> f_up, the tip vertices and
# their anticommutators alike), and for a real symmetric O
# <Ra|O|b> = <a|O|Rb>^T (the second hunt of
# docs/audit_2026_12_13_hole_hunt.md: 14 of the 38 contractions of a
# hand-over, every relation measured to 2.3e-15); False contracts every
# block, for tests
JOINED_FLIP_TOL = 1e-7 # the image and the symmetry of each operator are
# checked first on a random probe basis of the block, both blocks
# contracted in full there, and the operator falls back to the full
# contraction, with a warning, when they differ by more than this times
# the largest probe block: a wrong image differs at order one, while the
# MPO builder of v3 leaves an exactly symmetric H asymmetric by up to about
# 5e-9 (UNION_FLIP_TOL of nrgclustermps, FLIP_TOL)
JOINED_PROBE_BOND = 3 # the bond dimension of the probe basis (cheap: its
# contractions cost (3/chi)^2 of one on the left basis)


def _cached_mpo(ex):
    """ex with its mpo() kept per operator, shared by its copies (flipped
    and the probe): the joined basis builds the MPO of each operator once
    instead of once per block (nrgclustermps._with_cached_mpo)."""
    cache, mpo = {}, ex.mpo
    def cached(op):
        key = id(op)
        if key not in cache:
            cache[key] = (op, mpo(op)) # op is held, so its id stays unique
        return cache[key][1]
    out = copy.copy(ex)
    out.mpo = cached
    return out


def _flip_probe(ex, p, m=JOINED_PROBE_BOND, seed=0):
    """A copy of ex whose left tensors on sites 0..p are random real
    isometries of bond dimension at most m: m orthonormal vectors of the
    block with a component in every charge, on which an operator identity
    such as R^T O R = s O' shows at order one when it is wrong. The
    generator is local, so the global random state is untouched."""
    rng = np.random.default_rng(seed)
    As, bl = [], 1
    for j in range(p + 1):
        d = ex.As[j].shape[1]
        br = min(m, bl*d)
        Q, _ = np.linalg.qr(rng.standard_normal((bl*d, br)))
        As.append(np.ascontiguousarray(Q.reshape(bl, d, br)))
        bl = br
    out = copy.copy(ex)
    out.As = As
    out.is_flip_probe = True
    return out


def _joined_basis(fc, ex, p, Nop, Szop, flips=()):
    """The hand-over basis of handover_shell(symmetric=True): the graded
    left basis of bond p of the state, and, label by label (Q, 2Sz), the
    graded left basis of its flipped partner R|GS> orthogonalized against
    it. A flipped direction is kept when its part outside the span is at
    least JOIN_TOL of its norm: the labels of each basis are integers only
    to the accuracy of the solve, and a nearly dependent direction would
    amplify that error by the inverse of its weight. The basis of (Q, -2Sz)
    is the exact image under R of that of (Q, 2Sz), and the one of 2Sz = 0
    is cut by the eigenvalues of an overlap matrix that commutes with R, so
    the joined basis is closed under R exactly, whatever was cut: a
    splitting of the partner spectra acts on a free moment as a field,
    which the flow makes relevant (with the cut alone, 60% of A off the
    exact route on 3 spins with the metal under the middle spin, without
    the flip average). Returns (bm, labels): bm(op, symmetric=False) the
    matrix of a block operator in the joined basis, which is graded by
    construction.

    The matrix of O is built from the four blocks <a|O|b>, <a|O|Rb>,
    <Ra|O|b> and <Ra|O|Rb>. With JOINED_FLIP_SHORTCUT, <Ra|O|Rb> is
    s <a|O'|b> when R^T O R = s O' is known, which it is for N (N, +1) and
    S^z (S^z, -1) and is given for the others by flips, pairs (op, rule):
    rule +1 or -1 for R^T op R = rule op (the block H at B = 0 is +1), or
    (op2, sign) for R^T op R = sign op2 (spin_flip_matrix: f_up:
    (f_dn, -1), f_dn: (f_up, +1), the tip vertices X^dag_up, X^dag_dn
    alike, their anticommutators (the other one, +1)); and <Ra|O|b> is
    <a|O|Rb>^T for symmetric=True (a real symmetric O; N and S^z always).
    Both are checked per operator on a random probe basis
    (_flip_probe, JOINED_FLIP_TOL) before they are used; an operator that
    fails the check warns and is contracted in full."""
    import warnings
    ex = _cached_mpo(ex)
    u = spin_flip_matrix(fc, ex)
    exr = ex.flipped(u)
    shortcut = bool(JOINED_FLIP_SHORTCUT)
    held = {} # the operators keyed by id, held so that their id stays unique
    rules = {} # id(op): (op2, sign), R^T op R = sign op2
    for op, rule in [(Nop, 1.0), (Szop, -1.0)] + list(flips):
        op2, sign = rule if isinstance(rule, tuple) else (op, rule)
        held[id(op)], held[id(op2)] = op, op2
        rules[id(op)] = (op2, float(sign))
    always_symmetric = {id(Nop), id(Szop)}
    pairs = ((ex, None), (ex, exr), (exr, ex), (exr, None))
    direct = {} # <a|O|b>, which the grading, the check of N and S^z and
    # the images of other operators read again
    def block(op, k):
        """k = 0..3: <a|O|b>, <a|O|Rb>, <Ra|O|b>, <Ra|O|Rb>; k = 0 is
        contracted once per operator."""
        if k == 0 and id(op) in direct:
            return direct[id(op)]
        bra, ket = pairs[k]
        out = bra.block_matrix(op, p, ket)
        if k == 0:
            held[id(op)] = op
            direct[id(op)] = out
        return out
    probe = {}
    def probe_ok(op, rule, symmetric):
        """The image and the symmetry of op on the probe basis."""
        key = (id(op), rule is not None, bool(symmetric))
        if key in probe:
            return probe[key]
        if "P" not in probe:
            probe["P"] = _flip_probe(ex, p)
            probe["Pr"] = probe["P"].flipped(u)
            probe["direct"] = {}
        P, Pr, direct = probe["P"], probe["Pr"], probe["direct"]
        def pd(o):
            if id(o) not in direct:
                direct[id(o)] = P.block_matrix(o, p)
            return direct[id(o)]
        try:
            d = pd(op)
            scale = float(np.max(np.abs(d), initial=0.0))
            dev = 0.0
            if rule is not None:
                img, ref = Pr.block_matrix(op, p), rule[1]*pd(rule[0])
                scale = max(scale, float(np.max(np.abs(img), initial=0.0)),
                            float(np.max(np.abs(ref), initial=0.0)))
                dev = float(np.max(np.abs(img - ref), initial=0.0))
            if symmetric:
                dev = max(dev, float(np.max(np.abs(d - d.T), initial=0.0)))
        except ValueError: # a complex block on the probe
            dev, scale = np.inf, 0.0
        ok = bool(dev <= JOINED_FLIP_TOL*scale) # NaN fails
        if not ok:
            warnings.warn("_joined_basis: on a probe basis the operator "
                          "differs by %.2e from the image under the spin "
                          "flip R = exp(-i pi S^y_tot) it was given, or from "
                          "its transpose (largest probe block %.2e), so it "
                          "does not have that image (a magnetic field?) or "
                          "is not symmetric; its blocks are contracted in "
                          "full" % (dev, scale), RuntimeWarning, stacklevel=3)
        probe[key] = ok
        return ok
    def M(op, symmetric=False):
        b00, b01 = block(op, 0), block(op, 1)
        rule = rules.get(id(op)) if shortcut else None
        sym = shortcut and (symmetric or id(op) in always_symmetric)
        if (rule is not None or sym) and probe_ok(op, rule, sym):
            b10 = b01.T if sym else block(op, 2)
            b11 = rule[1]*block(rule[0], 0) if rule is not None \
                else block(op, 3)
        else:
            b10, b11 = block(op, 2), block(op, 3)
        return np.block([[b00, b01], [b10, b11]])
    O = ex.overlap(exr, p) # <a|R b>
    VA, la = graded_basis(block(Nop, 0), block(Szop, 0))
    # R|a> has the charge of |a> and the opposite 2Sz, so the graded basis
    # of the flipped partner is VA itself with the labels (Q, -2Sz)
    lr = [(q, -s) for (q, s) in la]
    n = VA.shape[0]
    def cols(labs, lab):
        return VA[:, [i for i, x in enumerate(labs) if x == lab]]
    jblocks = {}
    for lab in sorted(set(la) | set(lr)):
        q, s = lab
        if s < 0:
            continue
        a, b = cols(la, lab), cols(lr, lab)
        if s > 0:
            # the state's own vectors, and the flipped ones orthogonalized
            # against them, kept when at least JOIN_TOL outside the span
            S = a.T @ O @ b
            w, U = np.linalg.eigh(np.eye(b.shape[1]) - S.T @ S)
            keep = w > JOIN_TOL**2
            Cc = U[:, keep]/np.sqrt(w[keep])
            top = np.hstack([a, -a @ S @ Cc])
            bot = np.hstack([np.zeros((n, a.shape[1])), b @ Cc])
            jblocks[lab] = (top, bot)
            # the partner label is the image under R, exactly: R(A x + R A y)
            # = (-1)^Q A y + R A x, since R^2 = (-1)^N
            jblocks[(q, -s)] = ((-1.0)**q*bot, top)
        else:
            # 2Sz = 0: R maps the label onto itself, and the overlap matrix of
            # [a, R a] commutes with R, so cutting it by its eigenvalues keeps
            # the span closed under R
            S = a.T @ O @ b
            g, Vg = np.linalg.eigh(np.block([[np.eye(a.shape[1]), S],
                                             [S.T, np.eye(b.shape[1])]]))
            keep = g > JOIN_TOL**2*np.max(g)
            C = Vg[:, keep]/np.sqrt(g[keep])
            jblocks[lab] = (a @ C[:a.shape[1]], b @ C[a.shape[1]:])
    labels, top, bot = [], [], []
    for lab in sorted(jblocks):
        t, b = jblocks[lab]
        top.append(t)
        bot.append(b)
        labels += [lab]*t.shape[1]
    Cj = np.vstack([np.hstack(top), np.hstack(bot)])
    def bm(op, symmetric=False):
        return Cj.T @ M(op, symmetric) @ Cj
    bm.blocks = M # the matrix in [left basis, its flip], for tests
    # the joined basis is orthonormal and graded, to the accuracy of the solve
    G = Cj.T @ np.block([[np.eye(n), O], [O.T, np.eye(n)]]) @ Cj
    Q = np.array([x[0] for x in labels], dtype=float)
    S2 = np.array([x[1] for x in labels], dtype=float)
    dev = max(np.max(np.abs(G - np.eye(len(labels)))),
              np.max(np.abs(bm(Nop) - np.diag(Q))),
              np.max(np.abs(2*bm(Szop) - np.diag(S2))))
    if dev > BLOCK_TOL:
        raise RuntimeError("handover_shell: the joined basis is orthonormal "
                           "and graded only to %.2e" % dev)
    return bm, labels


def spin_flip_matrix(fc, export):
    """The matrix u of R = exp(-i pi S^y_tot) on one site of fc, every site
    of ysr.spin_chain_on_metal being a native spinful site: R c_up R^dag =
    c_dn and R c_dn R^dag = -c_up. It is found on the backend's own basis
    and on-site signs, from the tensors of Cup[0] and Cdn[0] that export
    gives (site 0, where no Jordan-Wigner string enters): |0> and the
    doubly occupied state go to themselves and the two singly occupied
    ones to each other, with the signs that satisfy both relations. Real
    and orthogonal, and it keeps the parity, so the product of u on every
    site is R on the chain."""
    import itertools
    def local(op):
        W = [np.asarray(w) for w in export.mpo(op)]
        if any(w.shape[0] != 1 or w.shape[-1] != 1 for w in W):
            raise RuntimeError("spin_flip_matrix: the MPO of a one-site "
                               "operator is not of bond dimension 1")
        M = W[0][0, :, :, 0]
        for w in W[1:]:
            M = M*np.trace(w[0, :, :, 0])/w.shape[1]
        if np.max(np.abs(np.imag(M))) > 1e-12:
            raise RuntimeError("spin_flip_matrix: a complex on-site matrix")
        return np.real(M)
    Mu, Md = local(fc.Cup[0]), local(fc.Cdn[0])
    nu = np.round(np.diag(Mu.T @ Mu)).astype(int)
    nd = np.round(np.diag(Md.T @ Md)).astype(int)
    def state(a, b):
        ix = np.where((nu == a) & (nd == b))[0]
        if len(ix) != 1:
            raise RuntimeError("spin_flip_matrix: the site is not a spinful "
                               "fermion site of four states")
        return ix[0]
    e00, e10, e01, e11 = state(0, 0), state(1, 0), state(0, 1), state(1, 1)
    for s1, s2, s3 in itertools.product((1.0, -1.0), repeat=3):
        u = np.zeros((len(nu), len(nu)))
        u[e00, e00], u[e01, e10], u[e10, e01], u[e11, e11] = 1.0, s1, s2, s3
        if np.allclose(u @ Mu @ u.T, Md, atol=1e-12) and \
                np.allclose(u @ Md @ u.T, -Mu, atol=1e-12):
            return u
    raise RuntimeError("spin_flip_matrix: no sign choice gives R c_up R^dag = "
                       "c_dn and R c_dn R^dag = -c_up")


def _check_su2(su2, symmetric):
    """Raise for an su2 that is not "auto", True or False, and for
    su2=True with symmetric=False (nrgclustermps._check_su2)."""
    if not (su2 is True or su2 is False
            or (isinstance(su2, str) and su2 == "auto")):
        raise ValueError("su2 must be \"auto\", True or False, got %r"
                         % (su2,))
    if su2 is True and symmetric is False:
        raise ValueError("su2=True closes the hand-over basis under SU(2), "
                         "which holds the flip R = exp(-i pi S^y_tot), but "
                         "symmetric=False is the plain basis, left open "
                         "under R; use symmetric=True or \"auto\", or "
                         "su2=\"auto\"")


def _head_members(fc, ex, export, pad_bonds):
    """The exports of the union of handover_shell with su2: the head (ex,
    with its MPO kept per operator) and the other members of its
    multiplet on its half of S^z (nrgclustermps.multiplet_members, M0 =
    head_sector["Sz"]/2 of a sector state, else read off the state). The
    members come from the state itself, never from a caller's export= or
    a padded export, whose left tensors need not be the state
    (nrgclustermps._su2_exports). At B != 0 the field mixes the multiplets
    of a head (it acts on the spins only, so S^2_tot is not conserved),
    and a warning of the mixing says so. Returns (exports, info), info the
    dict of multiplet_members (S, S2, M, mixing, members)."""
    import warnings
    from . import nrgclustermps as ncm
    cex = ncm._with_cached_mpo(ex)
    src = cex if (export is None and pad_bonds is None) \
        else ncm._with_cached_mpo(Export(fc))
    hs = getattr(fc, "head_sector", None) or {}
    M0 = hs["Sz"]/2.0 if hs.get("Sz") is not None else None
    B = getattr(fc, "B_imp", 0.0)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        info, members = ncm.multiplet_members(fc, src, M0, "handover_shell")
    for w in wl:
        msg = str(w.message)
        if B != 0.0:
            msg += (" (at B = %g the field on the spins mixes the multiplets "
                    "itself, so part of this is not the truncation; "
                    "su2=False leaves the members out)" % B)
        warnings.warn(msg, w.category, stacklevel=3)
    return [cex] + members, info


def handover_shell(fc, k0, U=0.0, imp=None, export=None, pad_bonds=None,
                   Lambda=None, symmetric=False, q=0.0, su2="auto", dH=None):
    """The StartShell of nrgspectral at the Wilson site k0 of the DMRG
    state of fc: the block Hamiltonian, the labels, f_{p s} and the tip
    vertices X^dag_sigma (ysr.tunneling_operators with U and imp, the
    electron at the first Wilson site) in the left basis of bond
    p = ns + k0, graded and diagonalized. anti holds the projected
    anticommutator {X, X^dag} of each vertex, for the sum rule. Q in the
    labels is the charge of the whole block (spin sites included), whose
    parity is the Jordan-Wigner sign of the next site.

    symmetric=True hands over the span of the left bases of
    the state and of its partner R|GS> under the flip of all spins
    (R = exp(-i pi S^y_tot), spin_flip_matrix), orthonormalized through
    their overlap, so that the basis is closed under the flip also for a
    head with a moment (an odd number of electrons), whose own left basis
    is not. It needs no symmetry of H, so it is taken at any field.

    su2 ("auto", the default, or True; only with symmetric=True) also
    closes that basis under S^+_tot and S^-_tot for a head of S >= 1, as
    the cluster route does (nrgclustermps, "The multiplet of a head"): a
    head is solved as one member of its multiplet (a triplet as |1, 0>),
    and its truncated left basis splits the multiplet in the tail like an
    anisotropy (a triplet head of 3 spins, 0.57 of the peak off the exact
    route, its last shell split by 1.8e-2 omega_N against 1e-13 exact).
    The other members on its half of S^z, (S^+)^k|GS> or (S^-)^k|GS>
    (multiplet_members, S read as the allowed value nearest to the
    measured <S^2>, mixing warned above SU2_TOL), join with their flip
    images through nrgclustermps._union_basis (flip=True, cut at
    ENRICH_TOL, the JOIN_TOL of _joined_basis), which is closed under R
    and S^+ alike; with no member (S = |M0|, every doublet and singlet)
    the basis is the one of _joined_basis, bit for bit. The members are a
    larger variational basis, so they are joined at any field too. False
    leaves them out. info["su2"] holds the dict of multiplet_members (None
    with su2=False or symmetric=False) and info["nunion"] the vectors of
    the union before its cut (None without members).

    dH (None by default), a MultiOperator on the sites 0..p, is dH/dx of
    the block (chain_derivative of the Wilson sites 0..k0): its block
    matrix is contracted and rotated as the block Hamiltonian is, and it
    is the seed of the slopes of the tail (StartShell.D, adaptive
    broadening). It is a sum of charges and hoppings, so R^T dH R = dH at
    any field, and it is real symmetric."""
    from .ysr import tunneling_operators
    _check_su2(su2, symmetric)
    ns, wil = _layout(fc)
    if not 0 <= k0 < len(wil) - 1:
        raise ValueError("k0 must be a Wilson site before the last one, "
                         "0..%d, got %r" % (len(wil) - 2, k0))
    p = ns + k0
    eps, t = wilson_parameters(fc)
    if Lambda is None:
        Lambda = (abs(t[0]/t[2]) if len(t) > 2 else 4.0)
    ex = export if export is not None else Export(fc, pad_bonds=pad_bonds)
    Nop, Szop = block_charges(fc, p)
    hb, fu, fd = block_hamiltonian(fc, p), fc.Cup[p], fc.Cdn[p]
    where = {} if imp is None else {"imp": imp}
    Xs = tunneling_operators(fc, U=U, q=q, site=ns, **where)
    antis = []
    for X in Xs:
        Xd = X.get_dagger()
        antis.append(X*Xd + Xd*X)
    su2_info, nunion = None, None
    if symmetric:
        # the joined basis is a larger variational basis, so it needs no
        # symmetry of H: at B != 0 it holds both members of a multiplet the
        # field splits less than the tail resolves, which the plain basis of
        # the lower member alone does not (61% off the exact route at
        # B = 1e-9 on three spins, audit_2026_12_13); the tail averages the
        # partner spectra only at B = 0 (nrgspectral._flip_symmetric).
        # R^T O R of the operators read below (spin_flip_matrix: R c_up
        # R^dag = c_dn, R c_dn R^dag = -c_up), H itself only at B = 0;
        # X^dag_s is a spinor like c^dag_s, and {X, X^dag} of one spin goes
        # to that of the other
        flips = [(fu, (fd, -1.0)), (fd, (fu, 1.0)),
                 (Xs[0], (Xs[1], -1.0)), (Xs[1], (Xs[0], 1.0)),
                 (antis[0], (antis[1], 1.0)), (antis[1], (antis[0], 1.0))]
        if getattr(fc, "B_imp", 0.0) == 0.0:
            flips.append((hb, 1.0))
        if dH is not None: # invariant under the flip at any field
            flips.append((dH, 1.0))
        if su2 is not False and not _anisotropic(fc): # no multiplets there
            exports, su2_info = _head_members(fc, ex, export, pad_bonds)
        if su2_info is not None and su2_info["members"]:
            # the union of the head, its members and their flip images,
            # with the rules the cluster route gives it (f_up, f_dn, and H
            # at B = 0); the tip vertices and their anticommutators are
            # contracted in full, and only H is read as symmetric there
            from . import nrgclustermps as ncm
            ufl = [(fu, (fd, -1.0)), (fd, (fu, 1.0))]
            if getattr(fc, "B_imp", 0.0) == 0.0:
                ufl.append((hb, 1.0))
            if dH is not None:
                ufl.append((dH, 1.0))
            bu, labels, nunion = ncm._union_basis(
                fc, exports, p, {}, flip=True, enrich=False,
                tol=ncm.ENRICH_TOL, flips=ufl)
            bm = lambda op, symmetric=False: bu(op, symmetric and (
                op is hb or op is dH))
        else:
            bm, labels = _joined_basis(fc, ex, p, Nop, Szop, flips=flips)
        V = np.eye(len(labels))
    else:
        bm = lambda op, symmetric=False: ex.block_matrix(op, p)
        V, labels = graded_basis(bm(Nop), bm(Szop))
    chi = len(labels)
    rot = lambda op, symmetric=False: V.T @ bm(op, symmetric) @ V
    H = rot(hb, True)
    c = {1: rot(fu), -1: rot(fd)}
    ops = {"up": rot(Xs[0]), "dn": rot(Xs[1])}
    anti = {name: rot(A, True) for name, A in zip(("up", "dn"), antis)}
    shift = {"up": (1, 1), "dn": (1, -1)}
    om = _scale(eps, t, k0, Lambda)
    seed = None
    if dH is not None:
        seed = rot(dH, True)
        seed = 0.5*(seed + seed.T)
    sh = nrgspectral._shell_from_dense(H, labels, c, ops, shift, om,
                                       anti=anti, block_tol=BLOCK_TOL,
                                       dH=seed,
                                       info=dict(k0=k0, p=p, chi=chi,
                                                 U=U, B=getattr(fc, "B_imp",
                                                                0.0),
                                                 su2=su2_info,
                                                 nunion=nunion))
    return sh, ex


MIN_HANDOVER = 100 # a hand-over basis below this warns (README section 5)
N_MAX = 120 # the longest Wilson chain the tail is given, before its stop rule
OMEGA_MIN = 1e-30 # and the chain ends before its hoppings fall below this
# times the band D (relative: wilson_chain breaks at the same site at any D)
PREFIX_TOL = 1e-12 # the tail starts with the head chain to this, relative to
# the largest hopping of the head
JOINS = ("cut", "fade") # how head_tail_poles joins the tail and TASK at w_join


def join_share(omega, w_join, window, join="cut"):
    """The share f(|w|) of a tail pole at omega in the joined spectrum;
    a TASK pole gets 1 - f. join="cut" is a step, f = 1 below w_join and
    0 from it on. join="fade" goes from 1 at w_join/window to 0 at
    w_join*window as a cosine in log|w|, f = 1/2 at w_join, so that both
    routes contribute in the overlap window where both are valid (README
    section 6: the step put the weight of the two routes on different
    lines and left an error of a few percent of A there that did not fall
    with nkry)."""
    a = np.abs(np.asarray(omega, dtype=float))
    if join == "cut":
        return (a < w_join).astype(float)
    if join != "fade":
        raise ValueError("join must be one of %s, got %r" % (JOINS, join))
    if not window > 1.0:
        raise ValueError("join=\"fade\" needs window > 1, got %r" % (window,))
    with np.errstate(divide="ignore"):
        x = (np.log(a) - np.log(w_join/window))/(2.0*np.log(window))
    return 0.5*(1.0 + np.cos(np.pi*np.clip(x, 0.0, 1.0)))


def _relative_sites(Lambda):
    """The number of sites at which the scale Lambda^(-n/2) of a Wilson
    chain, in units of its band D, reaches OMEGA_MIN."""
    return int(2.0*np.log(1.0/OMEGA_MIN)/np.log(Lambda))


def max_sites(Lambda, D=1.0):
    """The longest tail chain: N_MAX sites, or fewer, so that its scale
    D Lambda^(-n/2) stays above OMEGA_MIN D. OMEGA_MIN is relative to the
    band: wilsonchain.wilson_chain is a Lanczos on levels proportional to
    D, so it loses its precision at a scale of about 1e-35 D, at the same
    site whatever D is (at Lambda = 4 the 120-site chain is broken from
    site 114 on, where |eps|/t passes 1e-3, and |eps|/t grows to 8e8 at
    its end). So the count is the same
    at every D, 99 sites at Lambda = 4, and D does not enter; it stays in
    the signature for the callers that pass it."""
    return int(min(N_MAX, _relative_sites(Lambda)))


def tail_chain(fc, n_tail=None):
    """The Wilson chain the tail runs on: n_tail sites of the mesh of fc
    (fc.wilson_params), whose first sites must be the Wilson chain of fc
    itself. The default is max_sites(Lambda), the same number of sites at
    every band D. An explicit n_tail whose scale goes below OMEGA_MIN D
    warns, since the end of such a chain is near the sites where
    wilson_chain loses its precision."""
    import warnings
    from . import wilsonchain
    wp = getattr(fc, "wilson_params", None)
    eps_h, t_h = wilson_parameters(fc)
    if wp is None:
        raise ValueError("the head was built with wilson= by hand; pass the "
                         "tail chain as wilson_tail=(eps, t)")
    if n_tail is None:
        n = max_sites(wp["Lambda"])
    else:
        n = int(n_tail)
        cap = _relative_sites(wp["Lambda"])
        if n > cap:
            warnings.warn("tail_chain: n_tail=%d goes past %d sites, where the "
                          "scale of the Wilson chain falls below %.0e of the "
                          "band D; wilson_chain loses its precision near 1e-35 "
                          "D, so the end of this chain may be broken"
                          % (n, cap, OMEGA_MIN), RuntimeWarning, stacklevel=2)
    if n < len(eps_h):
        raise ValueError("n_tail=%d is shorter than the head (%d Wilson sites)"
                         % (n, len(eps_h)))
    eps, t = wilsonchain.wilson_chain(n, Lambda=wp["Lambda"],
                                      band=(-wp["D"], wp["D"]), z=wp["z"],
                                      mesh=wp["mesh"])
    return eps, t


def lost_wilson_bonds(fc):
    """The Wilson bonds k (between the Wilson sites k and k+1) whose
    channels the MPO of H on fc's backend has dropped: those whose link
    dimension in the MPO is below that of the first Wilson bond. The last
    bond is left out, since its link dimension is smaller at any |t| (the
    end of the MPO). Until 2026-11-14 the MPO cut a hopping below about
    3e-7 of the unit of H (v3's svdMPO, an absolute 1e-13 on squared
    singular values; "python" one bond earlier), and the deeper Wilson
    sites were nearly decoupled from the chain (README section 9); the
    cutoff of the build is one per bond now (mo_terms.h bond_cutoff_args,
    pyitensor mpobuilder._bond_cutoff_factor), and what is left is H's own
    clean threshold, 1e-12 of its largest coefficient, below which the
    hoppings are not in H at all (from the Wilson site 37 at Lambda = 4 on
    one spin). The MPO is built again from fc.hamiltonian with the
    session's own builder. Returns a sorted list, empty when every
    Wilson bond is whole."""
    from .pyitensor import task
    ns, wil = _layout(fc)
    if len(wil) < 3:
        return []
    from .mpsjulialive.twin import session_chain
    fc = session_chain(fc, "The DMRG head of the NRG")
    s = fc._session
    terms = fc.hamiltonian.to_terms()
    if fc.itensor_version == "python":
        W = task.mpo_arrays(s._mpo(terms))
    elif fc.itensor_version == 3:
        W = s.mpo_site_arrays(s.build_operator(terms))
    else:
        raise NotImplementedError("lost_wilson_bonds: itensor_version=\"python\" "
                                  "or 3, got %r" % (fc.itensor_version,))
    link = [np.shape(W[ns + k])[-1] for k in range(len(wil) - 2)]
    return [k for k in range(len(link)) if link[k] < link[0]]


def _check_prefix(eps, t, eps_h, t_h):
    """Raise unless the tail chain (eps, t) starts with the Wilson chain
    of the head (eps_h, t_h), to PREFIX_TOL of the largest hopping of the
    head: two chains of one mesh agree to about 1e-16 D, so the check is
    the same at every band D."""
    if len(eps) < len(eps_h) or len(t) < len(t_h):
        raise ValueError("the tail chain does not start with the Wilson chain "
                         "of the head: it is shorter than the head")
    tol = PREFIX_TOL*np.max(np.abs(t_h), initial=0.0)
    off = max(np.max(np.abs(eps[:len(eps_h)] - eps_h), initial=0.0),
              np.max(np.abs(t[:len(t_h)] - t_h), initial=0.0))
    if off > tol:
        raise ValueError("the tail chain does not start with the Wilson chain "
                         "of the head: off by %.2e, against %.0e of its "
                         "largest hopping" % (off, PREFIX_TOL))


class HeadTailSpectrum(object):
    """Result of head_tail_poles: omega, weight (the joined poles: the tail
    below w_join, TASK above, or both in the window with join="fade", each
    weight times its share of join_share), tail (the NRGSpectrum of the tail), task
    (the TASK poles of the head, the dict of head_task_poles, or None),
    w_join, omega_k0 (the scale of the hand-over shell), k0, chi (the
    size of the hand-over basis), E0 (of the head), sum_rule (sum over
    sigma of <{X, X^dag}> on the head state), missing_weight (sum_rule
    minus the weight of the tail poles at every energy: the part of
    X^dag|GS> outside the hand-over basis), overlap (the weights of both
    routes in the window w_join/window to w_join*window, by sign of w,
    and on each side of w_join), join, su2 (the multiplet of the head,
    handover_shell's info["su2"]) and the head chain (chain). An adaptive
    call adds sens, residual, slopes, window_sens and task_edge (no pole
    at or above it is narrowed, zaverage.task_sensitivity(edge=))."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def head_tail_poles(fc, m=4, k0=None, n_tail=None, keep=800, T=0.0, U=0.0,
                    nkry=90, w_join=None, stop_tol=1e-4, stop_extra=6,
                    wilson_tail=None, task=True, Nf=None, Sz=None,
                    window=None, solved=False, pad_bonds=None, symmetric="auto",
                    flip=None, join="fade", q=0.0, su2="auto",
                    adaptive=False, b=None, wilson_tail_dz=None, b_min=None):
    """Poles of the STM spectrum A(w) of ysr.py on the chain fc (a
    ysr.spin_chain_on_metal, or a spin-1/2 ysr.kondo_chain at Delta = 0,
    or a ysr.anderson_spin_chain with one level, whose tip vertex is
    d^dag_s + q f^dag_{0 s}),
    with a DMRG head and an NRG tail (docs/nrg_mps_kondo_plan.md, N3
    and N4).

    The head is fc solved in its sector (head_state(fc, Nf, Sz), skipped
    with solved=True, when fc is already such a state). fc must hold the
    Hamiltonian its builder set (ysr.check_built_hamiltonian): the field,
    which decides 2Sz and the flip average, and the chain of the tail are
    read from the record of the builder. Its left basis at
    the Wilson site k0 (default the m-th site before the last one of fc)
    becomes the start shell of an NRG (handover_shell), which runs on the
    Wilson sites after k0 of the same mesh (tail_chain: up to n_tail
    sites, default max_sites(Lambda), the same at every band D, or
    wilson_tail=(eps, t)) with keep states per shell. The tail must start
    with the Wilson chain of fc (_check_prefix), and k0 and the tail are
    checked before the head is solved. At T = 0 it stops stop_extra
    shells after the fixed point
    (stop_tol, nrgspectral.iterate); at T > 0 at the first shell below
    T/100. task=True adds the TASK poles of the head state
    (head_task_poles, nkry blocks of four) above w_join (default omega_k0,
    the scale of the hand-over shell) and keeps the tail below it. join
    says how (join_share): "fade" (the default, the author's pick of
    2026-11-14) is a cosine in log|w| from w_join/window to w_join*window
    (window: default Lambda), which keeps each route where it is valid
    and both in between, and "cut" a step at w_join, whose error around
    w_join does not fall with nkry (README section 6). With task=False the tail is kept below w_join
    whatever join is. T > 0 applies to the tail only: TASK is a T = 0
    method, so T has to be far below the lowest energy where TASK enters
    (a RuntimeWarning above a tenth of w_join, or of w_join/window with
    "fade"). pad_bonds goes to
    handover_shell ("full" completes the hand-over basis, for tests). It
    warns when the hand-over basis holds fewer than MIN_HANDOVER states, and
    when the MPO of H has dropped a Wilson bond inside the hand-over block
    (lost_wilson_bonds, README section 9). symmetric goes to handover_shell,
    a hand-over basis closed under the flip of all spins: "auto" (the
    default) takes it for every head and every field: a head with a moment
    (2Sz != 0) has a left basis that is not closed (README section 5),
    and so has a truncated head with 2Sz = 0, which is not an eigenstate
    of R = exp(-i pi S^y_tot), so that two starts of one sector give R|GS>
    and |GS>, whose plain bases hand over the up and the down spectrum
    (audit_2026_12_13, measured 4.3e-2 of the peak apart on a cluster
    head); on a head closed under R to JOIN_TOL the joined basis adds
    nothing. At B != 0 it keeps both members of a multiplet the field
    splits less than the tail resolves, which the basis of the lower
    member alone loses (61% off the exact route at B = 1e-9 on three
    spins, audit_2026_12_13).
    True asks for it, False is the plain left basis. su2 goes to
    handover_shell: "auto" (the default) and True also join the left
    bases of the other members of the multiplet of a head of S >= 1, as
    the cluster route does (nrgclustermps.multiplet_members), False leaves
    them out; True with symmetric=False raises. flip goes
    to nrgspectral.spectral_poles (None: the average of partner spectra at
    B = 0, kept on with either basis).

    TASK carries the certificates of the cluster route
    (nrgclustermps._phase_b): the change of the curve TASK feeds between
    the last two Krylov checks and the Ritz residuals of its poles in the
    window (head_task_poles with tol = nrgclustermps.TASK_TOL, in
    task["krylov"]; a RuntimeWarning naming nkry when they fail at nkry
    blocks), and the TASK missing weight, the part of X^dag|GS> and X|GS>
    outside the one-site tangent space (a RuntimeWarning naming maxm
    above nrgclustermps.TASK_MISSING_TOL of the sum rule). The poles are
    those of nkry blocks either way: the certificate stops nothing.
    Returns a HeadTailSpectrum.

    adaptive=True (adaptive broadening, docs/adaptive_broadening_plan.md,
    "The TASK side") gives every pole its sensitivity r to the twist: the
    derivatives of the tail chain at its twist (chain_dz, or
    wilson_tail_dz=(deps, dt) with wilson_tail), sliced for the head, the
    block of the hand-over and the tail. The tail carries its slopes from
    the seed of the hand-over shell (handover_shell, dH), and TASK gives
    the slope of each Ritz energy (head_task_poles, derivative=). The
    result then holds sens (r of every joined pole, raw: TASK poles are
    gated at the width they are broadened with, zaverage.task_sensitivity)
    and residual (0 for a tail pole, the Ritz residual for a TASK pole),
    aligned with omega, and window_sens, the |W|-weighted geometric mean of
    r of the tail and of the TASK poles in the window of the join, a
    certificate without a reference (they agree where both routes hold
    the same lines). b (None: nrgclustermps.CHECK_B) is the width the
    certificate of the Krylov stop reads its curve at, so an adaptive
    call passes the b it broadens with, and the certificate reads the
    change of the adaptive curve, with the slopes of the poles of its
    checks, gated at b and b_min (None: nrgspectral.B_MIN), as the curve
    is broadened. A chain without derivatives (a chain given by hand and
    no wilson_tail_dz) warns and every pole takes r = 1."""
    import warnings
    from .ysr import (check_built_hamiltonian, conserves_sz,
                      tunneling_operators)
    from .ysrtk import zaverage
    from .mpsjulialive.twin import session_chain
    fc = session_chain(fc, "The DMRG head of the NRG")
    if fc.itensor_version not in ("python", 3):
        raise NotImplementedError("head_tail_poles: itensor_version=\"python\""
                                  " or 3, got %r" % (fc.itensor_version,))
    if getattr(fc, "Delta_sc", 0.0) != 0.0:
        raise ValueError("head_tail_poles: a normal metal only (Delta = 0)")
    # the sector, the flip average and the tail come from the record
    check_built_hamiltonian(fc, "the NRG tail of a DMRG head "
                            "(head_tail_poles)")
    if getattr(fc, "DM", None) is not None or not conserves_sz(fc):
        raise ValueError("the NRG tail of a DMRG head does not take a "
                         "Dzyaloshinskii-Moriya coupling or a transverse "
                         "anisotropy; use submode=\"TASK\", or head=\"exact\" "
                         "for a DM vector along z")
    if symmetric not in (True, False, "auto"):
        raise ValueError("symmetric must be True, False or \"auto\", got %r"
                         % (symmetric,))
    if join not in JOINS:
        raise ValueError("join must be one of %s, got %r" % (JOINS, join))
    _check_su2(su2, symmetric)
    if wilson_tail_dz is not None and not (adaptive and wilson_tail is not None):
        raise ValueError("wilson_tail_dz are the derivatives of wilson_tail "
                         "for adaptive=True; give both")
    tunneling_operators(fc, U=U, q=q, site=_layout(fc)[0]) # U, q before any solve
    # k0 and the tail from fc, before the solve, so that a refused hand-over
    # does not pay for a DMRG solve (the solved copy keeps fc's Wilson chain)
    eps_h, t_h = wilson_parameters(fc)
    nh = len(eps_h)
    if k0 is None:
        k0 = nh - 1 - int(m)
    if not 0 <= k0 < nh - 1:
        raise ValueError("k0 = %r: the hand-over needs a Wilson site of the "
                         "head before its last one (0..%d)" % (k0, nh - 2))
    if wilson_tail is None:
        eps, t = tail_chain(fc, n_tail)
    else:
        eps, t = (np.asarray(x, dtype=float) for x in wilson_tail)
    _check_prefix(eps, t, eps_h, t_h)
    dz = None
    if adaptive: # one derivative of the whole tail chain, sliced below
        if wilson_tail is None:
            dz = chain_dz(fc, len(eps))
        elif wilson_tail_dz is not None:
            dz = tuple(np.asarray(x, dtype=float).ravel()
                       for x in wilson_tail_dz)
            if dz[0].shape != eps.shape or dz[1].shape != t.shape:
                raise ValueError("wilson_tail_dz needs one deps per site and "
                                 "one dt per bond of wilson_tail")
        if dz is None:
            warnings.warn("head_tail_poles: adaptive=True on a chain given "
                          "by hand without wilson_tail_dz, so the chain has "
                          "no derivatives and every pole takes r = 1",
                          RuntimeWarning, stacklevel=2)
    wp = getattr(fc, "wilson_params", None) or {}
    Lambda = wp.get("Lambda", abs(t[0]/t[2]) if len(t) > 2 else 4.0)
    if solved:
        if Nf is not None or Sz is not None:
            raise ValueError("head_tail_poles: with solved=True the state of "
                             "fc is used as it is, so Nf and Sz are not read; "
                             "set the sector of fc instead")
        c, e0 = fc, float(np.real(fc.gs_energy()))
    else:
        c, e0 = head_state(fc, Nf=Nf, Sz=Sz)
    if symmetric == "auto": # the joined basis, at any field (handover_shell)
        symmetric = True
    dblock = dhead = None
    if dz is not None:
        wil = _layout(c)[1]
        dblock = chain_derivative(c, wil[:k0 + 1], dz[0][:k0 + 1], dz[1][:k0])
        dhead = chain_derivative(c, wil, dz[0][:nh], dz[1][:nh - 1])
    sh, ex = handover_shell(c, k0, U=U, Lambda=Lambda, pad_bonds=pad_bonds,
                            symmetric=symmetric, q=q, su2=su2, dH=dblock)
    omega_k0 = sh.omega
    lost = [k for k in lost_wilson_bonds(c) if k < k0]
    if lost:
        warnings.warn("head_tail_poles: the MPO of H on this backend has dropped "
                      "channels of the Wilson bond %d (|t| = %.3g), inside the "
                      "block that hands over at the Wilson site %d, so that block "
                      "is not the one of the tail (lost_wilson_bonds; a "
                      "hopping below 1e-12 of the largest coefficient of H is "
                      "not in H); hand over at k0 <= %d"
                      % (lost[0], abs(t_h[lost[0]]), k0, lost[0]),
                      RuntimeWarning, stacklevel=2)
    if sh.info["chi"] < MIN_HANDOVER:
        warnings.warn("head_tail_poles: the hand-over basis at the Wilson site "
                      "%d holds %d states, below the about %d the tail needs "
                      "(measured on one spin at rho J = 0.2: 35%% low with 16 "
                      "states, 3%% with 64); raise fc.maxm or m"
                      % (k0, sh.info["chi"], MIN_HANDOVER), RuntimeWarning,
                      stacklevel=2)
    if w_join is None:
        w_join = omega_k0
    if window is None:
        window = Lambda
    w_task = w_join/window if join == "fade" else w_join
    if task and T > 0.1*w_task:
        warnings.warn("head_tail_poles: T = %.3g is not far below %.3g, where "
                      "the T = 0 TASK spectrum of the head enters (w_join = "
                      "%.3g, join=%r)" % (T, w_task, w_join, join),
                      RuntimeWarning, stacklevel=2)
    slopes = {}
    if adaptive:
        slopes["adaptive"] = True
        if dz is not None:
            slopes["dz"] = (dz[0][k0 + 1:], dz[1][k0:])
    r = nrgspectral.spectral_poles(
        sh, eps[k0+1:], t[k0:], keep=keep, T=T, flip=flip,
        stop_tol=stop_tol if T == 0.0 else None, stop_extra=stop_extra,
        stop_omega=T/100.0 if T > 0.0 else None, **slopes)
    nrgspectral._warn_cut(r.cut_ratio, keep, "head_tail_poles")
    Xs = tunneling_operators(c, U=U, q=q, site=len(c.impurity))
    sum_rule = 0.0
    for X in Xs:
        Xd = X.get_dagger()
        sum_rule += float(np.real(c.vev(X*Xd + Xd*X)))
    f = join_share(r.omega, w_join, window, join if task else "cut")
    sel = f > 0.0
    om, wt = [r.omega[sel]], [r.weight[sel]*f[sel]]
    sn, rs = [], []
    if adaptive: # each pole keeps its width under its share
        sn.append(np.asarray(r.sens, dtype=float)[sel])
        rs.append(np.zeros(int(np.sum(sel))))
    p = None
    if task:
        from . import nrgclustermps as ncm
        p = head_task_poles(c, U=U, nkry=nkry, q=q, tol=ncm.TASK_TOL,
                            w_join=w_join, window=window, join=join, T=T,
                            derivative=dhead, b=b if adaptive else None,
                            b_min=b_min if adaptive else None,
                            omega0=((T/4.0 if T > 0.0 else r.omega_n[-1])
                                    if adaptive else None))
        _warn_task(p, nkry, c.maxm)
        g = 1.0 - join_share(p["omega"], w_join, window, join)
        selp = g > 0.0
        om.append(p["omega"][selp])
        wt.append(p["weight"][selp]*g[selp])
        if adaptive:
            p["sens"] = (zaverage.pole_sensitivity(p["omega"], p["slope"])[0]
                         if "slope" in p else np.ones(len(p["omega"])))
            sn.append(p["sens"][selp])
            rs.append(np.asarray(p["residual"], dtype=float)[selp])
    lo, hi = w_join/window, w_join*window
    ov = {}
    for name, (o, w) in (("tail", (r.omega, r.weight)),
                         ("task", (None, None) if p is None
                          else (p["omega"], p["weight"]))):
        if o is None:
            continue
        a = np.abs(o)
        for sgn, side in ((1, "positive"), (-1, "negative")):
            s = (sgn*o > 0) & (a >= lo) & (a <= hi)
            ov[(name, side)] = float(np.sum(w[s]))
        ov[(name, "below")] = float(np.sum(w[a < w_join]))
        ov[(name, "above")] = float(np.sum(w[a >= w_join]))
    extra = {}
    if adaptive:
        extra = dict(sens=np.concatenate(sn), residual=np.concatenate(rs),
                     task_edge=None if p is None else p.get("edge"),
                     slopes=getattr(r, "slopes", None),
                     window_sens=window_sensitivity(
                         r.omega, r.weight, r.sens, lo, hi,
                         None if p is None else (p["omega"], p["weight"],
                                                 p["sens"])))
    return HeadTailSpectrum(omega=np.concatenate(om), weight=np.concatenate(wt),
                            tail=r, task=p, w_join=w_join, omega_k0=omega_k0,
                            k0=k0, chi=sh.info["chi"], E0=e0,
                            sum_rule=sum_rule,
                            missing_weight=r.sum_rule - r.total,
                            overlap=ov, window=(lo, hi), chain=c, T=T,
                            omega_N=r.omega_n[-1], join=join,
                            su2=sh.info.get("su2"), **extra)


def window_sensitivity(om_tail, wt_tail, r_tail, lo, hi, task=None):
    """The certificate of the join of adaptive broadening: the
    |W|-weighted geometric mean of r of the tail poles and of the TASK
    poles (task = (omega, weight, r), None without TASK) with lo <= |w| <=
    hi, the window where both routes hold the same lines, as a dict
    {"tail": r, "task": r} (None for a side with no weight there). r is
    clipped to [R_MIN, R_MAX] first, as the widths are. No bound reads it:
    the two agree when the slopes of TASK are those of the tail."""
    def mean(o, w, r):
        o, w = np.abs(np.asarray(o, dtype=float)), np.abs(np.asarray(w,
                                                                    float))
        r = np.clip(np.asarray(r, dtype=float), nrgspectral.R_MIN,
                    nrgspectral.R_MAX)
        sel = (o >= lo) & (o <= hi) & (w > 0.0) & np.isfinite(r)
        if not np.any(sel):
            return None
        return float(np.exp(np.sum(w[sel]*np.log(r[sel]))/np.sum(w[sel])))
    return dict(tail=mean(om_tail, wt_tail, r_tail),
                task=None if task is None else mean(*task))


def _warn_task(p, nkry, maxm):
    """The warnings of head_tail_poles on its TASK poles p (the dict of
    head_task_poles with a certificate), with the bounds of the cluster
    route (nrgclustermps._phase_b): the missing weight relative to the sum
    rule above TASK_MISSING_TOL, which names maxm (it does not depend on
    nkry), and a curve that has not stopped changing at nkry blocks, which
    names nkry. A certificate that is NaN fails."""
    import warnings
    from . import nrgclustermps as ncm
    sr = p["sum_rule"]
    share = abs(p["missing_weight"])/sr if sr > 0.0 else np.inf
    p["missing_share"] = float(share)
    if ncm._over(share, ncm.TASK_MISSING_TOL):
        warnings.warn("head_tail_poles: TASK on the head misses %.3g of the "
                      "sum rule (task[\"missing_share\"], provisional bound "
                      "%g): that is the part of X^dag|GS> and X|GS> outside "
                      "the one-site tangent space of the head, which a "
                      "larger Krylov space does not change; raise maxm "
                      "(maxm=%r)" % (share, ncm.TASK_MISSING_TOL, maxm),
                      RuntimeWarning, stacklevel=3)
    x = p["krylov"]
    # the warning reads the change of the curve only: the residual gate of
    # the cluster route (TASK_RESIDUAL, tuned on cluster heads) fails on a
    # converged spin head (a residual of 1.97 at nkry 90 and 180 on one spin
    # at rho J = 0.2, whose window weights moved by 0.4% from 90 to 180,
    # audit_2026_12_13), so the residual stays in the certificate only
    held = x["held"] if x is not None else None
    held = list(held) if isinstance(held, (list, tuple)) else [held]
    if x is not None and x["converged"] is False and "change" in held:
        warnings.warn("head_tail_poles: the Krylov space of TASK does not "
                      "pass its certificate at %d blocks (nkry = %d): the "
                      "curve TASK feeds %s (bound %g, at two checks in a "
                      "row); raise nkry (nkry=%r)"
                      % (x["blocks"][0], int(nkry),
                         ncm._change_text(x["change"]), x["tol"], nkry),
                      RuntimeWarning, stacklevel=3)


def stm_spectrum(es, ns=1, n_head=12, site=None, Js=0.5, JK=0.2, Lambda=4.0,
                 D=1.0, B=0.0, mesh="mean", nz=4, b=0.6, omega0=None, U=0.0,
                 m=4, keep=800, T=0.0, nkry=90, maxm=160, nsweeps=30,
                 cutoff=1e-12, itensor_version=3, continuum_norm=True,
                 task=True, tip_fermi=True, **kwargs):
    """A(w) at the energies es with a DMRG head and an NRG tail, z-averaged
    over nz meshes (z = k/nz): for each mesh, ysr.spin_chain_on_metal(ns,
    n_head, site, Js, JK, Lambda, D, B, z, mesh) solved by DMRG
    (itensor_version, maxm, nsweeps, cutoff), its head_tail_poles (m,
    keep, T, U, nkry, task and the extra keywords), the poles broadened by
    nrgspectral.curve with b and omega0 (at T = 0 the default is the
    scale of the last shell of the tail; at T > 0 with tip_fermi the
    result is dI/dV with the Fermi function of the tip), and the meshes
    averaged. With continuum_norm the result is multiplied by
    ysr.lambda_factor(Lambda) on mesh="mean" (1 on "zp"), as in
    nrgspectral.stm_spectrum. Returns (es, A, info): info["A_z"],
    info["results"] (the HeadTailSpectrum of every mesh, without its
    chain), info["z"], info["dos_factor"] and info["reached"] (whether the
    chain reaches T, as in nrgspectral.impurity_didv). adaptive=True in the extra
    keywords broadens every pole with its own width, as get_stm_spectrum
    does (head_tail_poles with this b and b_min, the gate of the TASK
    poles; b_min in the extra keywords, default nrgspectral.B_MIN)."""
    from .ysr import spin_chain_on_metal, lambda_factor
    from .ysrtk.zaverage import twists
    es = np.asarray(es, dtype=float)
    norm = lambda_factor(Lambda) if (continuum_norm and mesh == "mean") else 1.0
    A = np.zeros(len(es))
    info = dict(z=twists(nz), A_z=[], results=[], dos_factor=norm)
    b_min = kwargs.get("b_min")
    if b_min is None:
        b_min = nrgspectral.B_MIN
    for z in info["z"]:
        fc = spin_chain_on_metal(ns, n_head, site=site, Js=Js, JK=JK,
                                 Lambda=Lambda, D=D, B=B, z=z, mesh=mesh,
                                 itensor_version=itensor_version)
        fc.maxm, fc.nsweeps, fc.cutoff = maxm, nsweeps, cutoff
        if kwargs.get("adaptive"):
            kwargs.setdefault("b", b)
            kwargs["b_min"] = b_min
        r = head_tail_poles(fc, m=m, keep=keep, T=T, U=U, nkry=nkry,
                            task=task, **kwargs)
        r.chain = None
        info["results"].append(r)
    info["reached"] = nrgspectral._chain_reaches(
        info["results"], T, "stm_spectrum", name="n_tail")
    floor = nrgspectral.FLOOR*max(r.omega_N for r in info["results"])
    for r in info["results"]:
        sens = None
        if kwargs.get("adaptive"):
            from .ysrtk import zaverage
            w0 = nrgspectral._curve_omega0(r.omega, T, r.omega_N, omega0,
                                           tip_fermi)
            sens = zaverage.task_sensitivity(r.omega, r.sens, r.residual, b,
                                             w0, b_min=b_min,
                                             edge=getattr(r, "task_edge",
                                                          None))
        Az = nrgspectral.curve(es, r.omega, r.weight, T=T, omega_N=r.omega_N,
                               b=b, omega0=omega0, tip_fermi=tip_fermi,
                               floor=floor, sens=sens, b_min=b_min)*norm
        A = A + Az
        info["A_z"].append(Az)
    return es, A/nz, info


def twin_chain(fc, z):
    """A chain with the model of fc on the mesh of twist z: a
    ysr.spin_chain_on_metal with fc's spins, Js, J_chain, B_imp, tip_spin,
    Wilson length and mesh (fc.wilson_params), and fc's backend, maxm,
    nsweeps, cutoff and noise. A spin-1/2 kondo_chain becomes the
    spin_chain_on_metal of one spin, the same Hamiltonian, a kondo_chain of
    a higher spin the kondo_chain with fc's S, Dz, Upen and JH, and an
    anderson_spin_chain the anderson_spin_chain with fc's ed, U and tD."""
    from .ysr import (spin_chain_on_metal, anderson_spin_chain, kondo_chain,
                      check_built_hamiltonian, spins_are_sites)
    check_built_hamiltonian(fc, "submode=\"NRG\" on twisted meshes "
                            "(twin_chain)")
    if (getattr(fc, "DM", None) is not None or spins_are_sites(fc)
            or getattr(fc, "Delta_sc", 0.0) != 0.0):
        raise ValueError("twin_chain has no Dzyaloshinskii-Moriya coupling, no "
                         "gap and no spins above 1/2 on a "
                         "ysr.spin_chain_on_metal; use head=\"exact\"")
    ns, wil = _layout(fc)
    wp = getattr(fc, "wilson_params", None)
    if wp is None:
        raise ValueError("the chain was built with wilson= by hand, so its "
                         "twists cannot be rebuilt; use nz=1")
    common = dict(Js=getattr(fc, "Js", 0.0), Lambda=wp["Lambda"], D=wp["D"],
                  B=getattr(fc, "B_imp", 0.0), z=z, mesh=wp["mesh"],
                  itensor_version=fc.itensor_version)
    if getattr(fc, "anderson", None):
        c = anderson_spin_chain(ns, len(wil), site=fc.contacts[0],
                                ed=fc.ed[0], U=fc.U_d[0], tD=fc.tD[0],
                                Upen=fc.Upen, **common)
    elif ns > 1 and not hasattr(fc, "tip_spin"): # one spin S on 2S sites
        del common["Js"]
        c = kondo_chain(len(wil), J=fc.J_chain, S=fc.spin, Dz=fc.Dz,
                        E=getattr(fc, "E_aniso", 0.0), Upen=fc.Upen,
                        JH=fc.JH, **common)
    else:
        c = spin_chain_on_metal(ns, len(wil),
                                site=getattr(fc, "tip_spin", ns - 1),
                                JK=fc.J_chain, Upen=getattr(fc, "Upen", None),
                                **common)
    for key in ("maxm", "nsweeps", "cutoff", "noise"):
        if hasattr(fc, key):
            setattr(c, key, getattr(fc, key))
    return c


def get_stm_spectrum(fc, es, U=0.0, head="dmrg", nz=1, b=None, omega0=None,
                     T=0.0, keep=800, m=4, k0=None, n_tail=None, nkry=90,
                     stop_tol=1e-4, stop_extra=6, tip_fermi=True,
                     return_poles=False, symmetric="auto", join="fade",
                     q=0.0, su2="auto", adaptive="auto", b_min=None,
                     imp=None):
    """ysr.get_stm_spectrum(fc, es, submode="NRG"): A(w) at the energies es,
    in the units of the TASK route (the chain's own normalization;
    multiply by fc.dos_factor for the continuum, for the composite vertex
    of a Kondo spin: the spectral function of an Anderson level needs no
    factor), averaged over nz twists
    of the mesh, z = fc's twist + k/nz (twin_chain builds the others from
    the parameters fc stores, with fc's solver settings).

    head="dmrg" (the default) is head_tail_poles(fc, m, k0, n_tail, keep,
    T, U, nkry, stop_tol, stop_extra, symmetric, join, su2) for every
    twist: the
    DMRG head (fc's own maxm, nsweeps and cutoff), the NRG tail and the
    TASK poles of the
    head above the scale of the hand-over. head="exact" skips DMRG: the
    spins and the first Wilson site are the exact start shell
    (nrgspectral.spin_cluster_shell with fc's Js, J_chain, B_imp and
    tip_spin) and the NRG runs on the Wilson chain continued to n_tail
    sites (tail_chain, default max_sites(Lambda)), with the same stop
    rule. The other chains of ysr on a normal metal have an exact head
    too, built by ysrtk.metalnrg: a spin S >= 1 with its anisotropy
    (kondo_chain), an Anderson level in a chain of spins, a metal given by
    hand (wilson=, which runs once, nz = 1, on its own sites), and two
    Wilson chains, one per spin or level on the metal, or the two
    channels of one metal under two spins (shared=). With two chains
    the mesh is that of the interleaved NRG, each chain ends at 1e-12 D
    (n_tail sites each), keep has to be larger (ysr.get_stm_spectrum
    defaults to metalnrg.KEEP there), and the first mesh runs
    again at keep/2 and warns when the curve moves; imp is then the site
    of the spin or level under the tip (default fc.tip_spin).
    The poles are broadened by
    nrgspectral.curve with b (default 0.8 for one mesh at Lambda = 4, 0.4
    for nz of 4 or more, 0.6 in between) and omega0 (default: the last
    shell's scale at T = 0), all meshes read with one floor. At T > 0
    with tip_fermi (the default) the result is dI/dV with the Fermi
    function of a normal tip at T (nrgspectral.thermal_didv), else A(w).
    With return_poles the result also holds the list of the
    HeadTailSpectrum or NRGSpectrum of every twist, as (es, A, results).

    Three keywords of the DMRG head go to head_tail_poles, which has the
    details; head="exact" refuses them:
    symmetric: the hand-over basis closed under the flip of all spins,
        "auto" (default) for every head and every field, True asks for
        it, False takes the plain left basis of the head.
    su2: "auto" (default) and True also join the left bases of the other
        members of the multiplet of a head of S >= 1; False leaves them
        out, and True with symmetric=False raises.
    join: how the TASK poles of the head (above the scale of the
        hand-over) and the NRG tail (below it) are joined, "fade"
        (default, a cosine in log|w| from w_join/Lambda to w_join*Lambda,
        w_join the scale of the hand-over) or "cut" (a step at w_join).

    adaptive=True broadens every pole with its own width, adaptive
    broadening (nrgspectral.adaptive_widths, b_min default
    nrgspectral.B_MIN): b stays the width of a pole that follows the mesh.
    adaptive="auto", the default as in nrgspectral.stm_spectrum, takes it
    on head="exact" for nz >= 2, and the fixed kernel for one twist, the
    default nz = 1 (nrgspectral.adaptive_route); an odd nz has no comb
    and warns. On head="dmrg" "auto" takes the fixed kernel, as
    nrgclustermps.cluster_didv does: the gate of the TASK poles and the
    edge rule rest on one chain and one head, and the default there waits
    for a measurement at production sizes (docs/adaptive_broadening_plan.md);
    adaptive=True asks for it.
    The slopes are carried through the shells from the derivatives of the
    tail chain at every twist (wilsonchain.wilson_chain_dz): on
    head="exact" with the energy of the Wilson site of the start shell as
    its seed, on head="dmrg" with the block of the hand-over as its seed,
    and TASK gives the slope of every Ritz energy (head_tail_poles,
    adaptive=True). A TASK pole takes its own width only when its Ritz
    residual is below zaverage.GATE_WIDTHS of its widths (the gate of
    zaverage.task_sensitivity), and keeps b otherwise. The Krylov certificate of TASK reads the change of
    the adaptive curve at this b and b_min. The certificates of
    nrgspectral._adaptive_checks warn."""
    from .ysrtk.zaverage import twists
    if head not in ("dmrg", "exact"):
        raise ValueError("head must be \"dmrg\" or \"exact\", got %r"
                         % (head,))
    if b_min is None:
        b_min = nrgspectral.B_MIN
    if adaptive == "auto" and head == "dmrg":
        adaptive = False # not measured at production sizes, see above
    # one normal lead and one superconducting one: the exact head only
    leads = [abs(x) for x in getattr(fc, "lead_Delta", ())]
    hybrid = bool(leads) and min(leads) == 0.0 and max(leads) > 0.0
    if adaptive == "auto" and len(set(np.ravel(getattr(
            fc, "lead_Lambda", 0.0)))) > 1:
        adaptive = False # x = z ln(Lambda) is not one variable there
    adaptive = nrgspectral.adaptive_route(adaptive, nz, {},
                                          "get_stm_spectrum")
    if getattr(fc, "Delta_sc", 0.0) != 0.0 and not (
            hybrid and head == "exact"):
        raise ValueError("submode=\"NRG\": a normal metal only (Delta = 0)")
    if q != 0.0 and not getattr(fc, "anderson", None):
        raise ValueError("q= is the direct tunneling of a tip on an Anderson "
                         "level; on a Kondo spin the direct path is U=")
    if head == "exact": # the keywords of the DMRG head are not read there
        given = dict(m=m, k0=k0, nkry=nkry, symmetric=symmetric, join=join,
                     su2=su2)
        import inspect
        sig = inspect.signature(get_stm_spectrum).parameters
        defaults = {k: sig[k].default for k in given}
        bad = sorted(k for k in given if given[k] != defaults[k])
        if bad:
            raise ValueError("head=\"exact\" has no DMRG head, so %s %s not "
                             "read; leave %s out or use head=\"dmrg\""
                             % (", ".join(bad), "is" if len(bad) == 1
                                else "are", "it" if len(bad) == 1
                                else "them"))
    # the exact head and the tail of a DMRG head read the record
    from .ysr import check_built_hamiltonian
    check_built_hamiltonian(fc, "submode=\"NRG\" with head=%r" % head)
    if b is None:
        b = 0.8 if nz == 1 else (0.6 if nz < 4 else 0.4)
    from .ysrtk import metalnrg
    es = np.asarray(es, dtype=float)
    metal = None # the exact start shell of any other chain of ysr
    if head == "exact" and metalnrg.needed(fc):
        if U != 0.0 and getattr(fc, "anderson", None):
            raise ValueError("U is the potential scattering of the exchange "
                             "vertex of a Kondo spin; a tip on an Anderson "
                             "level takes q=")
        metal = metalnrg.Metal(fc)
        tip = metalnrg.tip_contact(fc, metal, imp)
        if metal.K > 1 and (stop_tol, stop_extra) != tuple(
                sig[k].default for k in ("stop_tol", "stop_extra")):
            raise ValueError("stop_tol and stop_extra stop the chain of one "
                             "metal at its fixed point; %d chains run to "
                             "their end, which n_tail sets" % metal.K)
        if metal.hand is not None:
            if nz != 1 or n_tail is not None:
                raise ValueError("a metal given by hand (wilson=) has no mesh "
                                 "to twist or to continue, so the NRG runs "
                                 "once on its own sites; leave nz=1 and "
                                 "n_tail=None")
            if adaptive:
                raise ValueError("adaptive=True needs the mesh of the metal, "
                                 "which a chain given by hand (wilson=) does "
                                 "not have")
            n_sites = None
        else:
            n_sites = metal.default_sites(n_tail)
            if len({L for _, L, _ in metal.bands}) > 1 and adaptive:
                raise ValueError("adaptive broadening takes one Lambda for "
                                 "all leads; pass adaptive=False")
    elif imp is not None:
        raise ValueError("submode=\"NRG\" puts the tip on fc.tip_spin, so imp "
                         "must be None on a chain with one Wilson chain")
    else:
        ns, wil = _layout(fc)
    z0 = (getattr(fc, "wilson_params", None) or {}).get("z", 0.0)
    results, scales, cuts = [], [], []
    for k, dz in enumerate(twists(nz)):
        if metal is not None:
            z = 0.0 if metal.hand is not None else (metal.z + dz) % 1.0
            run = dict(n=n_sites, tip=tip, U=U, q=q, T=T, stop_tol=stop_tol,
                       stop_extra=stop_extra, adaptive=adaptive)
            r = metalnrg.exact_poles(metal, z, keep=keep, **run)
            scales.append(r.omega_n[-1])
            cuts.append(r.cut_ratio)
            results.append(r)
            continue
        c = fc if k == 0 else twin_chain(fc, (z0 + dz) % 1.0)
        if head == "exact":
            eps, t = tail_chain(c, n_tail)
            wp = c.wilson_params
            om_start = np.sqrt(wp["Lambda"])*abs(t[0]) if len(t) else wp["D"]
            start = nrgspectral.spin_cluster_shell(
                ns=ns, site=getattr(c, "tip_spin", ns - 1),
                Js=getattr(c, "Js", 0.0), JK=c.J_chain,
                B=getattr(c, "B_imp", 0.0), U=U, eps0=eps[0], omega=om_start)
            extra = {}
            if adaptive: # the derivatives of the tail chain of tail_chain
                from . import wilsonchain
                de, dt = wilsonchain.wilson_chain_dz(
                    len(eps), Lambda=wp["Lambda"], band=(-wp["D"], wp["D"]),
                    z=wp["z"], mesh=wp["mesh"])
                extra = dict(adaptive=True, dz=(de[1:], dt), seed=[de[0]])
            r = nrgspectral.spectral_poles(
                start, eps[1:], t, keep=keep, T=T,
                stop_tol=stop_tol if T == 0.0 else None, stop_extra=stop_extra,
                stop_omega=T/100.0 if T > 0.0 else None, **extra)
            scales.append(r.omega_n[-1])
            cuts.append(r.cut_ratio)
        else:
            extra = dict(adaptive=True, b=b, b_min=b_min) if adaptive else {}
            r = head_tail_poles(c, m=m, k0=k0, n_tail=n_tail, keep=keep, T=T,
                                U=U, nkry=nkry, stop_tol=stop_tol,
                                stop_extra=stop_extra, symmetric=symmetric,
                                join=join, q=q, su2=su2, **extra)
            scales.append(r.omega_N)
        results.append(r)
    nrgspectral._warn_cut(nrgspectral._worst_cut(cuts), keep,
                          "get_stm_spectrum")
    reached = nrgspectral._chain_reaches(results, T, "get_stm_spectrum",
                                         name="n_tail")
    floor = nrgspectral.FLOOR*max(scales)
    A = np.zeros(len(es))
    sens = [None]*len(results)
    if adaptive: # the TASK poles of a DMRG head through their gate
        from .ysrtk import zaverage
        for k, (r, wN) in enumerate(zip(results, scales)):
            sens[k] = r.sens
            if head != "exact":
                w0 = nrgspectral._curve_omega0(r.omega, T, wN, omega0,
                                               tip_fermi)
                sens[k] = zaverage.task_sensitivity(r.omega, r.sens,
                                                    r.residual, b, w0,
                                                    b_min=b_min,
                                                    edge=getattr(
                                                        r, "task_edge", None))
    def curve_of(r, wN, sn):
        return nrgspectral.curve(es, r.omega, r.weight, T=T, omega_N=wN, b=b,
                                 omega0=omega0, tip_fermi=tip_fermi,
                                 floor=floor, sens=sn, b_min=b_min)
    for k, (r, wN, sn) in enumerate(zip(results, scales, sens)):
        Ak = curve_of(r, wN, sn)
        A = A + Ak
        if k == 0 and metal is not None and metal.K > 1 and keep is not None:
            metalnrg.keep_check(es, Ak, r, metal, keep, lambda x: curve_of(
                x, wN, x.sens if adaptive else None),
                "get_stm_spectrum", **run)
    A = A/len(results)
    if adaptive:
        poles = [dict(A=(r.omega, r.weight, sn, wN))
                 for r, wN, sn in zip(results, scales, sens)]
        nrgspectral._adaptive_checks(es, poles, dict(A=A), T, b, omega0,
                                     floor, b_min, tip_fermi, 1.0, results,
                                     "get_stm_spectrum", reached=reached)
    if return_poles:
        return es, A, results
    return es, A


def _session_arrays(c, ops):
    """The ground state, H and the MPO of every MultiOperator of ops as
    site arrays, on "python" and on 3, as taskdmrg exports them, the state
    in a real gauge when it is real up to a phase (_task_state)."""
    from . import taskdmrg
    from .pyitensor import task
    taskdmrg.ground_state(c)
    s = c._session
    if c.itensor_version == "python":
        from .pyitensor.chain import _mps_arrays_lpr
        Ms = _mps_arrays_lpr(s.wf0)
        Ws = task.mpo_arrays(s.H)
        Wo = [task.mpo_arrays(s._mpo(op.to_terms())) for op in ops]
    else:
        Ms = s.mps_site_arrays(s.gs_wavefunction())
        Ws = s.mpo_site_arrays(s.hamiltonian_mpo())
        Wo = [s.mpo_site_arrays(s.build_operator(op.to_terms()))
              for op in ops]
    return _task_state(c, Ms, Ws), Ws, Wo


TASK_REAL_DROP = 1e-12 # TASK takes the real gauge of a complex state only
# when it drops at most this weight (taskdmrg.REAL_GAUGE_DROP squared)


def _task_state(c, Ms, Ws):
    """The site arrays Ms of the state of c as TASK takes them: unchanged
    when they are real (v3, to the bit), else, for a real H (Ws), their
    real gauge (task.mixed_gauge, then real_export) when it drops at most
    TASK_REAL_DROP of the weight, or when real_export takes it by its own
    REAL_TOL branch (a residual of at most 1e-4, a drop of about its
    square, an energy shift of about 5e-9), so that the Krylov run is in
    float64. The bound is that of taskdmrg.real_gauge_state, not the
    truncation weight Export accepts: the e0 guard of TASK compares the
    energy of this state with the head energy at 1e-7, and the real part
    of a truncated head moves the energy by about its dropped weight times
    the bandwidth (2.4e-7 for 2.75e-7 dropped, real_export). The dense
    sector solve of "python" returns its state in
    a complex gauge (max|Im| 0.82 on a trimer head), and TASK on it ran in
    complex128, 2.68 times slower at nkry 40 for a curve within 3.1e-7 of
    its peak. When real_export refuses (a state that is not real up to a
    phase, for instance the ground state of a complex H), the complex
    arrays are kept as they are, as before: TASK is correct on a complex
    state, only slower."""
    from .pyitensor import task, backend
    host = [np.asarray(backend.to_host(M)) for M in Ms]
    if all(not np.iscomplexobj(M) or not np.any(M.imag) for M in host):
        return Ms
    if task.real_mpo([np.asarray(backend.to_host(W)) for W in Ws]) is None:
        return Ms # a complex H: its ground state is not real
    As, _, Cs = task.mixed_gauge(host)
    As = [np.asarray(backend.to_host(A)) for A in As]
    Cs = [np.asarray(backend.to_host(C)) for C in Cs]
    try:
        As, _, dropped = real_export(As, Cs, allowed=TASK_REAL_DROP)
    except RuntimeError:
        return Ms
    return As


def _task_dict(Hq, C, nx, sums, e0, residual, blocks):
    """The dict of task_poles from the projected matrix Hq of a Krylov
    basis of n vectors, the (n, 2 nx) overlaps C[i, k] = <q_i|b_k> of the
    starts b_k (the nx electron starts P X^dag|GS> first, then the nx hole
    starts P X|GS>), the sum rules, the energy e0 of the state, and
    residual(V), the residual norm of every Ritz vector, the columns of
    the eigenvectors V of Hq."""
    ws, V = np.linalg.eigh(Hq)
    Vh = V.conj().T
    res = np.asarray(residual(V), dtype=float)
    om, wt = [], []
    for k in range(C.shape[1]):
        amp = Vh @ C[:, k]
        sign = 1.0 if k < nx else -1.0  # electron at +w, hole at -w
        om.append(sign*ws)
        wt.append(np.abs(amp)**2)
    columns = [(np.concatenate([om[k], om[k + nx]]),
                np.concatenate([wt[k], wt[k + nx]])) for k in range(nx)]
    om, wt = np.concatenate(om), np.concatenate(wt)
    return dict(omega=om, weight=wt, columns=columns, sum_rule=list(sums),
                missing_weight=sum(sums) - float(np.sum(wt)),
                dimension=int(Hq.shape[0]), e0=float(e0),
                residual=np.tile(res, C.shape[1]), blocks=int(blocks))


def task_poles(c, creators, nkry=90, stop=None, every=5, compress_h=False):
    """TASK poles of the spectra of the creation operators creators
    (MultiOperators of definite parity) on the head state c (a solved
    chain), from one block Krylov space (pyitensor.task.block_krylov,
    at most nkry blocks) started from P X^dag|GS> and P X|GS> of every
    X^dag of creators, so that all starts share one basis and every
    application of H acts on the whole block. Returns a dict with "omega"
    and "weight" (all operators together, the electron poles at +w, the
    hole poles at -w), "columns" (one (omega, weight) per operator of
    creators, its electron and hole poles together), "sum_rule" (one
    <{X, X^dag}> per operator), "missing_weight" (sum of the sum rules
    minus the weights: the part outside the one-site tangent space and
    the Krylov space), "dimension" (of the Krylov basis), "e0" (the
    energy of the state the tangent space is built on), "blocks" (the
    Krylov blocks after the start block), "residual" (aligned with
    "omega": the norm ||(P(H-E0)P - w)|u>|| of the Ritz vector of every
    pole, the same for the poles of one Ritz vector from every start; 0
    for an eigenvector of P H P, and the Krylov error of a pole that is
    not converged) and "stopped" (True when stop ended the run before
    nkry blocks). Only the column <alpha|O|GS> is computed, not the
    operator between Ritz states that task.projected_spectrum also builds.

    stop (None by default) is a stop the caller defines, with nkry as the
    cap. After every `every` Krylov blocks, at block s, it is called as
    stop(p), p the dict that task_poles returns for nkry = s - 1, with
    "stopped" False: the Krylov bases are nested, so the poles of a
    smaller run are those of the leading block of Hq, and the residual of
    a Ritz vector u of the leading m vectors is ||Hq[m:m', :m] u||, since
    their images lie in the span of the first m' (the end of block s),
    up to the candidates dropped at a breakdown (below 1e-10 of their
    norm). When it returns True the run ends at block s and the dict
    returned is that of nkry = s, one block more than the p it accepted,
    with "stopped" True; every key then describes that space, the residual
    from the remainders of its last block (block_krylov(residual=True)),
    as at the end of a run that is not stopped. A stop that never returns
    True gives the run without a stop, to the bit.

    compress_h=True compresses the MPO arrays of H to their exact rank
    (task.compress_mpo, singular values below 1e-13 of their bond dropped)
    before the tangent space is built: svdMPO leaves channels that carry
    nothing on a cluster head (bonds 19 and 7 where 16 and 6 are exact),
    and each costs work in every application of H. It is off by default,
    since the head of a deep spin chain holds Wilson hoppings that such a
    cut, relative to the largest channel of a bond, could drop.

    task_poles is task_poles_from_inputs(task_inputs(c, creators,
    compress_h), nkry, stop, every): the export of the arrays from the
    chain, then the Krylov run on them, which needs no chain and runs on
    the pyitensor backend that is set."""
    return task_poles_from_inputs(task_inputs(c, creators,
                                              compress_h=compress_h),
                                  nkry=nkry, stop=stop, every=every)


def task_inputs(c, creators, compress_h=False, derivative=None):
    """What task_poles reads from the chain c (a solved chain) for the
    creation operators creators, as a dict of host NumPy arrays and plain
    values that holds no session and pickles: Ms (the site arrays of the
    state), Ws (those of the MPO of H; with compress_h=True made real when
    they are exactly real and compressed to their exact rank, as
    task_poles describes), Wo (the MPO arrays of the starts, X^dag of
    every creator first, then every X, each compressed by
    task.compress_mpo), sums (<{X, X^dag}> of every creator) and nx (the
    number of creators). task_poles_from_inputs runs TASK on it.

    derivative (None by default), the MultiOperator dH/dx of the chain
    (chain_derivative), adds Wd, its MPO arrays as the backend builds
    them, not compressed (a cut relative to the largest channel of a bond
    could drop the derivative of a deep Wilson hopping); TASK then also
    gives the slope of every pole (adaptive broadening). Without it the
    dict is that of before, key for key."""
    from .pyitensor import task, backend
    Xd = list(creators)
    X = [x.get_dagger() for x in Xd]
    extra = [] if derivative is None else [derivative]
    Ms, Ws, Wo = _session_arrays(c, Xd + X + extra)
    Wd = None
    if derivative is not None:
        Wd = Wo.pop()
    if compress_h:
        # real first, so that the SVDs of a real H run in real arithmetic
        # and its compressed arrays stay real (a complex H costs 3.35x)
        Ws = task.compress_mpo(task.real_if_exact(Ws))
    Wo = [task.compress_mpo(W) for W in Wo]
    sums = []
    for x in Xd:
        xd = x.get_dagger()
        sums.append(float(np.real(c.vev(x*xd + xd*x))))

    def host(arrays):
        return [np.asarray(backend.to_host(a)) for a in arrays]
    out = dict(Ms=host(Ms), Ws=host(Ws), Wo=[host(W) for W in Wo],
               sums=sums, nx=len(Xd))
    if Wd is not None:
        out["Wd"] = host(Wd)
    return out


SINGLE_SHARE = 0.1 # a TASK run with single-precision products (pyitensor.
# backend.set_task_precision("single")) warns when its estimate of what
# they do to the curve it feeds is above this share of the tolerance of its
# Krylov stop: the bound to which the tests hold the curves of JAX and NumPy


def _single_precision_check(Hq, ends, p, scale):
    """What the single-precision products did to the curve of one TASK
    run, as a dict: far_band, the rms entry of the far band of Hq
    (task.far_band_rms, the size of the error matrix of the projected
    matrix), resolution, the width b*lo of the narrowest line of the curve,
    error = far_band/resolution, the share of its height by which a pole
    moved by far_band moves that line, and bound = SINGLE_SHARE times the
    tolerance of the stop. It warns, naming set_task_precision, when error
    is above bound; error is None when it cannot be measured (fewer than
    three Krylov blocks, or no line to read).

    scale is the nrgclustermps._TaskStop of the run, whose curve is read
    at b from lo, the lowest energy of its grid (from its first check, or
    from its grid rule when the run ended before one). Without it b and
    the tolerance are CHECK_B and TASK_TOL, and lo the lowest |w| of a
    pole that carries more than TASK_POLE_SHARE of the weight.

    Measured on a 4-orbital cluster head at maxm 48 (host float32 products
    against float64 ones, one spin, 30 blocks), with a constant C added to
    H, which moves E0 and not the spectrum: error and the change of the
    curve against the double run were 1.8e-6 and 1.4e-6 at C = 0, 1.2e-5
    and 4.6e-6 at -30, 1.2e-4 and 4.0e-5 at -300, 1.2e-3 and 7.7e-4 at
    -3000, so the estimate is 1.2 to 3 times the change, and the bound
    falls between the last two."""
    from . import nrgclustermps as ncm
    from .pyitensor import task
    import warnings
    rms = task.far_band_rms(Hq, ends)
    om = np.abs(np.asarray(p["omega"], dtype=float))
    wt = np.asarray(p["weight"], dtype=float)
    if scale is not None:
        b, tol, lo = scale.b, scale.tol, scale.lo
        if lo is None:
            sel = scale.share(np.asarray(p["omega"], dtype=float)) > 0.0
            top = float(np.max(om[sel])) if np.any(sel) else 0.0
            lo = scale._grid(top)[1]
    else:
        b, tol = ncm.CHECK_B, ncm.TASK_TOL
        heavy = (wt > ncm.TASK_POLE_SHARE*float(np.sum(wt))) & (om > 0.0)
        lo = float(np.min(om[heavy])) if np.any(heavy) else None
    resolution = None if lo is None else float(b*lo)
    error = (None if rms is None or not resolution
             else float(rms/resolution))
    out = dict(precision="single", far_band=rms, resolution=resolution,
               error=error, bound=float(SINGLE_SHARE*tol))
    if error is not None and not error <= out["bound"]:
        warnings.warn(
            "task_poles: the single-precision products of TASK on the "
            "device move the curve by about %.2g of its peak (the error "
            "%.2g of the projected matrix over the width %.2g of its "
            "narrowest line), above %.2g, a tenth of the tolerance of the "
            "Krylov stop; run it in double, pyitensor.backend."
            "set_task_precision(\"double\")"
            % (error, rms, resolution, out["bound"]), RuntimeWarning)
    return out


def task_poles_from_inputs(inputs, nkry=90, stop=None, every=5,
                           precision=None, scale=None):
    """The Krylov run of task_poles on the arrays of task_inputs, on the
    pyitensor backend that is set (backend.set_backend): the inputs are
    moved to it once, here, and only the Krylov-space matrices and the
    overlaps come back. Returns the dict of task_poles; nkry, stop and
    every as there.

    precision ("double" or "single", None for the one of
    pyitensor.backend.set_task_precision, "double" by default) is that of
    the applications of P(H-E0)P on a device (task.TangentSpace); NumPy
    always runs in double. A single run adds "precision" to the dict,
    the check of _single_precision_check, which warns when the single
    products may have moved the curve by more than SINGLE_SHARE of the
    tolerance of the stop; scale is the nrgclustermps._TaskStop whose
    curve it reads, by default stop itself when it is one.

    With the derivative arrays in the inputs (task_inputs, derivative=)
    the dict also holds "slope", aligned with "omega": dw/dx of every
    pole (task.ritz_slopes on the Ritz vectors of the poles returned, the
    electron poles at +s and the hole poles at -s), NaN for a Ritz vector
    that carries no weight from any start (below SLOPE_WEIGHT of the
    largest weight), whose slope is not formed; "d0", <GS|dH/dx|GS>; and
    "slope_seconds", the time of the slopes, one application of dH/dx per
    Ritz vector with weight, next to "krylov_seconds", that of the run
    before them, which holds the slopes an adaptive stop asked for at its
    checks. A stop with adaptive True (nrgclustermps._TaskStop of an
    adaptive call) is called as stop(p, slopes), slopes() forming the
    slopes of the poles p of the check into p and returning them, for the
    change of the adaptive curve; any other stop as stop(p)."""
    from .pyitensor import task, backend
    xp = backend.xp()
    if precision is None:
        precision = backend.task_precision()
    Ms = [xp.asarray(a) for a in inputs["Ms"]]
    Ws = [xp.asarray(a) for a in inputs["Ws"]]
    Wo = [[xp.asarray(a) for a in W] for W in inputs["Wo"]]
    Wd = inputs.get("Wd")
    Wd = None if Wd is None else [xp.asarray(a) for a in Wd]
    # an adaptive stop reads the slopes of the poles of a check, which it
    # asks for itself (_TaskStop: from the first check where the fixed
    # curve passes), so the hook hands it the store
    adaptive_stop = Wd is not None and bool(getattr(stop, "adaptive", False))
    sums, nx = list(inputs["sums"]), int(inputs["nx"])
    import time
    t_krylov = time.perf_counter()
    ts = task.TangentSpace(Ms, Ws, precision=precision)
    starts = [ts.project_operator(W) for W in Wo]
    e0 = float(ts.e0)
    flats = [ts.flat(b) for b in starts]
    hook, every, stopped = None, int(every), []
    if stop is not None:
        if every < 1:
            raise ValueError("every must be a positive integer, got %r"
                             % (every,))

        def hook(count, Hq, bounds, C, store=None):
            if len(bounds) < 2:
                return False
            m = bounds[-2]
            p = _task_dict(Hq[:m, :m], C[:m], nx, sums, e0,
                           lambda V: np.linalg.norm(Hq[m:count, :m] @ V,
                                                    axis=0),
                           len(bounds) - 2)
            p["stopped"] = False
            if adaptive_stop:
                def slopes():
                    _task_slopes(p, ts, store, m, Hq[:m, :m], C[:m], nx, Wd)
                    return p["slope"]
                done = stop(p, slopes)
            else:
                done = stop(p)
            if done:
                stopped.append(len(bounds) - 1)
                return True
            return False
    ends = []
    store, n, Hq, (jl, R) = task.block_krylov(
        ts, starts, int(nkry), residual=True, stop=hook, every=every,
        overlaps=flats if hook is not None else None, bounds=ends,
        stop_store=adaptive_stop)
    C = np.stack([backend.to_host(backend.row_overlaps(store, f, n))[:n]
                  for f in flats], axis=1)

    def residual(V):
        if not len(R):  # an exhausted space: nothing leaves it
            return np.zeros(V.shape[1])
        Vl = V[jl:, :]
        return np.sqrt(np.abs(np.einsum("jf,jk,kf->f", Vl.conj(), R, Vl)))
    p = _task_dict(Hq, C, nx, sums, e0, residual, len(ends) - 1)
    p["stopped"] = bool(stopped)
    if Wd is not None:
        p["krylov_seconds"] = time.perf_counter() - t_krylov
        _task_slopes(p, ts, store, n, Hq, C, nx, Wd)
    if ts.single:
        if scale is None:
            from . import nrgclustermps as ncm
            scale = stop if isinstance(stop, ncm._TaskStop) else None
        p["precision"] = _single_precision_check(Hq, ends, p, scale)
    return p


SLOPE_WEIGHT = 1e-14 # the slope of a Ritz vector is formed when one of its
# poles holds more than this share of the largest weight of the run; the
# others carry nothing a curve can see and take r = 1


def _task_slopes(p, ts, store, n, Hq, C, nx, Wd):
    """The slopes of the poles of the dict p of task_poles_from_inputs
    (Hq, C, nx as in _task_dict), into p: slope, d0 and slope_seconds."""
    import time
    from .pyitensor import task
    t0 = time.perf_counter()
    ws, V = np.linalg.eigh(Hq)
    amp = np.abs(V.conj().T @ C)**2 # (Ritz vector, start)
    top = float(np.max(amp)) if amp.size else 0.0
    cols = np.where(np.max(amp, axis=1) > SLOPE_WEIGHT*top)[0] \
        if amp.size else np.zeros(0, dtype=int)
    s = np.full(len(ws), np.nan)
    d0 = 0.0
    if len(cols):
        sl, d0 = task.ritz_slopes(ts, store, n, V, Wd, cols=cols)
        s[cols] = sl
    p["slope"] = np.concatenate([(1.0 if k < nx else -1.0)*s
                                 for k in range(C.shape[1])])
    p["d0"] = float(d0)
    p["slope_seconds"] = time.perf_counter() - t0
    p["slope_vectors"] = int(len(cols))


def _task_certificate(inputs, hmax, nkry, tol, w_join, window, join, T,
                      b=None, b_min=None, omega0=None):
    """The Krylov run of head_task_poles with the certificate of the
    cluster route and no stop: nrgclustermps._TaskStop reads the curve
    TASK feeds (its poles weighted by 1 - join_share, broadened at T and
    CHECK_B) every TASK_EVERY blocks, but it only records, so the run is
    the one of nkry blocks to the bit (task_poles: a stop that never
    returns True). The poles returned are then measured once more against
    the last check, as at the cap of nrgclustermps._task_run: they are
    converged when the curve changed by at most tol of its peak at the
    last two checks and every pole of the window that carries weight has
    a Ritz residual below TASK_RESIDUAL times b|w|, or when the Krylov
    space is exhausted. With the derivative arrays in inputs (an adaptive
    call) the change is that of the adaptive curve at b and b_min, as in
    _TaskStop, with the slopes formed at the last two checks and on the
    poles returned only (slopes_from): on three spins at nkry 120 slopes
    at every check took the call from 16 s to 69 s. omega0 is that of
    the curve of the result (head_task_poles), required with the
    derivative arrays. Returns (p, krylov), krylov the certificate dict of
    nrgclustermps._merge_krylov for this one run."""
    from . import nrgclustermps as ncm
    # the certificate stops nothing, so the adaptive curve is read only
    # at the last two checks inside the run and on the poles returned,
    # the three measures its change at two checks in a row reads (the
    # checks fall at TASK_EVERY k - 1 blocks)
    every = int(ncm.TASK_EVERY)
    st = ncm._TaskStop(hmax, tol, w_join, window, join, T,
                       ncm.CHECK_B if b is None else b,
                       adaptive=inputs.get("Wd") is not None, b_min=b_min,
                       slopes_from=every*((int(nkry) - 1)//every - 1) - 1,
                       omega0=omega0)

    def watch(p, slopes=None):
        st(p, slopes)
        return False # record only: the poles of nkry blocks, unchanged
    watch.adaptive = st.adaptive
    p = task_poles_from_inputs(inputs, nkry=nkry, stop=watch,
                               every=ncm.TASK_EVERY, scale=st)
    res = p.get("residual")
    exhausted = res is not None and not np.any(np.asarray(res) != 0.0)
    blocks = int(p.get("blocks", nkry))
    if not st.checks or st.checks[-1]["blocks"] != blocks:
        st(p) # the poles returned, against the last check
    last = st.checks[-1]
    held = None if exhausted else last["held"]
    run = dict(blocks=blocks, stopped=False, exhausted=bool(exhausted),
               change=last["change"], residual=last["residual"], held=held,
               checks=len(st.checks), converged=held is None)
    return p, ncm._merge_krylov([run], tol, nkry)


def head_task_poles(c, U=0.0, nkry=90, q=0.0, tol=None, w_join=None,
                    window=None, join="fade", T=0.0, derivative=None, b=None,
                    b_min=None, omega0=None):
    """TASK poles of the STM spectrum of the head state c (a solved chain,
    one of definite parity): task_poles of the tunneling operators X^dag
    of both tip spins (ysr.tunneling_operators), four starts in one
    block Krylov space of nkry blocks. Returns a dict with "omega" (the
    electron poles at +w, the hole poles at -w), "weight",
    "missing_weight" (the sum rule <{X, X^dag}> minus the weights: the
    part of X^dag|GS> outside the one-site tangent space and the Krylov
    space), "dimension" (of the Krylov basis), "residual" (the Ritz
    residual of every pole, task_poles), "sum_rule" (the sum over both
    spins of <{X, X^dag}>) and "krylov".

    tol (None by default: no check, krylov None) is the bound of the
    Krylov certificate of the cluster route (_task_certificate,
    head_tail_poles passes nrgclustermps.TASK_TOL), read on the curve TASK
    feeds through the join (w_join, window, join; w_join None: all of
    TASK) at T and b (None: nrgclustermps.CHECK_B). It does not stop the
    run: the poles are those of nkry blocks to the bit, with or without
    tol.

    derivative (None by default), dH/dx of the head (chain_derivative),
    adds "slope", dw/dx of every pole (task_poles_from_inputs),
    "slope_seconds" and "edge" (zaverage.EDGE_HOPPINGS times the largest
    hopping of the Wilson chain of c, at and above which no pole is
    narrowed), and with tol the certificate then reads the adaptive curve
    at omega0, that of the curve of the result (head_tail_poles passes
    the scale of the last shell of the tail at T = 0 and T/4 at T > 0;
    None takes T/4 at T > 0 and the last hopping of c at T = 0), and
    krylov holds edge and edge_share (the weight share of the poles at
    or above the edge with r < 1, which keep b)."""
    from .ysr import tunneling_operators
    Xd = tunneling_operators(c, U=U, q=q, site=len(c.impurity))
    krylov = None
    if tol is None and derivative is None:
        p = task_poles(c, Xd, nkry=nkry)
    elif tol is None:
        p = task_poles_from_inputs(task_inputs(c, Xd, derivative=derivative),
                                   nkry=nkry)
    else:
        inputs = task_inputs(c, Xd, derivative=derivative)
        t = np.abs(np.asarray(wilson_parameters(c)[1], dtype=float))
        hmax = float(np.max(t)) if len(t) else 0.0
        if derivative is not None and omega0 is None:
            if T == 0.0 and not len(t):
                raise ValueError("head_task_poles: a head with no Wilson "
                                 "hopping has no omega0 of its own; pass "
                                 "omega0")
            omega0 = T/4.0 if T > 0.0 else float(t[-1])
        p, krylov = _task_certificate(inputs, hmax, nkry, tol, w_join,
                                      window, join, T, b=b, b_min=b_min,
                                      omega0=omega0)
    out = dict(omega=p["omega"], weight=p["weight"],
               missing_weight=p["missing_weight"], dimension=p["dimension"],
               residual=p["residual"],
               sum_rule=float(np.sum(p["sum_rule"])), krylov=krylov,
               precision=p.get("precision"))
    if derivative is not None:
        from . import nrgclustermps as ncm
        t = np.abs(np.asarray(wilson_parameters(c)[1], dtype=float))
        edge, share = ncm._edge_share(p["omega"], p["weight"], p["slope"],
                                      float(np.max(t)) if len(t) else 0.0)
        out.update(slope=p["slope"], slope_seconds=p["slope_seconds"],
                   slope_vectors=p["slope_vectors"],
                   krylov_seconds=p["krylov_seconds"], edge=edge)
        if krylov is not None:
            krylov.update(edge=edge, edge_share=share)
    return out
