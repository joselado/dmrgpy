"""Open quantum systems: the Lindbladian of a chain, its spectrum and its
steady state (Phase 2 of docs/clik_mps_lindblad_plan.md).

The master equation

    d rho/dt = -i[H,rho] + sum_mu ( L_mu rho L_mu^dag
                                    - 1/2 {L_mu^dag L_mu, rho} )

is linear in rho. With |rho>> = sum rho_ab |a>|b> it becomes
d|rho>>/dt = L|rho>> with the generator

    L = -i (H x 1 - 1 x H^T)
        + sum_mu ( L_mu x L_mu^* - 1/2 L_mu^dag L_mu x 1
                   - 1/2 1 x (L_mu^dag L_mu)^T ),

an operator on a doubled chain whose sites alternate between the ket
(physical, 2i) and the bra (auxiliary, 2i+1) index of site i. That keeps a
nearest-neighbor H next-nearest-neighbor in L. Its eigenvalues have
Re(lambda) <= 0; the steady state is the eigenvector at lambda = 0 and the
dissipative gap is -Re(lambda_2).

Spins and bosons only: on a doubled chain the Jordan-Wigner strings of
fermions need their own treatment, which is not implemented.
"""

import re

import numpy as np

from . import multioperator


# Name of the transpose of each single-site operator name, with the sign
# it carries: Sy and ISy are antisymmetric matrices in the S^z basis, the
# ladder operators transpose into each other, P = i(Adag-A) is
# antisymmetric in the number basis, and every name listed as symmetric is
# a real symmetric matrix on every spin and boson site.
_TRANSPOSE = {"Sy": (-1.0, "Sy"), "ISy": (-1.0, "ISy"),
              "Sp": (1.0, "Sm"), "Sm": (1.0, "Sp"),
              "S+": (1.0, "S-"), "S-": (1.0, "S+"),
              "A": (1.0, "Adag"), "Adag": (1.0, "A"), "P": (-1.0, "P")}
_SYMMETRIC = {"Id", "Sx", "Sz", "Sx2", "Sy2", "Sz2", "S2", "N", "Nb",
              "X", "projUp", "projDn", "projUpi", "projDni", "projZ0"}
_PROJECTOR = re.compile(r"^N\d+$")


def _transpose_name(name):
    if name in _TRANSPOSE:
        return _TRANSPOSE[name]
    if name in _SYMMETRIC or _PROJECTOR.match(name):
        return 1.0, name
    raise ValueError("Lindblad_Chain: no transpose known for the operator "
                     "name " + repr(name) + "; spin and boson operators "
                     "only")


def _rebuild(terms):
    out = multioperator.MultiOperator(term=False)
    out.op = terms
    out.i = len(terms) - 1
    return multioperator.obj2MO(out)


def transpose(mo):
    """O^T for a MultiOperator of spin or boson names: coefficients kept,
    each factor transposed, the factor order reversed."""
    terms = []
    for term in mo.op:
        c = term[0]
        factors = []
        for name, i in reversed(term[1:]):
            s, tname = _transpose_name(name)
            c = c * s
            factors.append([tname, i])
        terms.append([c] + factors)
    return _rebuild(terms)


def conjugate(mo):
    """O^* = (O^dagger)^T."""
    return transpose(mo.get_dagger())


def on_sublattice(mo, offset):
    """mo with site i moved to 2i+offset: 0 the physical, 1 the auxiliary
    sublattice of the doubled chain."""
    terms = []
    for term in mo.op:
        terms.append([term[0]] + [[name, 2 * i + offset]
                                  for name, i in term[1:]])
    return _rebuild(terms)


def vectorized_lindbladian(H, jumps):
    """The generator L of the module docstring as a MultiOperator on the
    doubled chain; H may be None or 0 for pure dissipation."""
    L = 0
    if H is not None and not (np.isscalar(H) and H == 0):
        L = -1j * (on_sublattice(H, 0) - on_sublattice(transpose(H), 1))
    for J in jumps:
        JdJ = J.get_dagger() * J
        L = L + (on_sublattice(J, 0) * on_sublattice(conjugate(J), 1)
                 - 0.5 * on_sublattice(JdJ, 0)
                 - 0.5 * on_sublattice(transpose(JdJ), 1))
    return L


def _check_sites(sites):
    for s in sites:
        if not (2 <= s <= 6 or 100 < s < 200):
            raise NotImplementedError(
                "Lindblad_Chain supports spin and boson sites only (site "
                "code " + repr(s) + "); fermions on a doubled chain need "
                "their own Jordan-Wigner treatment")


def _doubled_chain(chain):
    """A chain of the same model with every site doubled, so that it also
    has the model's ED route: on itensor_version=3 when the chain is on 3
    (cliksession.py), on "python" otherwise."""
    from .bosonchain import Bosonic_Chain
    from .spinchain import Spin_Chain
    version = 3 if chain.itensor_version == 3 else "python"
    if isinstance(chain, Bosonic_Chain):
        maxnb = [m for m in chain.maxnb for _ in (0, 1)]
        return Bosonic_Chain(len(maxnb), maxnb=maxnb, itensor_version=version)
    if all(2 <= s <= 6 for s in chain.sites):
        return Spin_Chain([s for s in chain.sites for _ in (0, 1)],
                          itensor_version=version)
    raise NotImplementedError("Lindblad_Chain: build the chain as a "
                              "Spin_Chain or a Bosonic_Chain")


DT = 2.0 # the default step between snapshots, in units of 1/rate_unit


def rate_unit(H, jumps):
    """The scale of the Lindbladian of H and the jumps: the largest
    coupling of H that moves the state or rate of a
    jump operator, the square of its largest coefficient. A strong diagonal
    interaction does not count: it does not make the decay faster."""
    from .krylovspectrum import coefficients
    c = (coefficients(H, moving=True)
         + [x**2 for J in jumps for x in coefficients(J)])
    return max(c, default=1.0)


STEADY_ZERO_TOL = 1e-6 # a mode is in the zero set of L when |lambda| is at
# most this times the largest |lambda| of the spectrum returned
STEADY_TRACE_TOL = 1e-8 # and the steady state is the member of that set
# with the largest trace |Tr r|/sqrt(Tr 1) (r normalized), which must be
# at least this: every mode with lambda != 0 is traceless, since
# <<1|L = 0, so an imaginary mode (lambda = +-i w, Re = 0) tied with the
# zero set at rounding gave Tr r ~ 1e-16 and a steady state of inf
# (audit_2026_12_13)


def _steady_first(lam, rel_trace):
    """The order of the modes with the steady state first: the mode of
    largest real part, unless it carries no trace (below STEADY_TRACE_TOL),
    and then the member of the zero set (STEADY_ZERO_TOL) of largest
    relative trace; the others follow by decreasing real part. Warns when
    no mode of the zero set carries a trace, and when several do: the
    steady state is then not unique (a conserved quantity of L), and the
    one returned is one combination of them."""
    import warnings
    lam = np.asarray(lam)
    rel_trace = np.asarray(rel_trace, dtype=float)
    order = list(np.argsort(-lam.real, kind="stable"))
    if len(lam) == 0:
        return np.array(order, dtype=int)
    scale = float(np.max(np.abs(lam)))
    zero = [k for k in order if abs(lam[k]) <= STEADY_ZERO_TOL*scale]
    if not zero:
        zero = [int(np.argmin(np.abs(lam)))]
    k0 = order[0]
    if not rel_trace[k0] >= STEADY_TRACE_TOL:
        k0 = max(zero, key=lambda k: rel_trace[k])
    carriers = [k for k in zero if rel_trace[k] >= STEADY_TRACE_TOL]
    if len(carriers) > 1:
        warnings.warn("Lindblad_Chain: %d modes with lambda ~ 0 carry a "
                      "trace, so the steady state is not unique (a "
                      "conserved quantity of L) and the one returned is one "
                      "combination of them; give start= in the sector of "
                      "the steady state you want" % len(carriers),
                      RuntimeWarning, stacklevel=3)
    if not rel_trace[k0] >= STEADY_TRACE_TOL:
        warnings.warn("Lindblad_Chain: no mode with lambda ~ 0 carries a "
                      "trace (largest |Tr r|/sqrt(Tr 1) %.3g, bound %g), so "
                      "there is no steady state in this spectrum to "
                      "normalize; raise nk, or give start= in the sector of "
                      "the steady state" % (rel_trace[k0], STEADY_TRACE_TOL),
                      RuntimeWarning, stacklevel=3)
    order.remove(k0)
    return np.array([k0] + order, dtype=int)


class Lindblad_Chain():
    """An open chain: H and the jump operators of a chain, its Lindbladian
    on the doubled chain, and the spectrum and steady state of it."""

    def __init__(self, chain, jumps, H=None):
        _check_sites(chain.sites)
        if H is None:
            H = chain.hamiltonian
        self.chain = chain          # the physical chain
        self.H = H
        self.jumps = list(jumps)
        if not self.jumps:
            raise ValueError("Lindblad_Chain: give at least one jump "
                             "operator; without them use the chain itself")
        self.L = vectorized_lindbladian(H, self.jumps)
        self.doubled = _doubled_chain(chain)
        self.doubled.maxm = chain.maxm
        self.doubled.cutoff = chain.cutoff
        self._spectrum = None

    def get_spectrum(self, nk=20, dt=None, alpha=None, gram_tol=1e-12,
                     seed=0, start=None, exact_residuals=False,
                     mode="DMRG", substeps=1):
        """(lam, res, obs): eigenvalues of L, largest real part first (the
        steady state, lambda ~ 0, comes first), the convergence estimate
        of each (res as in get_krylov_spectrum, exact_residuals included),
        and obs(O, k) = Tr(O r_k)/Tr(r_k) for an
        operator O of the physical chain. Only the steady state has a
        nonzero trace, so for k > 0 obs gives Tr(O r_k) with ||r_k|| = 1.
        DMRG is get_krylov_spectrum on the doubled chain
        (itensor_version="python", or 3 for a chain on 3); mode="ED"
        diagonalizes L densely.

        dt is the time step between snapshots, by default 2 over the
        largest hopping or exchange of H or rate of a jump (rate_unit), so
        that the spectrum scales with the units of H and of the rates. The real
        branch reaches the steady state only once nk*dt is several
        times the inverse dissipative gap: on a driven 4-site XXZ chain with
        a gap of 0.14, the steady state was 1.4e-2 off at nk*dt=10 and
        9e-7 off at nk*dt=40, hence 2 here against 0.5 for a
        Hamiltonian. A conserved quantity of L (a strong symmetry) gives one
        steady state per sector, and random starts then find a degenerate
        set at lambda ~ 0. `start=(psi, phi)`, two lists with one local
        basis state per physical site (the occupation, for bosons), seeds
        the two branches with |psi><psi| and the traceless |psi><phi|
        instead of random states, as in arXiv:2509.07709. Both lie in the
        sector of psi when phi has the same charge, and the evolution
        keeps them there, so only that sector's steady state and modes
        appear. With a seed, the second branch is kept traceless against
        the identity of the seed's sector, the charge of a local basis
        state being its index, whenever L conserves that charge; otherwise
        against the full identity. In the first case the modes of other
        sectors are dropped from what is returned: the snapshots leak out
        of the sector at the level of 1e-6, and slowly decaying coherences
        between sectors then enter the Krylov space. On the seeded 5-site
        Bose-Hubbard check four of the five slowest Ritz values were such
        modes, with a charge variance of 2.4 to 8.8, against 2e-5 to 2e-3
        for every mode that matches ED. A mode is kept when its variance
        <(Q_ket - q)^2 + (Q_bra - q)^2> is at most 0.5.

        substeps is the number of TDVP steps per snapshot it starts from.
        Each step is checked against trace conservation and the count is
        doubled while a step fails, since a strongly dissipative L makes
        long TDVP steps unstable (the seeded 5-site Bose-Hubbard check at
        dt=0.5 needs more than one)."""
        if mode == "ED":
            if start is not None: # the other keywords are numerics of the
                # Krylov route; start= picks which steady state is meant
                raise ValueError("Lindblad_Chain.get_spectrum: mode=\"ED\" "
                                 "diagonalizes L in full, so start= (the "
                                 "sector of the steady state on DMRG) is "
                                 "not read")
            out = self._spectrum_ed()
        elif mode == "DMRG":
            out = self._spectrum_dmrg(nk, dt, alpha, gram_tol, seed, start,
                                      exact_residuals, substeps)
        else:
            raise ValueError("Lindblad_Chain: unrecognized mode " + repr(mode))
        self._spectrum = out
        return out

    def steady_state_vev(self, O, **kwargs):
        """Tr(O rho_ss) in the normalized steady state, the eigenvector of
        largest real part; computes the spectrum if it was not yet, with
        get_spectrum's keywords."""
        if self._spectrum is None or kwargs:
            self.get_spectrum(**kwargs)
        return self._spectrum[2](O, 0)

    def _spectrum_dmrg(self, nk, dt, alpha, gram_tol, seed, start=None,
                       exact_residuals=False, substeps=1):
        from .krylovspectrum import _res, krylov_spectrum_dmrg
        dc = self.doubled
        if dt is None:
            dt = DT / rate_unit(self.H, self.jumps)
        starts = None if start is None else self._seeds(*start)
        ks = krylov_spectrum_dmrg(dc, self.L, nk=nk, dt=dt, alpha=alpha,
                                  gram_tol=gram_tol, seed=seed, starts=starts,
                                  exact_residuals=exact_residuals,
                                  traceless=True,
                                  sector_charge=(None if start is None
                                                 else sum(start[0])),
                                  substeps=substeps)
        lam, res, C = ks.eigenvalues, _res(ks), ks.coefficients
        if start is not None and ks.sector_deflation:
            keep = self._in_sector(ks, sum(start[0])) <= 0.5
            lam, res, C = lam[keep], res[keep], C[:, keep]
        inner, sandwich, mpo = self._algebra()
        one = self._identity()
        traces = np.array([inner(one, rho) for rho in ks.states])
        norms = np.sqrt(np.abs(np.einsum("ik,ij,jk->k", C.conj(), ks.M, C)))
        rel = np.abs(C.T @ traces)/np.maximum(norms, 1e-300)
        rel = rel/np.sqrt(abs(inner(one, one)))
        order = _steady_first(lam, rel)
        lam, res, C = lam[order], res[order], C[:, order]

        def obs(O, k):
            Om = mpo(on_sublattice(O, 0))
            t = np.array([sandwich(one, Om, rho) for rho in ks.states])
            c = C[:, k]
            value = c @ t
            tr = c @ traces
            if k == 0:
                return value / tr
            return value / np.sqrt(abs(np.vdot(c, ks.M @ c)))
        return lam, res, obs

    def _algebra(self):
        """(inner, sandwich, mpo) on the doubled chain's session."""
        dc = self.doubled
        if dc.itensor_version == 3:
            s = dc._session
            return (lambda a, b: complex(s.overlap(a, b)),
                    lambda a, A, b: complex(s.overlap_aMb_operator(a, A, b)),
                    lambda op: dc.toMPO(op).cpp_handle)
        from .pyitensor.mpsalgebra import inner
        return (inner, inner, lambda op: dc._session._mpo(op.to_terms()))

    def _identity(self):
        """|1>> of the doubled chain."""
        dc = self.doubled
        if dc.itensor_version == 3:
            return dc._session.doubled_identity_mps()
        from .pyitensor.vectorize import identity_mps
        return identity_mps(dc._session.sites)

    def _charge(self, j):
        """The charge of site j of the doubled chain, the index of its
        local basis state: the occupation for bosons, S - Sz for spins."""
        dc = self.doubled
        if hasattr(dc, "maxnb"):
            return dc.N[j]
        S = (dc.sites[j] - 1) / 2.0
        return S * dc.Id - dc.Sz[j]

    def _in_sector(self, ks, q):
        """<(Q_ket - q)^2 + (Q_bra - q)^2> in every Ritz vector of ks, from
        matrix elements between the stored snapshots. A mode of another
        sector has at least 1, since the charges are integers; a mode of
        the seed's sector only the leak of the snapshots."""
        n = len(self.chain.sites)
        qk = sum(self._charge(2 * i) for i in range(n)) - q
        qb = sum(self._charge(2 * i + 1) for i in range(n)) - q
        Q = qk * qk + qb * qb
        if self.doubled.itensor_version == 3:
            _, sandwich, mpo = self._algebra()
            Qmpo = mpo(Q)
            Qm = np.array([[sandwich(a, Qmpo, b) for b in ks.states]
                           for a in ks.states])
        else:
            from .pyitensor.mpsalgebra import BatchedBras, mpo_arrays_device
            W = mpo_arrays_device(self.doubled._session._mpo(Q.to_terms()))
            bb = BatchedBras(ks.states)
            Qm = np.array([bb.sandwiches(W, rho) for rho in ks.states]).T
        C = ks.coefficients
        num = np.einsum("ik,ij,jk->k", C.conj(), Qm, C)
        den = np.einsum("ik,ij,jk->k", C.conj(), ks.M, C)
        return (num / den).real

    def _seeds(self, psi, phi):
        """Local vectors of |psi>|psi> and |psi>|phi> on the doubled chain."""
        n = len(self.chain.sites)
        if len(psi) != n or len(phi) != n:
            raise ValueError("Lindblad_Chain: start=(psi, phi) needs one "
                             "basis state per site, %d of them" % n)
        dc = self.doubled
        if dc.itensor_version == 3:
            dim = dc._session.site_dim
        else:
            dim = dc._session.sites.dim

        def basis(k, j):
            v = np.zeros(dim(k), dtype=complex)
            v[j] = 1.0
            return v
        p = [basis(2 * i + o, psi[i]) for i in range(n) for o in (1, 2)]
        u = [basis(2 * i + 1, psi[i]) if o == 1 else basis(2 * i + 2, phi[i])
             for i in range(n) for o in (1, 2)]
        return p, u

    def _spectrum_ed(self):
        """Dense L on the physical Hilbert space, vec(rho)_{ab} = rho_ab
        row-major, so that A rho B is kron(A, B^T) vec(rho)."""
        ed = self.chain.get_ED_obj()

        def dense(op):
            m = ed.get_operator(op)
            return m.toarray() if hasattr(m, "toarray") else np.asarray(m)
        Js = [dense(J) for J in self.jumps]
        D = Js[0].shape[0]
        I = np.eye(D)
        Ld = np.zeros((D * D, D * D), dtype=complex)
        if self.H is not None and not (np.isscalar(self.H) and self.H == 0):
            Hd = dense(self.H)
            Ld += -1j * (np.kron(Hd, I) - np.kron(I, Hd.T))
        for Jd in Js:
            JdJ = Jd.conj().T @ Jd
            Ld += (np.kron(Jd, Jd.conj()) - 0.5 * np.kron(JdJ, I)
                   - 0.5 * np.kron(I, JdJ.T))
        lam, V = np.linalg.eig(Ld)
        V = V / np.linalg.norm(V, axis=0)
        rel = np.abs(np.trace(V.reshape(D, D, -1)))/np.sqrt(D)
        order = _steady_first(lam, rel)
        lam, V = lam[order], V[:, order]
        res = np.linalg.norm(Ld @ V - V * lam, axis=0)

        def obs(O, k):
            R = V[:, k].reshape(D, D)
            value = np.trace(dense(O) @ R)
            return value / np.trace(R) if k == 0 else value
        return lam, res, obs
