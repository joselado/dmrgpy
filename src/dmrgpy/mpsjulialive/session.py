"""The session operations of a julia_live chain that the shared Python
routes ask for.

A julia_live chain has no self._session: its solvers are functions of this
folder. A route that is Python over a few session operations (nhlevels.py)
takes this object in place of the session, through mpsalgebra.session_of().
The methods have the names and the meaning of pyitensor/chain.py's, a state
is a bare Julia MPS and an operator a bare Julia MPO, and maxm and cutoff are
those of the chain, or of mpsalgebra.truncation_override, at the time of the
call."""

import numpy as np

from .juliasession import Main, jlconvert


def _complexes(xs):
    return jlconvert(Main.Vector[Main.ComplexF64], [complex(x) for x in xs])


class Session:

    def __init__(self, chain):
        self.chain = chain
        self._given = None  # (maxm, cutoff) of set_sweep_params()
        self._mpomaxm = None

    def _truncation(self):
        from ..mpsalgebra import arithmetic_params
        m, cut = self._given or arithmetic_params(self.chain)
        return int(m), float(cut)

    def set_sweep_params(self, maxm, nsweeps, cutoff, noise):
        """maxm and cutoff of the later calls on this object"""
        self._given = (maxm, cutoff)

    def set_mpomaxm(self, mpomaxm):
        self._mpomaxm = mpomaxm

    # ---------------------------------------------------------- operators

    def build_operator(self, MO):
        from .mpo import get_MPO
        return get_MPO(MO, self.chain)

    def multiply_operators(self, A, B):
        """The operator product A*B, B acting first"""
        m, cut = self._truncation()
        mpom = self._mpomaxm
        if mpom is None:
            mpom = max(m, self.chain.mpomaxm)
        return Main.mult_mpo(A, B, int(mpom), cut)

    def sum_operators(self, A, B):
        return Main.sum_mpo(A, B, *self._truncation())

    def scale_operator(self, A, z):
        return Main.scale_mpo(A, complex(z))

    def hermitian_operator(self, A):
        return Main.dagger_mpo(A)

    def trace_operator(self, A):
        return complex(Main.trace_mpo(A))

    def mpo_site_arrays(self, A):
        return [np.asarray(a) for a in Main.mpo_site_arrays(A)]

    def apply_pure_operator(self, A, psi):
        return Main.applyoperator(self.chain.jlsites, A, psi,
                                  *self._truncation())

    # ------------------------------------------------------------- states

    def overlap(self, a, b):
        return complex(Main.overlap(a, b))

    def overlap_aMb_operator(self, a, A, b):
        return complex(Main.gs_extra_aMb(a, A, b))

    def scale_mps(self, psi, z):
        return Main.mpstimesscalar(complex(z), psi)

    def conjugate(self, psi):
        return Main.conj_mps(psi)

    def sum_mps_weighted(self, psis, cs, method="exact"):
        """sum_k cs[k]|psis[k]>, one exact direct sum truncated once"""
        if method != "exact":
            raise ValueError("sum_mps_weighted: julia_live has the exact sum "
                             "only, got method=%r" % (method,))
        m, cut = self._truncation()
        return Main.sum_weighted(jlconvert(Main.Vector[Main.MPS], list(psis)),
                                 _complexes(cs), m, cut)

    def implicit_step_with(self, H, psi, betas, shift, shift_energy=False,
                           nsweeps=1, tol=1e-10, krylov=10, maxiter=100):
        m, cut = self._truncation()
        return Main.implicit_step(psi, H, _complexes(betas), float(shift),
                                  bool(shift_energy), m, cut, int(nsweeps),
                                  float(tol), int(krylov), int(maxiter))

    def implicit_evolve_with(self, H, psi, betas, keep, shift=None, tol=1e-6,
                             krylov=10, maxiter=100):
        """The states after the last `keep` steps (evolver.jl)"""
        m, cut = self._truncation()
        return list(Main.implicit_evolve(
            psi, H, _complexes(betas), int(keep),
            None if shift is None else complex(shift), m, cut, float(tol),
            int(krylov), int(maxiter)))

    # ---------------------------------------------------------- resolvent

    def resolvent_correlator(self, H, B, A, wf, zs, maxdim, nsweeps, tol,
                             hermitian, monitor="imag"):
        """<a|(z - H)^-1|b> at every z of zs, with b = B wf and a = A wf
        applied exactly (A=None for a = b): resolvent.jl, a port of the
        method of pyitensor/chain.py. The operators are MultiOperators. The
        records have the keys that cvmexplicit.py and get_gr read; the
        products with H are not counted, so "solves", "at_cap" and
        "matvecs" are empty."""
        from ..pyitensor.resolvent import local_tolerance
        from ..timedependent import START_GSE_CUTOFF, terms_skip_a_site
        from ..vevtk.mettsvev import GSE_ORDER
        from .mpo import get_MPO
        Hop = self.build_operator(H)

        def exact(X):
            return Main.exact_apply(
                get_MPO(X, self.chain, allow_charge=self._charge(X)), wf)
        recs = Main.resolvent_correlator(
            Hop, Hop if terms_skip_a_site(H.to_terms()) else None, exact(B),
            None if A is None else exact(A), _complexes(zs), int(maxdim),
            float(self.chain.cutoff), int(nsweeps), float(tol),
            monitor == "imag", int(GSE_ORDER), float(START_GSE_CUTOFF),
            float(local_tolerance(tol, hermitian)), 30,
            2000 if hermitian else 1000)
        out = []
        for r in recs:
            sweeps = len(r.G_sweeps)
            out.append(dict(
                G=complex(r.G), G_sweeps=[complex(g) for g in r.G_sweeps],
                change=None if r.change < 0 else float(r.change),
                discarded=[float(d) for d in r.discarded], sweeps=sweeps,
                solves=[], at_cap=[], matvecs=[], seconds=[float(r.seconds)],
                bnorm=float(r.bnorm), anorm=float(r.anorm)))
        return out

    def _charge(self, X):
        """The charge of X in the conserved sector, None outside of one"""
        names = tuple(sorted(self.chain.conserved_sector or {}))
        if not names:
            return None
        from ..multioperatortk.charge import multioperator_charge
        return multioperator_charge(self.chain, X, names)

    def take_gse_rejections(self):
        """How many expansions of the start were refused since the last call"""
        return int(Main.take_refused_expansions())

    def mps_site_arrays(self, psi):
        return [np.asarray(a) for a in Main.mps_site_arrays(psi)]

    def apply_operator(self, X, psi):
        return self.apply_pure_operator(self.build_operator(X), psi)
