"""The leading-log dI/dV on DMRG, get_kondo_spectrum(order="LL",
mode="DMRG").

The flow of leadinglog.py needs the matrices of the tip spin between any two
states that it holds, since it multiplies them over and over. The Krylov
space of TASK starts from S_a|GS> and does not hold such products. The
lowest DMRG eigenstates do, up to the highest of them, so the flow runs on
these states, like with e_cut on ED (leadinglog._CutSpectrum), and what the
states above them add is taken at the third order:

    dI/dV = LL(kept states) + [third order(TASK) - third order(kept states)].

The third order is the flow at first order in Jrho_s, so the result is exact
at that order for any number of states. The states left out then enter in
two ways, and both are estimated:

  - the bracket does not grow with the coupling: it times (growth - 1), with
    growth the largest running coupling over Jrho_s;
  - at second order they dress the vertex between two kept states. Their sum
    is known from S x S = i S without solving them, sum_dropped S^k S^j =
    (S^k S^j) - sum_kept S^k S^j, and they are put at the energy of the
    highest kept state, where the kernel F is largest.

The sum of the two over the peak is info["cut_error"], which warns above
leadinglog.CUT_TOL naming nstates.
"""
import warnings

import numpy as np

from . import conductance, leadinglog

NSTATES = 16 # the DMRG eigenstates of the flow by default
# two levels closer than this, in units of Gamma0, are one level: DMRG gives
# the members of a multiplet at slightly different energies, and the flow
# does not resolve energies below Gamma0
SAME_LEVEL = 1e-2


class KeptStates():
    """The nstates lowest DMRG eigenstates of the chain in the form of
    edkondo.KondoSpectrum: e, p, Sx, Sy, Sz, T, kB, dim. At T=0 p is the same
    on the n_gs lowest states and zero on the others; at T>0 it is the
    Boltzmann weight (keep_occupied cuts it to the lowest ones). complete
    says that they are all the states of the space."""
    def __init__(self, chain, site, nstates, T, kB, n_gs=1, same=0.):
        from .. import excited
        from ..esrtk import spectrum
        dim = excited.space_dimension(chain)
        n = min(int(nstates), int(dim)) if dim else int(nstates)
        es, ws = chain.get_excited_states(n=n)
        if len(ws) < n:
            raise RuntimeError("nstates=%d: get_excited_states returned only "
                               "%d independent states" % (n, len(ws)))
        es = np.real(np.asarray(es))
        order = np.argsort(es)
        e = es[order] - es[order[0]]
        for i in range(1, n): # one energy per level
            if e[i] - e[i-1] <= same: e[i] = e[i-1]
        one = np.zeros(len(chain.Sx))
        one[site] = 1.
        s = spectrum._states_spectrum(chain, [ws[i] for i in order], e,
                                      chain.Sz[site], chain.Sz[site], one)
        (_, z, p), = s.site_matrices
        self.e, self.sigma = e, s.sigma
        self.Sx, self.Sy = (p + p.conj().T)/2., (p - p.conj().T)/2j
        self.Sz = np.asarray(z, dtype=complex)
        self.T, self.kB, self.dim = float(T), kB, n
        self.complete = bool(dim) and n == int(dim)
        self.keep_occupied(n_gs if T == 0. else n)

    def keep_occupied(self, n):
        """The weights of the n lowest states, and zero on the others"""
        p = np.exp(-self.e/(self.kB*self.T)) if self.T > 0. else np.ones(self.dim)
        p[n:] = 0.
        self.p = p/np.sum(p)


def _dropped_vertex(ks, eVs, Jrho_s, U, T0, omega0, Gamma0, p_cut, Fb):
    """The error at second order in Jrho_s of the states above ks, as
    leadinglog._cut_error_second_order with their sum closed by S x S = i S
    at the energy of the highest state of ks"""
    F = conductance._get_F(ks, omega0, Gamma0, Fb)
    occ = conductance._occupied_states(ks, p_cut)
    rows = np.union1d(occ, conductance._final_states(ks, occ, eVs))
    top = ks.e[-1]
    kernel = F(ks.e - top)[None, :] + F(top - ks.e[rows])[:, None]
    S = (ks.Sx, ks.Sy, ks.Sz)
    acc = []
    for l in range(3):
        j, k = (l+1) % 3, (l+2) % 3
        kept = S[k][rows] @ S[j] - S[j][rows] @ S[k]
        acc.append((-1j*S[l][rows] - kept)*kernel)
    return leadinglog._dressed_vertex_error(ks, acc, rows, eVs, Jrho_s, U, T0,
                                            omega0, Gamma0, p_cut, Fb)


def leading_log_dIdV_mps(chain, eV, site, Jrho_s, U=0., T=0., T0=1.,
                         omega0=20e-3, Gamma0=5e-6, kB=8.617333262e-5,
                         nstates=NSTATES, nkry=100, n_gs=1, p_cut=None,
                         stacklevel=4):
    """(dI/dV, info) of the module docstring at the biases eV. nkry is that
    of the TASK third order; n_gs (T=0) the size of the ground manifold;
    p_cut (T>0) the Boltzmann weight down to which a state is occupied, as
    in thermaltask."""
    from .thermaltask import thermal_task_dIdV
    from .stepfunctions import cached_fbuilder
    eV = np.asarray(eV, dtype=float)
    if (isinstance(nstates, bool) or not isinstance(nstates, (int, np.integer))
            or nstates < max(1, n_gs)):
        raise ValueError("nstates must be a positive integer, at least n_gs, "
                         "got %r" % (nstates,))
    kw = dict(U=U, T0=T0, omega0=omega0, Gamma0=Gamma0)
    if T > 0.:
        full, occupied = thermal_task_dIdV(chain, eV, site, Jrho_s, T, order=3,
                                           kB=kB, nkry=nkry, p_cut=p_cut,
                                           stacklevel=stacklevel+1, **kw)
    else:
        full = chain.get_kondo_spectrum(eV, site=site, Jrho_s=Jrho_s, T=0.,
                                        order=3, kB=kB, mode="DMRG",
                                        submode="TASK", nkry=nkry, n_gs=n_gs,
                                        **kw)[1]
        occupied = n_gs
    ks = KeptStates(chain, site, max(int(nstates), occupied), T, kB,
                    n_gs=n_gs, same=SAME_LEVEL*Gamma0)
    ks.keep_occupied(occupied)
    Fb = (cached_fbuilder(T, omega0=omega0, Gamma0=Gamma0, kB=kB)
          if T > 0. else None)
    third = conductance.folded_dIdV(ks, eV, Jrho_s, order=3, Fb=Fb, **kw)
    out, info = leadinglog.leading_log_dIdV(ks, eV, Jrho_s, return_info=True, **kw)
    peak = float(np.max(np.abs(full), initial=0.))
    first = float(np.max(np.abs(full - third), initial=0.))
    second = 0.
    if not ks.complete and Jrho_s != 0. and len(eV):
        second = _dropped_vertex(ks, eV, Jrho_s, U, T0, omega0, Gamma0,
                                 leadinglog.P_CUT, Fb)
    growth = max(1., info["max_coupling"]/abs(Jrho_s)) if Jrho_s != 0. else 1.
    info.update(n_kept=ks.dim, e_top=float(ks.e[-1]),
                cut_error_first_order=first/peak if peak > 0. else 0.,
                cut_error_second_order=second/peak if peak > 0. else 0.)
    info["cut_error"] = ((growth - 1.)*info["cut_error_first_order"]
                         + growth*info["cut_error_second_order"])
    if info["cut_error"] > leadinglog.CUT_TOL:
        warnings.warn("get_kondo_spectrum(order=\"LL\", mode=\"DMRG\"): the "
                      "flow runs on the %d lowest eigenstates, up to %.3g "
                      "above the ground state, and the states above them are "
                      "in the third order only; what they add beyond it is "
                      "estimated as %.2g of the peak (above %g). Raise "
                      "nstates" % (ks.dim, ks.e[-1], info["cut_error"],
                                   leadinglog.CUT_TOL),
                      RuntimeWarning, stacklevel=stacklevel)
    return out + (full - third), info
