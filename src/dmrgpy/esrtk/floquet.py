"""The Floquet steady state of the driven master equation, the reference of
the rate equation on small systems (get_esr_spectrum(method="floquet")).

The relaxation is that of rates.py on the whole density matrix, one jump
operator for each site and spin component (rates.Relaxation), and the drive
Omega V cos(w t) enters without the rotating-wave approximation. With
rho(t) = sum_k rho_k e^{-ikwt}, |k| <= nharm and rho_{-k} = rho_k^dag,

    (L0 + i k w) rho_k + L1 (rho_{k-1} + rho_{k+1}) = 0,
    L1 = -i (Omega/2) [V, .],   Tr rho_0 = 1,

solved for rho_0 - rho_eq and rho_1, ..., rho_nharm at each frequency by
GMRES (krylov.py), with L0 applied by products of dim x dim matrices. The
preconditioner is the decay of each element, and for the populations the
rate matrix with the driven rates of lineshape.py. The readout is the same
as lineshape.py: Tr D (rho_0 - rho_eq) and Re[e^{i phase} Tr D rho_1]. One
frequency costs about 6 (nharm + 1) n dim^3 operations per step on n sites,
so it is kept to dim <= MAX_DIM.
"""
import warnings

import numpy as np

from . import krylov, lineshape

MAX_DIM = 64


def signal(lines, f, vrf_over_vdc=0., phase=0., nharm=2):
    """(dc, homodyne) from the Floquet solution, for the Lines object of
    lineshape.py (same rates, populations, drive and units)"""
    spec, rel = lines.spec, lines.rel
    d = spec.dim
    if d > MAX_DIM:
        raise ValueError("get_esr_spectrum(method=\"floquet\"): %d states are "
                         "kept, more than the %d this reference is made for; "
                         "use method=\"rates\"" % (d, MAX_DIM))
    nharm = int(nharm)
    if nharm < 1:
        raise ValueError("nharm must be at least 1")
    f = np.asarray(f, dtype=float)
    dc = np.zeros(len(f))
    hom = np.zeros(len(f))
    if lines.npairs == 0:
        return dc, hom
    J = np.array(list(rel.jumps())) # (operator, bra, ket)
    J = J[np.max(np.abs(J), axis=(1, 2)) > 0.]
    nj = len(J)
    Jr = J.conj().transpose(0, 2, 1).reshape(nj*d, d) # the L_j^dag, stacked
    E = rel.decay()
    Ed = E.conj().T
    wa = lines.w_n
    rot = -1j*(wa[:, None] - wa[None, :]) - rel.deph
    V = np.asarray(spec.V, dtype=complex)
    D = np.asarray(spec.D, dtype=complex)
    drive = -0.5j*lines.Omega
    k = np.arange(nharm + 1)[:, None, None]
    diag = rot - 0.5*(lines.out[:, None] + lines.out[None, :])
    ii = np.arange(d)

    def relax(x): # L0 x
        y = np.matmul(J, x).transpose(1, 0, 2).reshape(d, nj*d) @ Jr
        return y - E @ x - x @ Ed + rot*x

    def apply(x, w):
        out = 1j*w*k*x
        for m in range(nharm + 1):
            out[m] += relax(x[m])
            s = x[m - 1] if m else x[1].conj().T
            if m < nharm: s = s + x[m + 1]
            out[m] += drive*(V @ s - s @ V)
        # the drive does not change the weight of a block of the relaxation
        # (lineshape.Lines has checked that it connects no two blocks), so
        # the shift by -pi 1^T of rates.shifted_generator adds zero
        out[0, ii, ii] += lines.shift @ x[0, ii, ii]
        return out

    # the width the taper counts in, element by element: that of the line
    # for a driven pair (lineshape.Lines.hom_unit), a free spin's otherwise
    unit = lines.taper_unit()
    b = np.zeros((nharm + 1, d, d), dtype=complex)
    b[1] = -drive*(V*lines.p0[None, :] - lines.p0[:, None]*V)
    worst = 0.
    for i, w in enumerate(2.*np.pi*f):
        inv = 1j*w*k + diag
        inv[0, ii, ii] = 1.
        # an element without decay at zero frequency is a coherence between
        # two degenerate levels that nothing couples: it stays zero
        z = inv == 0.
        inv = np.where(z, 0., 1./np.where(z, 1., inv))
        P = np.linalg.inv(lines.secular(w)) # populations

        def precondition(r):
            x = inv*r
            # the populations with what the coherences bring them
            s = x[1] + x[1].conj().T
            q = r[0, ii, ii] - drive*np.einsum("ab,ba->a", V, s) \
                + drive*np.einsum("ab,ba->a", s, V)
            p = P @ np.real(q)
            x[0, ii, ii] = p
            x[1] -= inv[1]*drive*(V*p[None, :] - p[:, None]*V)
            return x

        x, res = krylov.gmres(lambda y: apply(y, w), precondition, b)
        worst = max(worst, res)
        dc[i] = np.real(np.sum(D.T*x[0]))
        if vrf_over_vdc != 0.:
            # the coherence rho1[a, b] oscillates at w_a - w_b, so the
            # taper of the rate equation (lineshape.homodyne_taper) acts on
            # it at the detuning w - (w_a - w_b); it removes the
            # counter-rotating elements, at w + |w_ab|, as well
            tap = lineshape.homodyne_taper(w - (wa[:, None] - wa[None, :]),
                                           lines.T2, unit)
            hom[i] = vrf_over_vdc*np.real(np.exp(1j*phase)
                                          * np.sum(D.T*(x[1]*tap)))
    if worst > krylov.FLOOR:
        warnings.warn("get_esr_spectrum(method=\"floquet\"): the steady state "
                      "is converged only to a residual of %.1e; a weaker "
                      "drive (rabi) converges faster" % worst, RuntimeWarning,
                      stacklevel=4)
    return dc, hom
