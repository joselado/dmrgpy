"""The steady state when lines closer than their width are coupled.

The rate equation of lineshape.py gives every line its own Lorentzian. This
holds while two lines are split by more than their width. Closer than that,
the relaxation moves the coherence of one line to the other (rates.py, the
header), for instance the line of the tip spin with a neighbour up and with
the neighbour down. The coherences then solve one linear system. In the
rotating-wave approximation, with the elements of the density matrix sorted
by the harmonic of the drive they follow,

    0 = L rho_0 - i (Omega/2) [V, rho_1 + rho_1^dag],
    0 = (L + i w) rho_1 - i (Omega/2) [V, rho_0 + rho_2],
    0 = (L + 2 i w) rho_2 - i (Omega/2) [V, rho_1],

L the relaxation of rates.Relaxation and -i [H, .]. Only the elements that
matter are kept:

- rho_0: the populations, and the coherences between two levels closer than
  about their relaxation rate (the S and T0 of two spins with a small
  exchange), above LEVEL_TOL;
- rho_1: every driven pair, and the pairs the relaxation reaches from them
  with an amplitude above LINK_TOL;
- rho_2: the coherence between the two ends of two driven lines in a row
  whose frequencies agree (a spin 1 without anisotropy), above LINK_TOL.
  It is of second order in the drive.

With no pair coupled and none of the other elements this is the rate
equation, and lineshape.Lines solves it as such.
"""
import warnings

import numpy as np
import scipy.sparse as sp

from . import krylov

# The relaxation takes the coherence of a line p to a pair q with the
# amplitude r = |t_qp|/|gamma_q + i (w_q - w_p)|, t the transfer rate. The
# links with r below LINK_TOL are left out. On generic chains of 5 to 9 spins
# the DC part is then off by up to 2e-3 of its peak and the homodyne part by
# 4e-3 for 1e-3, and by 5e-5 and 4e-4 for 1e-4. The number of links grows as
# the inverse of it, so 1e-3 is used only above LINK_STATES states.
LINK_TOL = 1e-4
LINK_TOL_LARGE = 1e-3
LINK_STATES = 256
# Links are looked for from the driven lines closer to the window than
# LINK_MARGIN of their full widths: a line further out adds only its tail
LINK_MARGIN = 100.
# The candidates for a link are formed SLICE at a time, and the rates of the
# ones that pass the bound are computed 4 SLICE at a time
SLICE = 1000000
# A coherence between two levels split by delta is kept in rho_0 when the
# rates of the two levels, relaxation and drive, are above LEVEL_TOL delta
LEVEL_TOL = 1e-2
# and its links to the populations and to the other ones are left out below
# LEVEL_CUT in the r above
LEVEL_CUT = 1e-5
# Up to DENSE real unknowns the system is solved directly, for a batch of
# frequencies at once, and above by GMRES. The preconditioner is the decay of
# each coherence and the resolvent of the relaxation in rho_0; it takes 2 to
# 8 steps on chains of 6 to 10 spins (the driven rates in the second one
# do not save a step, also at rabi = 1e-2).
DENSE = 160
BATCH = 128
# Lines linked with r above CLUSTER count as one line for the width and the
# saturation that set the homodyne taper and return_poles
CLUSTER = 0.1


class _Links():
    """The transfer of the relaxation between elements of the density
    matrix. A link takes rho[a, b] to rho[a1, b1], by a jump a -> a1 on one
    side and a jump b -> b1 on the other with nearly the same energy, or by
    the decay term E on one side (rates.Relaxation)"""
    def __init__(self, rel, w_n):
        self.rel, self.w = rel, w_n
        self.S = rel.S # S[m, n]^2 = sum_j |L_j[m, n]|^2, the diagonal too
        off = ~np.eye(len(w_n), dtype=bool)
        self.tol = LINK_TOL if len(w_n) <= LINK_STATES else LINK_TOL_LARGE
        g = rel.gam[off & (rel.gam > 0.)]
        self.gmin = np.min(g) if g.size else 0.

    def _pairs(self, cut):
        """The pairs (i, j) of jumps with S_i S_j above cut and |x_i - x_j|
        below S_i S_j/tol, from the jumps sorted by their energy x and
        in bins of S: |t| <= (Gamma[a1, a] Gamma[b1, b])^(1/2) (Cauchy and
        Schwarz) bounds the rate of a link. One pair of bins at a time"""
        S, w = self.S, self.w
        top = np.max(S)
        m, n = np.nonzero(S*top > cut)
        if len(m) == 0: return
        x, v = w[m] - w[n], S[m, n]
        bins = np.floor(np.log2(top/v)).astype(int)
        lists = []
        for k in np.unique(bins):
            i = np.flatnonzero(bins == k)
            i = i[np.argsort(x[i], kind="stable")]
            lists.append((i, x[i], np.max(v[i])))
        for i, xi, vi in lists:
            for j, xj, vj in lists:
                if not vi*vj > cut: continue
                d = vi*vj/self.tol
                lo = np.searchsorted(xj, xi - d)
                num = np.searchsorted(xj, xi + d, side="right") - lo
                # a slice of the first list at a time, for the memory
                for c in np.array_split(np.arange(len(i)),
                                        1 + int(np.sum(num))//SLICE):
                    k = num[c]
                    p = np.repeat(i[c], k)
                    q = j[np.arange(np.sum(k)) + np.repeat(
                        lo[c] - np.cumsum(k) + k, k)]
                    yield m[p], n[p], m[q], n[q], v[p]*v[q]

    def find(self, wlo, whi):
        """(a1, b1, a, b, t, r): every link with r above self.tol, with its
        rate t, out of the elements with a frequency in [wlo, whi] into
        those of a positive frequency (the rotating wave)"""
        w, gam, tol = self.w, self.rel.gam, self.tol
        N = len(w)
        def cut(a1, a, b1, b, t):
            ok = ((w[a] - w[b] >= wlo) & (w[a] - w[b] <= whi)
                  & (w[a1] > w[b1]))
            a1, a, b1, b, t = a1[ok], a[ok], b1[ok], b[ok], t[ok]
            r = np.abs(t)/np.hypot(gam[a1, b1], w[a1] - w[b1] - w[a] + w[b])
            # what stays in its element is part of the decay gam
            ok = (r > tol) & ((a1 != a) | (b1 != b))
            return a1[ok], b1[ok], a[ok], b[ok], t[ok], r[ok]
        out, some, size = [], [], 0
        def rates(): # of the pairs of jumps in some
            a1, b1, a, b = [np.concatenate(x) for x in zip(*some)]
            out.append(cut(a1, a, b1, b, self.jumps(a1, b1, a, b)))
        for x in self._pairs(tol*self.gmin):
            some.append(cut(*x)[:4])
            size += len(some[-1][0])
            if size > 4*SLICE:
                rates()
                some, size = [], 0
        if some:
            rates()
        E = self.rel.decay()
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.abs(E)/np.hypot(self.gmin, w[:, None] - w[None, :])
        np.fill_diagonal(r, 0.)
        m, n = np.nonzero(r > tol)
        for k in np.array_split(np.arange(len(m)), 1 + len(m)*N//SLICE):
            i, c = np.repeat(k, N), np.tile(np.arange(N), len(k))
            out.append(cut(m[i], n[i], c, c, -E[m[i], n[i]]))
            out.append(cut(c, c, m[i], n[i], -np.conj(E[m[i], n[i]])))
        return [np.concatenate(x) for x in zip(*out)]

    def jumps(self, a1, b1, a, b):
        """sum_j L_j[a1, a] L_j[b1, b]^*"""
        out = np.zeros(len(a), dtype=complex)
        for L in self.rel.jumps():
            out += L[a1, a]*np.conj(L[b1, b])
        return out

    def levels(self, za, zb):
        """(row, column, t): every link of rho_0 into and out of the
        coherences (za, zb). A row counts the N populations and then the
        (za, zb), a column these and then the (zb, za)"""
        w, gam, E = self.w, self.rel.gam, self.rel.decay()
        N = len(w)
        a1, b1 = np.append(np.arange(N), za), np.append(np.arange(N), zb)
        a, b = np.append(a1, zb), np.append(b1, za)
        out = []
        for k in np.array_split(np.arange(len(a1)),
                                1 + len(a1)*len(a)//(8*SLICE)):
            p, q = a1[k][:, None], b1[k][:, None]
            t = np.zeros((len(k), len(a)), dtype=complex)
            for L in self.rel.jumps():
                t += L[p, a]*np.conj(L[q, b])
            t -= E[p, a]*(q == b) + (p == a)*np.conj(E[q, b])
            r = np.abs(t) > LEVEL_CUT*np.hypot(gam[p, q],
                                               w[p] - w[q] - w[a] + w[b])
            # not the decay of an element, nor the rates of populations
            r &= ~((p == a) & (q == b)) & ~((p == q) & (a == b))
            i, j = np.nonzero(r)
            out.append((k[i], j, t[i, j]))
        return [np.concatenate(x) for x in zip(*out)]


def _reached(links, amp, tol):
    """amp, the amplitudes of the n x n elements (0 where there is none),
    with those that the links reach from them above tol"""
    n = len(amp)
    a1, b1, a, b, _, r = links
    i, j = a1*n + b1, a*n + b
    amp = amp.ravel().copy()
    while True:
        x = amp[j]*r
        new = (amp[i] == 0.) & (x > tol)
        if not np.any(new):
            return amp.reshape(n, n)
        np.maximum.at(amp, i[new], np.minimum(x[new], 1.))


def _times(d, v):
    """d times the complex numbers whose real and imaginary parts alternate
    in v"""
    z = d*(v[::2] + 1j*v[1::2])
    out = np.empty(len(v))
    out[::2], out[1::2] = z.real, z.imag
    return out


def _between(links, rows, cols):
    """(row, column, rate, r) of the links between the elements that rows and
    cols, the matrices of their numbers (-1 for none), hold"""
    a1, b1, a, b, t, r = links
    i, j = rows[a1, b1], cols[a, b]
    ok = (i >= 0) & (j >= 0)
    return i[ok], j[ok], t[ok], r[ok]


def _join(p, q):
    """(i, j): every pair of positions with p[i] = q[j]"""
    order = np.argsort(q, kind="stable")
    lo = np.searchsorted(q[order], p)
    num = np.searchsorted(q[order], p, side="right") - lo
    j = np.arange(np.sum(num)) + np.repeat(lo - np.cumsum(num) + num, num)
    return np.repeat(np.arange(len(p)), num), order[j]


class Coupled():
    """The system of the header for a lineshape.Lines object; trivial is
    True when it is the rate equation. gam_line and near give, for every
    driven pair, the width of its line at weak drive and the pairs that make
    up the same line."""
    def __init__(self, lines):
        self.lines = lines
        self.links = _Links(lines.rel, lines.w_n)
        self._lines()
        self._levels()
        self._two_photons()
        self.trivial = not (len(self.linkx[0]) or len(self.za)
                            or len(self.ya))
        self._clusters()
        if not self.trivial:
            self._assemble()

    # the elements ----------------------------------------------------------
    def _band(self, k):
        """The range of the frequencies k w in the window and LINK_MARGIN of
        the widths around it"""
        ln = self.lines
        m = LINK_MARGIN*np.max(ln.gam)/np.pi
        return 2.*np.pi*k*(ln.fmin - m), 2.*np.pi*k*(ln.fmax + m)

    def _lines(self):
        """rho_1: (xa, xb), the driven pairs first, and the links between
        them as (row, column, rate, r)"""
        ln, n = self.lines, self.lines.spec.dim
        links = self.links.find(*self._band(1))
        amp = np.zeros((n, n))
        amp[ln.u, ln.l] = 1.
        amp = _reached(links, amp, self.links.tol)
        idx = np.full((n, n), -1, dtype=np.int64)
        idx[ln.u, ln.l] = np.arange(ln.npairs)
        a, b = np.nonzero((amp > 0.) & (idx < 0))
        idx[a, b] = ln.npairs + np.arange(len(a))
        self.xa, self.xb = np.append(ln.u, a), np.append(ln.l, b)
        self.linkx = _between(links, idx, idx)

    def _levels(self):
        """rho_0: the coherences (za, zb) between levels that the relaxation
        and the drive do not resolve"""
        ln, rel = self.lines, self.lines.rel
        n = ln.spec.dim
        V2 = np.zeros((n, n))
        V2[ln.u, ln.l] = ln.v2
        V2 = V2 + V2.T
        rate = np.zeros(n) # out of each state, by relaxation and drive
        w = 0.5*ln.Omega**2*ln.v2/ln.gam
        np.add.at(rate, ln.u, w)
        np.add.at(rate, ln.l, w)
        rate = rate + ln.out + np.diag(rel.S)**2 # and by the dephasing
        S, aV, D = self.links.S, np.sqrt(V2), np.abs(ln.spec.D)
        def rel1(M):
            m = np.max(np.abs(M)) if M.size else 0.
            return np.abs(M)/m if m > 0. else np.zeros((n, n))
        # how strongly the two levels are reached together
        c = np.maximum(rel1(S @ S.T), rel1(S.T @ S))
        c = np.maximum(c, np.maximum(rel1(aV @ aV), rel1(D)))
        r = 0.5*(rate[:, None] + rate[None, :])*c
        r = r > LEVEL_TOL*np.abs(ln.w_n[:, None] - ln.w_n[None, :])
        self.za, self.zb = np.nonzero(np.triu(
            r & (ln.labels[:, None] == ln.labels[None, :]), 1))

    def _two_photons(self):
        """rho_2: (ya, yb), the ends of two driven lines in a row, and what
        the relaxation reaches from them"""
        ln, gam = self.lines, self.lines.rel.gam
        amp = {}
        near = np.maximum(ln.fmin - ln.f_p, ln.f_p - ln.fmax) \
            <= LINK_MARGIN*ln.gam/np.pi
        v = 0.5*ln.Omega*np.sqrt(ln.v2)
        for c in range(ln.spec.dim):
            up = np.flatnonzero((ln.l == c) & near) # c -> a
            lo = np.flatnonzero((ln.u == c) & near) # b -> c
            if not (len(up) and len(lo)): continue
            a, b = ln.u[up], ln.l[lo]
            d = ln.w_p[up][:, None] - ln.w_p[lo][None, :]
            g = np.sqrt(np.outer(ln.gam[up], ln.gam[lo]))
            r = np.outer(v[up], v[lo])/(g*np.hypot(gam[np.ix_(a, b)], d))
            for i, j in zip(*np.nonzero(r > self.links.tol)):
                k = (int(a[i]), int(b[j]))
                amp[k] = max(amp.get(k, 0.), min(r[i, j], 1.))
        n = ln.spec.dim
        y = np.zeros((n, n))
        links = [np.zeros(0, dtype=int)]*4 + [np.zeros(0)]*2
        if amp:
            k = np.array(list(amp))
            y[k[:, 0], k[:, 1]] = list(amp.values())
            links = self.links.find(*self._band(2))
            y = _reached(links, y, self.links.tol)
        self.ya, self.yb = np.nonzero(y)
        idx = np.full((n, n), -1, dtype=np.int64)
        idx[self.ya, self.yb] = np.arange(len(self.ya))
        self.linky = _between(links, idx, idx)

    # the widths ------------------------------------------------------------
    def _clusters(self):
        """gam_line[p]: the half width (rad/ns) of the line that pair p
        belongs to, at weak drive: the absorption sum_q V_q^* x_q of the
        pairs q of the same line at the frequency of p, against its area,
        sum_q |V_q|^2 y0_q (gamma_p for a pair on its own); near: the pairs
        (p, q) of one line"""
        from scipy.sparse.csgraph import connected_components
        ln = self.lines
        P, nx = ln.npairs, len(self.xa)
        self.gam_line = ln.gam.copy()
        self.near = (np.arange(P), np.arange(P))
        row, col, rate, r = self.linkx
        strong = r > CLUSTER
        if not np.any(strong): return
        lab = connected_components(sp.coo_matrix(
            (np.ones(np.count_nonzero(strong)),
             (row[strong], col[strong])), shape=(nx, nx)),
            directed=False)[1]
        gx = ln.rel.gam[self.xa, self.xb]
        wx = ln.w_n[self.xa] - ln.w_n[self.xb]
        s = np.zeros(nx, dtype=complex)
        s[:P] = ln.Vul*ln.y0
        T = sp.csr_matrix((rate, (row, col)), shape=(nx, nx))
        pn, qn = [], []
        order = np.argsort(lab, kind="stable")
        for m in np.split(order, np.flatnonzero(np.diff(lab[order])) + 1):
            p = m[m < P]
            if len(m) == 1 or len(p) == 0:
                pn.append(p)
                qn.append(p)
                continue
            # the coherences on the modes of the coupled lines
            wc = np.mean(wx[m])
            lam, U = np.linalg.eig(np.diag(gx[m] + 1j*(wx[m] - wc))
                                   - T[m][:, m].toarray())
            c = np.linalg.solve(U, s[m])
            # x[i, q], every coherence q of the group at the line p[i]
            x = (c/(lam - 1j*(wx[p] - wc)[:, None])) @ U.T
            same = np.abs(wx[p][:, None] - wx[m][None, :]) < gx[p][:, None]
            v = np.where(m < P, ln.Vul[np.minimum(m, P - 1)], 0.)
            area = np.real(np.sum(same*(np.conj(v)*s[m])[None, :], axis=1))
            peak = np.real(np.sum(same*np.conj(v)[None, :]*x, axis=1))
            with np.errstate(divide="ignore", invalid="ignore"):
                g = area/peak
            ok = np.isfinite(g) & (g > 0.) & (g < gx[p])
            self.gam_line[p[ok]] = g[ok]
            i, j = np.nonzero(same & (m < P)[None, :])
            pn.append(p[i])
            qn.append(m[j])
        self.near = np.concatenate(pn), np.concatenate(qn)

    # the linear system -----------------------------------------------------
    def _assemble(self):
        """A(w) = A0 + w A1 on the real unknowns: the N populations of
        rho_0 - rho_eq, then the real and imaginary parts of the coherences
        of rho_0, rho_1 and rho_2. A holds A0 without the block of the
        populations, which is R1 (rates.shifted_generator); A1 is the
        frequency k w of the harmonic k of each coherence (kx)"""
        ln = self.lines
        N, V, w = ln.spec.dim, np.asarray(ln.spec.V), ln.w_n
        num = [len(self.za), len(self.xa), len(self.ya)]
        ca = np.concatenate([self.za, self.xa, self.ya])
        cb = np.concatenate([self.zb, self.xb, self.yb])
        ic = N + 2*np.arange(len(ca)) # the first real index of each
        iz, ix, iy = np.split(ic, np.cumsum(num)[:2])
        self.size = N + 2*len(ca)
        self.x = slice(num[0], num[0] + num[1]) # rho_1 in the coherences
        half = -0.5j*ln.Omega
        # the drive without the elements that are rounding of a zero
        V = np.where(np.abs(V) > 1e-14*np.max(np.abs(V)), V, 0.)
        self.A = sp.csr_matrix((self.size, self.size))

        def add(r, c, coef, rreal=False, creal=False, conj=False):
            """row element r gets coef times the column element c (or its
            conjugate); r and c are first real indices"""
            r, c, coef = np.broadcast_arrays(np.asarray(r), np.asarray(c),
                                             np.asarray(coef, dtype=complex))
            ok = coef.ravel() != 0.
            r, c, coef = r.ravel()[ok], c.ravel()[ok], coef.ravel()[ok]
            sg = -1. if conj else 1.
            parts = [(r, c, coef.real)]
            if not creal: parts.append((r, c + 1, -sg*coef.imag))
            if not rreal:
                parts.append((r + 1, c, coef.imag))
                if not creal: parts.append((r + 1, c + 1, sg*coef.real))
            for a, b, v in parts:
                ok = v != 0.
                if np.any(ok): # 32 bit indices, for the memory
                    self.A = self.A + sp.csr_matrix(
                        (v[ok], (a[ok].astype(np.int32),
                                 b[ok].astype(np.int32))),
                        shape=self.A.shape)

        # the decay and the frequency of every coherence
        self.dx = -ln.rel.gam[ca, cb] - 1j*(w[ca] - w[cb])
        self.kx = np.repeat([0., 1., 2.], num)
        add(ic, ic, self.dx)
        # the relaxation. In rho_0 it couples the populations, (za, zb) and
        # (zb, za), the conjugate of the second
        za, zb = self.za, self.zb
        add(ix[self.linkx[0]], ix[self.linkx[1]], self.linkx[2])
        add(iy[self.linky[0]], iy[self.linky[1]], self.linky[2])
        if len(za):
            i, j, t = self.links.levels(za, zb)
            nz = len(za)
            first = np.concatenate([np.arange(N), iz, iz])
            for rreal in (True, False):
                for c0, c1, creal, conj in ((0, N, True, False),
                                            (N, N + nz, False, False),
                                            (N + nz, N + 2*nz, False, True)):
                    ok = ((i < N) == rreal) & (j >= c0) & (j < c1)
                    add(first[i[ok]], first[j[ok]], t[ok], rreal, creal, conj)
        # the drive, -i (Omega/2) (V rho - rho V)
        # d p_a = 2 Re half sum_c (V_ac x_ca - x_ac V_ca), each x once
        v = half*V[self.xa, self.xb]
        add(ix, self.xb, v, creal=True)
        add(ix, self.xa, -v, creal=True)
        vc = half*V[self.xb, self.xa]
        add(self.xb, ix, 2.*vc, rreal=True)
        add(self.xa, ix, -2.*vc, rreal=True)

        def commutator(target, source, conj=False):
            """the elements target = (a, b, real index) get half (V rho -
            rho V) from the elements source of rho"""
            ta, tb, ti = target
            a, b, i = source
            for left in (True, False):
                kq = _join(tb, b) if left else _join(ta, a)
                for c in range(0, len(kq[0]), 4*SLICE):
                    k, q = [x[c:c + 4*SLICE] for x in kq]
                    add(ti[k], i[q], half*V[ta[k], a[q]] if left
                        else -half*V[b[q], tb[k]], conj=conj)
        x, y = (self.xa, self.xb, ix), (self.ya, self.yb, iy)
        z = (za, zb, iz)
        commutator(x, z)
        commutator(x, (zb, za, iz), conj=True)
        commutator(z, x)
        commutator(z, (self.xb, self.xa, ix), conj=True)
        commutator(x, y)
        commutator(y, x)
        self.A.eliminate_zeros()
        self.b = np.zeros(self.size)
        rhs = -half*V[self.xa, self.xb]*(ln.p0[self.xb] - ln.p0[self.xa])
        self.b[ix], self.b[ix + 1] = rhs.real, rhs.imag
        # the readout of rho_0
        D = np.asarray(ln.spec.D)
        self.d = np.zeros(N + 2*num[0])
        self.d[:N] = ln.Ddiag
        self.d[iz], self.d[iz + 1] = 2.*D[zb, za].real, -2.*D[zb, za].imag
        self.Dx = D[self.xb, self.xa]

    def solve(self, f):
        """The solution at every frequency f (GHz), one row each"""
        ws = 2.*np.pi*np.asarray(f, dtype=float)
        ln, N = self.lines, self.lines.spec.dim
        X = np.zeros((len(ws), self.size))
        if self.size <= DENSE:
            A = self.A.toarray()
            A[:N, :N] += ln.R1
            re = np.arange(N, self.size, 2)
            for i in range(0, len(ws), BATCH):
                kw = ws[i:i + BATCH, None]*self.kx[None, :]
                M = np.repeat(A[None], len(kw), axis=0)
                M[:, re, re + 1] -= kw
                M[:, re + 1, re] += kw
                X[i:i + BATCH] = np.linalg.solve(
                    M, np.repeat(self.b[None, :, None], len(kw), axis=0)
                    )[..., 0]
            return X
        up, down = self.A[N:, :N], self.A[:N, N:]
        worst = 0.
        for i, w in enumerate(ws):
            kw = 1j*w*self.kx
            d = 1./(self.dx + kw)

            def precondition(r):
                x = np.empty(self.size)
                c = _times(d, r[N:])
                x[:N] = ln.G @ (r[:N] - down @ c)
                x[N:] = c - _times(d, up @ x[:N])
                return x

            def apply(v):
                out = self.A @ v
                out[:N] += ln.R1 @ v[:N]
                out[N:] += _times(kw, v[N:])
                return out

            X[i], res = krylov.gmres(apply, precondition, self.b)
            worst = max(worst, res)
        if worst > krylov.FLOOR:
            warnings.warn("get_esr_spectrum: the steady state is converged "
                          "only to a residual of %.1e; a weaker drive (rabi) "
                          "converges faster" % worst, RuntimeWarning,
                          stacklevel=5)
        return X

    def signal(self, f, vrf_over_vdc=0., phase=0.):
        """(dc, homodyne), as lineshape.Lines.signal"""
        from . import lineshape
        ln = self.lines
        X = self.solve(f)
        dc = X[:, :len(self.d)] @ self.d
        hom = np.zeros(len(dc))
        if vrf_over_vdc != 0.:
            N = ln.spec.dim
            x = (X[:, N::2] + 1j*X[:, N + 1::2])[:, self.x]
            unit = ln.taper_unit()[self.xa, self.xb]
            wx = ln.w_n[self.xa] - ln.w_n[self.xb]
            for i, w in enumerate(2.*np.pi*np.asarray(f, dtype=float)):
                tap = lineshape.homodyne_taper(w - wx, ln.T2, unit)
                hom[i] = vrf_over_vdc*np.real(
                    np.exp(1j*phase)*np.sum(x[i]*tap*self.Dx))
        return dc, hom
