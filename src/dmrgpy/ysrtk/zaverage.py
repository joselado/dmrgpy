"""z-averaged STM spectrum of a Kondo impurity on a superconductor, from
the discrete poles of the tangent-space Krylov (TASK) correlator.

One logarithmic Wilson mesh gives a few discrete levels per decade, so
above the gap the coherence peaks and the continuum of dI/dV are a comb of
poles. The cure of the numerical renormalization group (Bulla, Costi and
Pruschke, RMP 80, 395) is used here: several twisted meshes z (the twist
keyword of wilsonchain.star_levels), one chain and one DMRG + TASK solve
per z, and every pole broadened with the log-Gaussian kernel of
Weichselbaum and von Delft, PRL 99, 076402,

    K(x, x') = exp(-(ln(x/x')/b - b/4)^2) / (b x sqrt(pi)),   x, x' > 0,

which has unit area for any b and keeps a flat spectrum sampled on a
logarithmic mesh flat (the shift b/4 does that). Below omega0 it crosses
over to a Gaussian of width omega0, with the crossover weight
h = exp(-(ln(x'/omega0)/b)^2) for x' < omega0 read at the pole x' (the
"peak frequency" form of NRG Ljubljana), so every pole keeps exactly its
weight. The kernel is written from the paper; NRG Ljubljana's own code is
GPL-3 and is not copied.

The gap edge. A continuum pole at |w| > Delta is broadened in the
normal-state variable xi = sqrt(w^2 - Delta^2) and the density is mapped
back, A(w) = A_xi(xi) |w|/xi, the change of variables of the BCS density
of states. On a Wilson chain with uniform onsite pairing every Bogoliubov
level is exactly sqrt(e_k^2 + Delta^2) with e_k a level of the normal
chain, so this puts the log-Gaussian on the logarithmic mesh it was made
for, keeps every bit of weight outside the gap, and gives back the exact
|w|/sqrt(w^2-Delta^2) singularity from a smooth xi density.
The Gaussian part is reflected at xi = 0 so that it stays outside the gap.
With Delta = 0 the map is the identity and the kernel is the usual NRG
one on each sign of w. Poles with |w| < Delta are the subgap (YSR) poles:
they never enter the log kernel, are returned as a list, and are added to
the curve as Lorentzians of half-width delta_sub.

Normalization. The z-averaged first-site density of states of the
mean-energy mesh of wilsonchain.star_levels is rho/A_Lambda between
D Lambda^-1 and the lowest scale of the chain (A_Lambda =
ysr.lambda_factor), the same factor by which a coupling on the chain acts
weaker (ysr.lambda_factor's docstring). The spectrum of an operator
linear in f_0 is rho F(rho J, ...), so with J*A_Lambda on the chain the
continuum spectrum is A_Lambda times the chain one; zaverage_stm_spectrum
multiplies by it (continuum_norm=True). The top interval of a twisted
mean-energy mesh, [D Lambda^-z, D], is not corrected (the band-edge
artefact that the discretization of Zitko and Pruschke, PRB 79, 085106,
arXiv:0810.4765, removes; it is mesh="zp" of wilsonchain), so the
spectrum within a factor Lambda of D is not the continuum one: the scaled
curve carries A_Lambda/2 = 0.578 (Lambda=4) on each side against 0.5, the
bulk is right, and the excess sits within a factor Lambda of D and above
D (measured on the BdG chain, 20 sites, nz=1 and 4). On mesh="zp" the
z-averaged density is rho itself, the factor is 1 (kondo_chain's
fc.dos_factor, read here), and each side carries 0.500.

The gap edge on a short chain. The default omega0 of zaverage_stm_spectrum
is the last hopping of the chain, capped at the smallest xi of the
continuum poles when Delta != 0. So no continuum pole takes the Gaussian
part, the xi density vanishes at xi = 0 and the curve goes to zero at
|w| = Delta. With a larger omega0 given by hand the xi density is finite
at xi = 0 and the map imposes a 1/sqrt(|w| - Delta) divergence there:
within omega0 of the edge such a curve is not to be trusted, and a grid
point within roundoff of Delta picks up a huge value. A chain that does
not reach below Delta (fc.reaches_gap False) has no clean subgap window:
its lowest levels are strongly coupled to the impurity, and the YSR pole
can sit above Delta (measured: 1.12 Delta at 5 sites, J=0.6,
Delta=0.05), where it is broadened as continuum. zaverage_stm_spectrum
warns on such a chain. The sign of Delta is a gauge; only |Delta| is used.

Accuracy. The log-Gaussian is exact for a flat density and biased by
exp(p(p+1) b^2/4) where the density in xi goes locally as xi^p. At J = 0
the xi density is flat, and the z average of the BdG chain (Lambda=4, 20
sites) is the BCS density of states to 4e-6 at nz=4, b=0.4, 1.2e-3 at
nz=2, b=0.6 and 1.2e-2 at nz=1, b=1.0, from the resolution of the chain
up to D/Lambda. With a bound state inside the gap the density at the
impurity vanishes as sqrt(w - Delta) at the edge, p = 2, and there the
broadened curve is high by exp(3 b^2/2): 1.27 at b=0.4, 1.035 at b=0.15
(measured on a classical spin against the Shiba formula, 1.270, 1.034).
So b=0.4 with nz=4 is the choice for the continuum, and b of 0.15 with
nz of 16 when the shape within about 5% of Delta above the edge matters.

The TASK side. A Krylov space of nkry vectors resolves the lowest
excitations only to about their bandwidth over nkry^2, while the Wilson
levels near the gap edge, and near w = 0 in the normal state, are spaced
logarithmically far below that; the poles there are merged into a few
Ritz poles that carry the right total weight at shifted energies. At J = 0
on 20 sites (Delta = 1e-3, maxm=128) the density for xi in [Delta/10,
Delta] was off the BdG one of the same chain by up to 80% at nkry=100 and
by 4e-4 at nkry=300 (maxm=256 changed nothing). With rho J = 0.15 at
Delta = 1e-3, one mesh gave the same curve at nkry=300 and 600 from
w = 1.3 Delta up (to 3e-3), and a different one below 1.2 Delta. In the
normal state (Delta = 0, 21 sites, nkry=300) the lowest pole of each mesh
sat at 4e-5 to 6e-5, T_K/10, with the weight of everything below, so the
Kondo resonance below about T_K/3 is not resolved by this route.
nkry=300 is the default here; the cost grows linearly with it.

The ground state. Every tunneling vertex changes the fermion parity, and
near the singlet-doublet transition a plain DMRG solve can stop at a
mixture of the two parities, which gives an elastic weight and a split,
shifted subgap pole. parity=True (stm_poles, zaverage_stm_spectrum) takes
the poles on the ground state solved inside its parity sector instead
(ysrtk/paritystate.py, with the measurements), and parity="auto", the
default, does so only when two vevs on the plain state show a mixture. At J = 0 the
composite vertex leaves the one-site tangent space of the product ground
state, so TASK finds none of its spin-flip weight; stm_poles warns when
more than half of the weight is missing.

What was checked (tests/test_ysr_zaverage.py): the kernel's weight and
flatness, the gap map, the BdG poles of the chain against the TASK poles
of the many-body chain at J = 0, the z average of the BdG chain against
the BCS density of states and of a classical spin against the Shiba
formula, and the subgap pole against ysr.subgap_energies.
"""

import numpy as np

from .. import wilsonchain


def twists(nz):
    """The nz twists z_k = k/nz, k = 0..nz-1 (z = 0 is the plain mesh)."""
    if isinstance(nz, bool) or not isinstance(nz, (int, np.integer)) or nz < 1:
        raise ValueError("nz must be a positive integer, got %r" % (nz,))
    return np.arange(nz)/float(nz)


def log_gaussian(x, xp, b):
    """The log-Gaussian kernel K(x, x') of the module docstring, for x and
    x' positive (arrays broadcast)."""
    x = np.asarray(x, dtype=float)
    return (np.exp(-(np.log(x/xp)/b - b/4.0)**2)
            /(b*x*np.sqrt(np.pi)))


def crossover(xp, b, omega0):
    """h of the module docstring at the poles xp >= 0: 1 at or above
    omega0, exp(-(ln(xp/omega0)/b)^2) below, b one width or one per pole.
    It is the expression of _half_line_kernel and _pole_windows; a change
    goes into the three (nrgspectral.spin_curve reads it for the Gaussian
    part of a commutator)."""
    xp = np.asarray(xp, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(xp >= omega0, 1.0,
                        np.exp(-(np.log(np.maximum(xp, 1e-300)/omega0)
                                 /b)**2))


def _half_line_kernel(xg, xp, b, omega0):
    """K = h lg + (1 - h) gauss of the module docstring at the points xg
    (a column) and the poles xp, formed column by column class: h == 1
    (the poles at or above omega0) takes lg alone and h == 0 (far below
    omega0) gauss alone, the entries of the full form bit for bit, since
    the other part is finite and multiplied by an exact zero. One width
    b for all poles, in a small sum; _half_line_density takes
    _window_half_line_density in a large one, and with one width per pole
    _sparse_half_line_density."""
    with np.errstate(divide="ignore"):
        h = np.where(xp >= omega0, 1.0,
                     np.exp(-(np.log(np.maximum(xp, 1e-300)/omega0)/b)**2))
    one, zero = h == 1.0, h == 0.0
    mid = ~(one | zero)
    K = np.empty((xg.shape[0], len(xp)))

    def gauss(p):
        g = (np.exp(-((xg - p)/omega0)**2) + np.exp(-((xg + p)/omega0)**2))
        return g/(omega0*np.sqrt(np.pi))

    def lg(p):
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            return np.where(p > 0.0, log_gaussian(xg, np.maximum(p, 1e-300),
                                                  b), 0.0)
    if np.any(one):
        K[:, one] = lg(xp[one])
    if np.any(zero):
        K[:, zero] = gauss(xp[zero])
    if np.any(mid):
        hm = h[mid]
        K[:, mid] = hm*lg(xp[mid]) + (1.0 - hm)*gauss(xp[mid])
    return K


KERNEL_CUT = 8.0 # with one width per pole, and in a large sum with one
# width for all, a pole is summed only within KERNEL_CUT of its widths (the
# log-Gaussian in ln x, the Gaussian in x), where the kernel is above
# exp(-KERNEL_CUT^2) of its peak
SPARSE_ENTRIES = 1 << 22 # entries of the kernel per chunk of poles
NUMBA_ENTRIES = 1 << 16 # a sum of at least this many entries runs as a
# numba loop of sparsekernel, a smaller one on NumPy. With one width for
# all the poles the entries are the points times the poles. The value follows
# the calls of thermal_didv, which cut the grid into pieces: 99.5% of the
# entries of a default T > 0 call are in calls above 2^16, 57% above 2^20.
# A process that makes only small calls stays on NumPy; one that makes a
# call above it pays the load of the compiled loop once (0.17 s from the
# disk cache on d22, 0.5 s when it compiles)


def _half_line_density(x, xp, wp, b, omega0):
    """Density on x > 0 of the poles xp >= 0 with weights wp, one weight
    per pole (shape (n,)) or one column of weights per curve (shape
    (n, m), the curves of several sets of weights on the same poles from
    one kernel; the result is then (len(x), m)). b: one width, or one per
    pole; with one per pole each pole is summed over the points within
    KERNEL_CUT of its widths only (_sparse_half_line_density), and with
    one width too at NUMBA_ENTRIES points times poles or more
    (_window_half_line_density)."""
    x = np.asarray(x, dtype=float)
    wp = np.asarray(wp, dtype=float)
    out = np.zeros((len(x),) + wp.shape[1:])
    if len(xp) == 0:
        return out
    xp = np.asarray(xp, dtype=float)
    good = x > 0.0
    if np.ndim(b) > 0:
        out[good] = _sparse_half_line_density(x[good], xp, wp,
                                              np.asarray(b, dtype=float),
                                              omega0)
        return out
    if len(x)*len(xp) >= NUMBA_ENTRIES:
        out[good] = _window_half_line_density(x[good], xp, wp, float(b),
                                              omega0)
        return out
    K = _half_line_kernel(x[good][:, None], xp, b, omega0)
    out[good] = K @ wp
    return out


def _pole_windows(xs, xp, b, omega0):
    """(h, i0, cnt) of the poles xp with the widths b, one per pole, on the
    sorted points xs: the crossover weight h of each pole, and the
    points xs[i0:i0 + cnt] where its kernel is above exp(-KERNEL_CUT^2) of
    its peak, the log-Gaussian part where |ln(x/xp)/b - b/4| < KERNEL_CUT
    and the Gaussian part (h < 1) where |x - xp| < KERNEL_CUT omega0."""
    c = KERNEL_CUT
    with np.errstate(divide="ignore"):
        h = np.where(xp >= omega0, 1.0,
                     np.exp(-(np.log(np.maximum(xp, 1e-300)/omega0)/b)**2))
    lo = np.full(len(xp), np.inf)
    hi = np.full(len(xp), -np.inf)
    lgp = (h > 0.0) & (xp > 0.0)
    lo[lgp] = xp[lgp]*np.exp(b[lgp]*(b[lgp]/4.0 - c))
    hi[lgp] = xp[lgp]*np.exp(b[lgp]*(b[lgp]/4.0 + c))
    gp = h < 1.0
    lo[gp] = np.minimum(lo[gp], xp[gp] - c*omega0)
    hi[gp] = np.maximum(hi[gp], xp[gp] + c*omega0)
    i0 = np.searchsorted(xs, lo, side="left")
    i1 = np.searchsorted(xs, hi, side="right")
    return h, i0, np.maximum(i1 - i0, 0)


def _window_half_line_density(x, xp, wp, b, omega0):
    """_half_line_density with one width b for all the poles, summed pole
    by pole over its window (_pole_windows) by the numba loop window_sum
    of sparsekernel, with ln(x/xp) from the logarithms of the points and
    of the poles. It is the sum of _half_line_kernel to rounding."""
    from .sparsekernel import window_sum
    order = np.argsort(x, kind="stable")
    xs = x[order]
    xp = np.ascontiguousarray(xp, dtype=float)
    bk = np.full(len(xp), b)
    h, i0, cnt = _pole_windows(xs, xp, bk, omega0)
    W = np.ascontiguousarray(wp if wp.ndim == 2 else wp[:, None], dtype=float)
    acc = np.zeros((len(xs), W.shape[1]))
    window_sum(xs, np.log(xs), 1.0/xs, xp, np.log(np.maximum(xp, 1e-300)),
               bk, h, W, i0.astype(np.int64), (i0 + cnt).astype(np.int64),
               float(omega0), acc)
    res = np.empty_like(acc)
    res[order] = acc
    return res if wp.ndim == 2 else res[:, 0]


def _sparse_half_line_density(x, xp, wp, b, omega0, numba=None):
    """_half_line_density with one width per pole, summed pole by pole
    over the points x where its kernel is above exp(-KERNEL_CUT^2) of its
    peak (_pole_windows). The entries are those of _half_line_kernel.
    numba (None: at NUMBA_ENTRIES entries or more) sums them with the loop
    of sparsekernel, which makes the same operations in the same order
    without building the list of entries; False is the NumPy route."""
    order = np.argsort(x, kind="stable")
    xs = x[order]
    h, i0, cnt = _pole_windows(xs, xp, b, omega0)
    W = wp if wp.ndim == 2 else wp[:, None]
    acc = np.zeros((len(xs), W.shape[1]))
    norm = 1.0/(omega0*np.sqrt(np.pi))
    if numba is None:
        numba = int(np.sum(cnt)) >= NUMBA_ENTRIES
    start = len(xp) if numba else 0 # the loop below is the NumPy route
    if numba:
        from .sparsekernel import sparse_sum
        sparse_sum(xs, np.ascontiguousarray(xp, dtype=float),
                   np.ascontiguousarray(b, dtype=float),
                   np.ascontiguousarray(h, dtype=float),
                   np.ascontiguousarray(W, dtype=float),
                   i0.astype(np.int64), cnt.astype(np.int64), float(omega0),
                   float(norm), float(np.sqrt(np.pi)), SPARSE_ENTRIES, acc)
    while start < len(xp):
        tot = np.cumsum(cnt[start:])
        stop = start + max(1, int(np.searchsorted(tot, SPARSE_ENTRIES,
                                                  side="right")))
        k = np.arange(start, stop)
        n = cnt[k]
        if np.sum(n):
            cols = np.repeat(k, n)
            first = np.repeat(np.cumsum(n) - n, n)
            rows = np.repeat(i0[k], n) + np.arange(len(cols)) - first
            xg, p, bk, hk = xs[rows], xp[cols], b[cols], h[cols]
            K = np.zeros(len(cols))
            with np.errstate(divide="ignore", invalid="ignore",
                             over="ignore"):
                on = (hk > 0.0) & (p > 0.0)
                K[on] = hk[on]*np.exp(-(np.log(xg[on]/p[on])/bk[on]
                                        - bk[on]/4.0)**2)/(
                    bk[on]*xg[on]*np.sqrt(np.pi))
                g = hk < 1.0
                K[g] += (1.0 - hk[g])*norm*(np.exp(-((xg[g] - p[g])/omega0)**2)
                                            + np.exp(-((xg[g] + p[g])
                                                       /omega0)**2))
            for j in range(W.shape[1]):
                acc[:, j] += np.bincount(rows, weights=K*W[cols, j],
                                         minlength=len(xs))
        start = stop
    res = np.empty_like(acc)
    res[order] = acc
    return res if wp.ndim == 2 else res[:, 0]


def _default_omega0(omega, gap, t_last):
    """omega0 for one chain: its last hopping |t_last|, its energy
    resolution, capped at gap != 0 by the smallest xi of the continuum
    poles, so that no continuum pole takes the Gaussian part and the
    density vanishes at the gap edge (module docstring)."""
    w0 = abs(t_last)
    gap = abs(float(gap))
    if gap > 0.0:
        omega = np.abs(np.asarray(omega, dtype=float))
        xi = np.sqrt(omega[omega > gap]**2 - gap*gap)
        xi = xi[xi > 0.0]
        if len(xi):
            w0 = min(w0, float(np.min(xi)))
    return w0


def broaden_poles(es, omega, weight, b=0.4, omega0=None, gap=0.0,
                  delta_sub=None):
    """Density at the energies es of the poles omega with real weights
    weight, by the kernel of the module docstring.

    gap is the BCS gap Delta (only |gap| is used): poles with |omega| > gap are broadened in
    xi = sqrt(omega^2 - gap^2) and mapped back, poles with |omega| <= gap
    (subgap) are added as Lorentzians of half-width delta_sub (left out
    if delta_sub is None). b is the width of the log-Gaussian, one for
    all poles or one per pole (adaptive broadening, nrgspectral
    adaptive_widths), the width of a pole entering its crossover too.
    omega0 is the energy, in the xi variable, below
    which the log-Gaussian becomes a Gaussian of width omega0 (default
    the smallest |xi| of the continuum poles). weight may also be a
    matrix with one column per set of weights on the same poles (then A
    has one column per set, from one kernel). Returns (A, subgap), with
    subgap a dict of the subgap poles ("omega", "weight")."""
    es = np.asarray(es, dtype=float)
    omega = np.asarray(omega, dtype=float)
    weight = np.asarray(weight, dtype=float)
    per_pole = np.ndim(b) > 0
    if per_pole:
        b = np.asarray(b, dtype=float)
        if b.shape != omega.shape:
            raise ValueError("b needs one width per pole, %d, got shape %r"
                             % (len(omega), b.shape))
        if not np.all(b > 0.0):
            raise ValueError("every width b must be positive")
    elif b <= 0.0:
        raise ValueError("b must be positive, got %r" % (b,))
    gap = abs(float(gap)) # the sign of Delta is a gauge
    sub = np.abs(omega) <= gap if gap > 0.0 else np.zeros(len(omega), bool)
    cont = ~sub
    xi = np.sqrt(np.maximum(omega[cont]**2 - gap*gap, 0.0))
    if omega0 is None:
        pos = xi[xi > 0.0]
        omega0 = np.min(pos) if len(pos) else 1e-12
    A = np.zeros((len(es),) + weight.shape[1:])
    xe = np.sqrt(np.maximum(es*es - gap*gap, 0.0))
    oc, wc = omega[cont], weight[cont]
    bc = b[cont] if per_pole else b
    zero = oc == 0.0 # only at gap = 0: half of such a pole goes to each side
    for sign in (1.0, -1.0):
        out = sign*es > gap
        if not np.any(out):
            continue
        on = sign*oc > 0.0
        xs = np.concatenate([xi[on], xi[zero]])
        ws = np.concatenate([wc[on], 0.5*wc[zero]])
        bs = np.concatenate([bc[on], bc[zero]]) if per_pole else b
        dens = _half_line_density(xe[out], xs, ws, bs, omega0)
        if gap > 0.0: # back from xi to w, the BCS change of variables
            col = (slice(None),) + (None,)*(dens.ndim - 1)
            dens = dens*np.abs(es[out])[col]/np.maximum(xe[out], 1e-300)[col]
        A[out] = A[out] + dens
    at0 = es == 0.0
    if gap == 0.0 and np.any(at0): # w = 0 is on neither side: the mean of
        # the limits from both (it was 0, a hole at zero bias)
        side = broaden_poles(np.array([1e-150, -1e-150]), omega, weight,
                             b=b, omega0=omega0)[0]
        A[at0] = 0.5*(side[0] + side[1])
    subgap = dict(omega=omega[sub], weight=weight[sub])
    if delta_sub is not None and np.any(sub):
        lor = delta_sub/(np.pi*((es[:, None] - omega[sub][None, :])**2
                                + delta_sub**2))
        A = A + lor @ weight[sub]
    return A, subgap


def bdg_poles(eps, t, Delta, site=0):
    """Poles and weights of the spin-up local density of states of site
    site of a chain with onsite energies eps, hoppings t and onsite
    pairing Delta (a number, or one value per site), from its
    Bogoliubov-de Gennes matrix in the Nambu basis (f_up, f_dn^dag): one
    pole at every eigenvalue E, with weight |u_site(E)|^2, electron-like
    for E > 0 and hole-like for E < 0.
    The weights add up to 1."""
    n = len(eps)
    h = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    P = np.diag(np.broadcast_to(np.asarray(Delta, dtype=float), (n,)))
    H = np.block([[h, P], [P, -h]])
    E, V = np.linalg.eigh(H)
    return E, np.abs(V[site, :])**2


def bdg_chain_dos(es, n, Delta, Lambda=4.0, D=1.0, nz=4, b=0.4, omega0=None,
                  continuum_norm=True, mesh="mean"):
    """z-averaged, broadened local density of states per spin of the
    first site of the n-site Wilson chain of a BCS band, from the BdG
    poles: the single-particle reference of zaverage_stm_spectrum at J=0
    (where dI/dV is U^2/2 times this). With continuum_norm it is
    multiplied by A_Lambda on the default mesh (by 1 on mesh="zp"), so it
    stands for the continuum rho(w) = |w|/sqrt(w^2-Delta^2)/(2D)."""
    from ..ysr import lambda_factor
    A = np.zeros(len(es))
    for z in twists(nz):
        eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-D, D), z=z,
                                          mesh=mesh)
        w, wt = bdg_poles(eps, t, Delta)
        w0 = omega0
        if w0 is None:
            w0 = _default_omega0(w, Delta, t[-1] if len(t) else D)
        A = A + broaden_poles(es, w, wt, b=b, omega0=w0, gap=Delta)[0]
    A = A/nz
    if continuum_norm and mesh == "mean":
        A = A*lambda_factor(Lambda)
    return A


# Adaptive broadening of TASK poles (docs/adaptive_broadening_plan.md, "The
# TASK side" and "Phase 4, measured")
POLE_ROUNDING = 1e-13 # the rounding of a pole energy, in units of the
# largest |w| of the poles: an eigenvalue of the projected matrix, whose
# entries are of the order of the band
XI_SENS_TOL = 1e-2 # r in xi is taken where the rounding of xi^2 = w^2 -
# gap^2 is below this share of it, and r = 1 (a pole that follows the mesh,
# as every pole at the gap edge does) elsewhere
TASK_RULES = ("gate", "floor", "pure") # the width rules of TASK poles
TASK_RULE = "gate" # the rule every route takes (task_sensitivity); the
# other two are there for the measurement of "Phase 4, measured"
GATE_WIDTHS = 5.0 # the gate passes a TASK pole whose Ritz residual is
# below this many of its adaptive widths, res < GATE_WIDTHS b_k x: the
# residual is the energy spread of a Ritz vector, of the size of the band
# and not of the pole, and at one width the gate held the Zeeman step of
# TASK alone at the fixed curve up to nkry 300 ("Phase 4, measured")
EDGE_HOPPINGS = 1.0 # no TASK pole at or above this many times the largest
# hopping of the Wilson chain of the head (or of the whole chain, TASK
# alone) is narrowed (task_sensitivity, edge=): the lines there are groups
# of levels the Krylov space has not resolved, whose signed slopes cancel
# (a Ritz pole at -0.842 with r = 0.036 where its two members have 0.125
# and 0.150), drawn 2 to 3 times too tall, and their residual (1.5 to 3.6
# widths) overlaps that of the right Zeeman poles (2.3 to 3.5), so no
# bound of the gate separates them. 0.7 to 1.0 give the same windows, 1.4
# already fails ("Phase 4, measured")


def pole_sensitivity(omega, slope, gap=0.0, residual=None):
    """The sensitivity r of every pole to the twist, in the variable of
    the kernel of broaden_poles: |dw/dx|/|w| at gap 0, and in xi =
    sqrt(w^2 - gap^2) above the gap, r = |d ln xi/dx| = |w dw/dx|/xi^2;
    x = z ln(Lambda), so r = 1 for a pole that follows the mesh. A subgap
    pole (a Lorentzian of broaden_poles), a pole at w = 0 and a pole whose
    slope is not a number (a Ritz vector of no weight, whose slope TASK
    does not form) take r = 1.

    xi^2 is formed as (|w| - gap)(|w| + gap), whose error is that of
    |w| - gap: 2|w| dw, with dw the error of the pole energy, the larger
    of its rounding, POLE_ROUNDING max|w|, and of its Ritz residual
    (residual, None for poles with none: the residual bounds the distance
    of a Ritz energy to an eigenvalue of the projected matrix). Where
    2|w| dw is above XI_SENS_TOL xi^2 the pole sits on the gap edge closer
    than its energy is known (phase 0 lost 9e-7 of r there on BdG levels
    at xi = 1e-5 Delta from rounding alone, and TASK on 16 sites at maxm
    64 put the two deepest poles 1.8e-6 and 7.9e-7 off, at 2.1e-6 and
    4.6e-5 above the gap, with r 0.779 and 1.133 for 1), and it takes
    r = 1, which is right at the edge, where every pole follows the mesh
    in xi (0.86 to 1.24 measured, "Phase 0, measured"). Returns (r,
    unresolved), the number of poles set to 1 that way."""
    w = np.abs(np.asarray(omega, dtype=float))
    sl = np.abs(np.asarray(slope, dtype=float))
    gap = abs(float(gap))
    r = np.ones(len(w))
    if len(w) == 0:
        return r, 0
    fin = np.isfinite(sl)
    if gap == 0.0:
        on = (w > 0.0) & fin
        r[on] = sl[on]/w[on]
        return r, 0
    xi2 = (w - gap)*(w + gap)
    dw = np.full(len(w), POLE_ROUNDING*float(np.max(w)))
    if residual is not None:
        res = np.abs(np.asarray(residual, dtype=float))
        dw = np.maximum(dw, np.where(np.isfinite(res), res, np.inf))
    cont = (w > gap) & fin
    ok = cont & (xi2 > 2.0*w*dw/XI_SENS_TOL)
    r[ok] = w[ok]*sl[ok]/xi2[ok]
    return r, int(np.sum(cont & ~ok))


def task_sensitivity(omega, sens, residual, b, omega0, gap=0.0, b_min=None,
                     rule=None, edge=None):
    """The sensitivity each TASK pole is broadened with, from its own r
    (sens, of pole_sensitivity) and the residual of its Ritz vector, at
    the width b of a pole that follows the mesh. A Ritz energy w with
    residual res has an eigenvalue within res of it, so in the variable x
    of the kernel (|w|, or xi above a gap) its place is known to
    res |w|/x. rule:

    - "gate" (the default, the author's pick of 2026-12-19, with the
      bound of 2026-12-20): a pole whose residual is below GATE_WIDTHS
      of its adaptive widths, GATE_WIDTHS b_k x with b_k of
      nrgspectral.adaptive_widths at r, takes r; every other pole keeps
      r = 1, the width b. The residual is the energy spread of the Ritz
      vector, which scales with the band and not with the pole, so a
      bound of one width held most of the pinned weight at b until the
      Krylov space was far larger than the curve needs.
    - "floor": the width is at least the residual, r -> max(r, res/(b x)),
      at most 1 for a pole with r < 1.
    - "pure": r as it is, whatever the residual.

    rule=None takes TASK_RULE, "gate". The gate does not smooth a Krylov step by its residual: a pole that
    fails it keeps the fixed width it had without adaptive broadening.
    Subgap poles (|w| <= gap) take 1. edge (None by default: none), after
    the rule, gives r = 1 to every pole with |w| at or above it, of every
    kind passed: EDGE_HOPPINGS times the largest hopping of the Wilson
    chain, where TASK has not resolved its groups of levels. Returns the
    array of sens."""
    from .. import nrgspectral
    if rule is None:
        rule = TASK_RULE
    if rule not in TASK_RULES:
        raise ValueError("rule must be one of %s, got %r" % (TASK_RULES,
                                                             rule))
    if b_min is None:
        b_min = nrgspectral.B_MIN
    w = np.abs(np.asarray(omega, dtype=float))
    r = np.asarray(sens, dtype=float)
    res = np.abs(np.asarray(residual, dtype=float))
    gap = abs(float(gap))
    x = np.sqrt(np.maximum((w - gap)*(w + gap), 0.0)) if gap > 0.0 else w
    out = np.ones(len(w))
    on = (x > 0.0) & (w > gap)
    if not np.any(on):
        return out
    rx = res[on]*w[on]/x[on] # the residual in the variable of the kernel
    if rule == "pure":
        out[on] = r[on]
    elif rule == "floor":
        lo = np.minimum(1.0, rx/(b*x[on]))
        out[on] = np.where(r[on] >= 1.0, r[on], np.maximum(r[on], lo))
    else:
        bk = nrgspectral.adaptive_widths(b, r[on], x[on], omega0, b_min)
        out[on] = np.where(rx < GATE_WIDTHS*bk*x[on], r[on], 1.0)
    if edge is not None:
        out = np.where(w < edge, out, 1.0)
    return out


def stm_poles(fc, imp=None, site=None, U=0.0, nkry=300, operators=None,
              parity="auto", pad_bonds=None, expand_bonds=None,
              expand_rounds=1, width=None, variance=None, slopes=False):
    """Discrete poles of dI/dV, A(w) of ysr.py's module docstring, from
    taskdmrg.get_poles: the electron part (X, X^dag) at +omega and the
    hole part (X^dag, X) at -omega, summed over the tip spin. imp and
    site are those of ysr.tunneling_operators (its defaults if None).
    operators replaces the tunneling vertices X_sigma^dag by a list of
    other creation-like operators (for instance [fc.Cdagup[1]] for the
    local density of states of spin up); U is then not used, and a
    nonzero U raises (fold it into the operators).

    Returns a dict with "omega", "weight" (real), "missing_weight", the
    sum of |missing_weight| of get_poles over the correlators (the weight
    the one-site tangent space dropped), and "elastic", the sum of the
    elastic weights |<X^dag><X>|. Every X changes the fermion parity, so
    the elastic weight vanishes on a ground state of definite parity and
    is left out of the poles; a nonzero one means that DMRG stopped at a
    mixture of the singlet and the doublet (measured: 5.5e-6 with
    <(S^z_tot)^2> = 1.8e-4 at maxm=48, nsweeps=15 on 10 sites), and a
    RuntimeWarning says so above 1e-6 of the total weight.

    With parity=True the poles are taken on the ground state solved
    inside its parity sector, paritystate.parity_ground_state(fc), so the
    mixture cannot appear; the result then also holds "parity", the info
    of parity_ground_state (sector energies, Sz_ground). fc itself is not
    solved then. With parity="auto", the default, fc is solved as with
    False and probed
    first (paritystate.auto_parity_state: two vevs per vertex, no
    correlator), and only when its elastic weight is above 1e-6 of the sum
    rule <X X^dag + X^dag X>, the threshold of the warning below, are the
    poles taken on the parity state as with True; the result then holds
    "parity_probe" (elastic, total, tripped, E0_plain), and "parity" only
    on a trip. parity takes False, True or "auto", nothing else. At
    J = 0 the ground state is a product state, the
    one-site tangent space misses X|GS> of the composite vertex, and TASK
    returns an empty spectrum with all of the weight missing; a
    RuntimeWarning says so when the missing weight is more than half of
    the total. pad_bonds (None, an int or "full") pads the bonds of the
    state before the TASK recursion, which enlarges the tangent space
    (taskdmrg.get_poles): "full" recovers the whole weight on a short
    chain at J = 0, and the spectrum of exact diagonalization on a
    promoted sector state of a degenerate pair, whose bonds are too small
    at the cutoff of the chain. On a long chain an int below the
    structural bound slowed the Krylov convergence of the subgap pole
    (pyitensor/task.py), so leave it None there. expand_bonds and
    expand_rounds go to taskdmrg.get_poles: they add to every bond at most
    expand_bonds directions taken from the part of X|GS> and H X|GS> the
    tangent space drops, which gives the spectrum of exact diagonalization
    on the promoted sector state, and with expand_rounds=2 on the product
    state at J = 0. They do not speed up the Krylov convergence of a pole
    on a long chain.

    The poles are checked as in taskdmrg.dynamical_correlator: the
    two-site variance is computed for the poles whose line carries more
    than taskdmrg.POLE_SHARE of the weight of the largest line (in its
    own correlator), and a TaskPoleWarning is raised once when a line
    above that share of the largest line of all four correlators has
    sqrt(variance) above taskdmrg.POLE_SPREAD times the width it is read
    at. width is a number or a function of omega; None takes the width
    of the log-Gaussian of broaden_poles at its default b=0.4, that is
    max(0.4 |omega|, omega0) with omega0 of _default_omega0 (the last
    hopping fc.t_last, capped by the continuum at a gap). The result
    then also holds "variance" (NaN for the poles that were not checked)
    and "loose_poles", the flagged lines. variance=True computes it for
    every pole, False for none, and then nothing is checked; with an int
    pad_bonds it is not checked, since the padding inflates it.

    slopes=True also returns "slope", dw/dx of every pole (x = z
    ln(Lambda), the shift of the mesh), the Hellmann-Feynman derivative of
    the Ritz energy with dH/dx summed over the Wilson chains of fc
    (nrgmps.bath_derivative: the chain must store its wilson_params, which
    the builders store only when every bath is one chain at one twist),
    with the sign of the pole (a hole pole at -w
    moves as -dw/dx), "residual", the residual norm of its Ritz vector, and
    "slope_seconds", the time the slopes took, next to "krylov_seconds",
    that of the Lanczos runs (taskdmrg.get_poles, derivative=). zaverage_stm_spectrum(adaptive=True) reads them."""
    import warnings
    from .. import taskdmrg
    from ..ysr import tunneling_operators, refuse_dmrg_on_paired_leads
    from ..ysr import bath_task_guard, check_missing_weight, stm_twins
    refuse_dmrg_on_paired_leads(fc, where="stm_poles")
    from ..pyitensor.task import check_rounds_without_curve
    check_rounds_without_curve(expand_rounds, "stm_poles")
    if variance not in (None, True, False):
        raise ValueError("stm_poles: variance must be None, True or False, "
                         "got %r" % (variance,))
    checked = variance is not False and not taskdmrg._int_pad(pad_bonds)
    width_of = _pole_width(fc, width) # checked before any solve
    check = pad_bonds != "full" and bath_task_guard(
        fc, imp, expand_bonds is None, "stm_poles")
    if operators is not None and U != 0.0:
        raise ValueError("stm_poles: U is used only to build the tunneling "
            "vertices; with operators given, fold U into them")
    from . import paritystate
    parity = paritystate.check_parity(parity)
    where = {k: v for k, v in (("imp", imp), ("site", site)) if v is not None}
    pinfo, probe = None, None
    if parity == "auto": # the plain solve, and the sectors only on a mixture
        ops = operators if operators is not None else \
            tunneling_operators(fc, U=U, **where)
        fc, pinfo, probe = paritystate.auto_parity_state(fc, ops)
    elif parity:
        fc, pinfo = paritystate.parity_ground_state(fc)
    twins = {} # the correlators that a symmetry makes equal run once
    if operators is None:
        operators = tunneling_operators(fc, U=U, **where)
        if pad_bonds is None and expand_bonds is None:
            twins = stm_twins(fc, operators, U=U)
    derivative = None
    if slopes:
        from .. import nrgmps
        # dH/dx sums the derivative of every Wilson chain of fc: with only
        # the first, two baths gave a W-mean r of 0.339 for 0.454
        derivative = nrgmps.bath_derivative(fc)
        if derivative is None:
            raise ValueError("stm_poles: slopes=True needs the derivatives "
                             "of the Wilson chain, which a chain given by "
                             "hand (wilson=) does not store")
    if variance is None:
        variance = False if not checked or pad_bonds == "full" else (
            lambda w, x: taskdmrg.checked_poles(
                w, x, taskdmrg.weight_shares(w, x, width_of(w)), width_of(w)))
    om, wt, var, missing, elastic, rule = [], [], [], 0.0, 0.0, 0.0
    sl, res, seconds, kseconds = [], [], 0.0, 0.0
    scale = 0.0 # operator_scale of the vertices, for the floor of the check
    extra = {} if derivative is None else dict(derivative=derivative)
    done = {}
    for s, X in enumerate(operators):
        Xd = X.get_dagger()
        for kind, pair, sign in (("e", (Xd, X), 1.0), ("h", (X, Xd), -1.0)):
            key = twins.get((s, kind), (s, kind))
            if key not in done:
                done[key] = taskdmrg.get_poles(
                    fc, name=pair, nkry=nkry, variance=variance,
                    pad_bonds=pad_bonds, expand_bonds=expand_bonds,
                    expand_rounds=expand_rounds, **extra)
                if derivative is not None: # the time of the runs made
                    seconds += done[key]["slope_seconds"]
                    kseconds += done[key]["krylov_seconds"]
            p = done[key]
            if derivative is not None:
                sl.append(sign*np.asarray(p["slope"], float))
                res.append(np.asarray(p["residual"], float))
            om.append(sign*np.asarray(p["omega"], float))
            wt.append(np.real(p["weight"]))
            scale = max(scale, p["scale"])
            var.append(np.full(len(p["omega"]), np.nan)
                       if p["variance"] is None
                       else np.real(np.asarray(p["variance"], complex)))
            missing += abs(p["missing_weight"])
            elastic += abs(p["elastic"])
            rule += abs(p["missing_weight"] + p["elastic"]
                        + complex(np.sum(p["weight"])))
    if check: # several Kondo baths, as in ysr.get_stm_spectrum
        check_missing_weight(missing, rule, "stm_poles")
    om, wt, var = np.concatenate(om), np.concatenate(wt), np.concatenate(var)
    loose = None
    if checked and variance is not False:
        wd = width_of(om)
        loose = taskdmrg.loose_poles(om, wt, var,
                                     taskdmrg.weight_shares(om, wt, wd), wd,
                                     floor=taskdmrg.WEIGHT_FLOOR*scale)
        taskdmrg.warn_loose_poles(loose, "stm_poles", width_name="the "
            "half-width of the log-Gaussian kernel, or width=")
    if elastic > 1e-6*max(np.sum(np.abs(wt)), 1e-300):
        warnings.warn("stm_poles: elastic weight %.3g, but a tunneling "
            "vertex changes the fermion parity, so the ground state is a "
            "mixture of the two parities (DMRG not converged near the "
            "singlet-doublet degeneracy); pass parity=True to solve the "
            "ground state inside its parity sector, or raise nsweeps"
            % elastic,
            RuntimeWarning, stacklevel=2)
    if missing > 0.5*(missing + np.sum(np.abs(wt))):
        warnings.warn("stm_poles: the TASK poles miss %.3g of the weight "
            "(%.3g found). The part of X|GS> outside the one-site tangent "
            "space is dropped, which is all of it for the composite vertex "
            "on a product ground state (J = 0). Use expand_bonds=4 with "
            "expand_rounds=2, or pad_bonds=\"full\" or mode=\"ED\" on a "
            "short chain, or zaverage.bdg_chain_dos for the local density "
            "of states"
            % (missing, np.sum(np.abs(wt))), RuntimeWarning, stacklevel=2)
    out = dict(omega=om, weight=wt, missing_weight=missing, elastic=elastic,
               variance=var, loose_poles=loose)
    if derivative is not None:
        out.update(slope=np.concatenate(sl), residual=np.concatenate(res),
                   slope_seconds=seconds, krylov_seconds=kseconds)
    if pinfo is not None:
        out["parity"] = pinfo
    if probe is not None:
        out["parity_probe"] = probe
    return out


def _pole_width(fc, width, b=0.4, omega0=None, gap=None, delta_sub=None):
    """The width each pole of stm_poles is read at, as a function of the
    pole energies: width itself (a number or a function), or the
    half-width of the kernel of broaden_poles, max(b |omega|, omega0),
    omega0 from _default_omega0 when None, and delta_sub for a subgap
    pole when it is given."""
    if width is not None:
        if callable(width):
            return lambda w: np.broadcast_to(
                np.asarray(width(np.asarray(w, float)), float), np.shape(w))
        if not width > 0:
            raise ValueError("width must be positive, got %r" % (width,))
        return lambda w: np.full(np.shape(w), float(width))
    gap = abs(getattr(fc, "Delta_sc", 0.0) or 0.0) if gap is None \
        else abs(float(gap))
    t_last = getattr(fc, "t_last", None)

    def of(w):
        w = np.abs(np.asarray(w, dtype=float))
        w0 = omega0
        if w0 is None:
            pos = w[w > gap]
            w0 = (_default_omega0(w, gap, t_last) if t_last is not None
                  else (np.min(pos) if len(pos) else 1.0))
        out = np.maximum(b*w, w0)
        if delta_sub is not None and gap > 0.0:
            out = np.where(w <= gap, delta_sub, out)
        return out
    return of


def zaverage_stm_spectrum(n, es, J=0.2, Delta=0.0, Lambda=4.0, D=1.0, nz=4,
                          b=0.4, omega0=None, U=0.0, delta_sub=None,
                          maxm=64, nsweeps=20, nkry=300, continuum_norm=True,
                          operators=None, parity_gap=False, parity="auto",
                          pad_bonds=None, expand_bonds=None,
                          expand_rounds=1, adaptive=False, b_min=None,
                          **kwargs):
    """dI/dV(eV) at the energies es, z-averaged over nz meshes
    (z = k/nz), each a ysr.kondo_chain(n, J=J, Delta=Delta, Lambda=Lambda,
    z=z) solved by DMRG with maxm and nsweeps, its poles from TASK
    (stm_poles) broadened by broaden_poles with width b, gap |Delta| and
    omega0 (default the last hopping of each chain, its energy
    resolution, capped at Delta != 0 by the smallest xi of its continuum
    poles, see the module docstring), and the nz curves averaged.

    J is the coupling on the chain, as in kondo_chain (J*A_Lambda stands
    for J in the continuum on the default mesh, J itself on mesh="zp").
    With continuum_norm the result is multiplied by fc.dos_factor
    (A_Lambda, or 1 on mesh="zp"), the normalization of the module
    docstring, so that at
    J = 0 it is U^2/2 times the continuum density of states per spin,
    rho(w) = |w|/sqrt(w^2-Delta^2)/(2D). Subgap poles are kept per z and
    added to the curve as Lorentzians of half-width delta_sub (left out
    if None). operators, a function of the chain that returns a list of
    creation-like operators, replaces the tunneling vertices (see
    stm_poles; U must then be 0). On a chain that does not reach below
    |Delta| (last hopping above |Delta|/10, kondo_chain's reaches_gap) a
    RuntimeWarning says that the subgap window is not clean (module
    docstring). With parity_gap, ysr.subgap_energies is solved on every
    chain as well, which gives the subgap energy to compare the subgap
    poles with. With parity, the poles of each mesh are taken on its
    ground state solved inside its parity sector
    (paritystate.parity_ground_state), so a parity mixture cannot appear;
    the plain solve is skipped, info["E0"] is the energy of that state,
    and E_ysr for parity_gap comes from the same sector solves. With
    parity="auto", the default, each mesh is solved plainly and probed
    (paritystate.auto_parity_state), and only a mesh whose plain state is
    a parity mixture takes the sector route of parity=True. pad_bonds,
    expand_bonds and expand_rounds go to stm_poles. Extra keywords go to kondo_chain.

    adaptive=True gives every continuum pole its own width in xi
    (adaptive broadening, docs/adaptive_broadening_plan.md): r = |d ln
    xi/dx| from the slope of the pole (stm_poles(slopes=True),
    pole_sensitivity), through the gate of task_sensitivity (a pole whose
    Ritz residual is above GATE_WIDTHS of its adaptive widths keeps b, and
    so does every pole at or above EDGE_HOPPINGS times the largest
    hopping of the chain, edge), and the width
    nrgspectral.adaptive_widths(b, r, xi, omega0, b_min) (b_min default
    nrgspectral.B_MIN); b stays the width of a pole that follows the mesh,
    and subgap poles stay Lorentzians of delta_sub. The pairing does not
    depend on z. At the gap edge it gains nothing: the map to xi is
    already the adaptive kernel of the BCS dispersion, and every pole there
    follows the mesh in xi (A/A_Shiba at 0.03 Delta 1.270 fixed and 1.256
    adaptive at b = 0.4, "Phase 0, measured"). The slopes cost one
    application of dH/dx per Ritz vector (info["slope_seconds"]).

    Returns (es, A, info): info["z"] the twists, and per z
    info["subgap"] (dict omega, weight of the subgap poles),
    info["missing_weight"], info["elastic"] (see stm_poles),
    info["omega0"], info["E0"], info["qp_gap"] (from kondo_chain) and
    info["reaches_gap"], info["A_z"] (the spectrum of that one mesh, with
    the same normalization as A), with parity_gap info["E_ysr"], and with
    parity info["parity"] (the sector energies, 2Sz -> energy). With
    adaptive, info["sens"] (the r each pole was broadened with, after the
    gate), info["unresolved"] (the poles on the gap edge whose r was set to
    1, pole_sensitivity) and info["slope_seconds"], per z. With
    parity="auto" the lists stay one entry per z: info["parity"] holds the
    sector energies of a mesh that tripped and None for one that did not,
    info["E0"] the sector E0 of a mesh that tripped and the plain E0
    otherwise, and info["parity_probe"] the probe of every mesh (elastic,
    total, tripped, E0_plain)."""
    import warnings
    from ..ysr import kondo_chain, subgap_energies, tunneling_operators
    from . import paritystate
    if operators is not None and U != 0.0:
        raise ValueError("zaverage_stm_spectrum: U is used only to build "
            "the tunneling vertices; with operators given, fold U into them")
    from ..pyitensor.task import check_rounds_without_curve
    check_rounds_without_curve(expand_rounds, "zaverage_stm_spectrum")
    parity = paritystate.check_parity(parity)
    es = np.asarray(es, dtype=float)
    A = np.zeros(len(es))
    info = dict(z=twists(nz), subgap=[], missing_weight=[], elastic=[],
                omega0=[], E0=[], E_ysr=[], A_z=[], qp_gap=[],
                reaches_gap=[], parity=[])
    if parity == "auto":
        info["parity_probe"] = []
    if adaptive:
        from .. import nrgspectral
        if b_min is None:
            b_min = nrgspectral.B_MIN
        info.update(sens=[], unresolved=[], slope_seconds=[])
    elif b_min is not None:
        raise ValueError("zaverage_stm_spectrum: b_min is the smallest width "
                         "of adaptive broadening; pass adaptive=True")
    from .. import taskdmrg
    loose = []
    for z in info["z"]:
        fc = kondo_chain(n, J=J, Delta=Delta, Lambda=Lambda, D=D, z=z, **kwargs)
        fc.maxm, fc.nsweeps = maxm, nsweeps
        pinfo = None
        if parity == "auto": # the plain solve, the sectors only on a mixture
            ops = None if operators is None else operators(fc)
            if ops is None:
                ops = tunneling_operators(fc, U=U)
            fc_gs, pinfo, probe = paritystate.auto_parity_state(fc, ops)
            info["parity_probe"].append(probe)
            info["E0"].append(probe["E0_plain"] if pinfo is None
                              else pinfo["E0"])
            info["parity"].append(None if pinfo is None
                                  else pinfo["sectors"])
        elif parity: # the state of definite parity, on its own copy of fc
            fc_gs, pinfo = paritystate.parity_ground_state(fc)
            info["E0"].append(pinfo["E0"])
            info["parity"].append(pinfo["sectors"])
        else:
            fc_gs = fc
            info["E0"].append(fc.gs_energy())
        ops = None if operators is None else operators(fc_gs)
        # the pole check at the widths of this broadening, one warning
        # over all the twists (below); the state is chosen above, so
        # stm_poles neither probes nor solves it again (parity=False), and
        # its elastic-weight warning still reads it
        with taskdmrg.collect_loose_poles() as found:
            p = stm_poles(fc_gs, U=U, nkry=nkry, operators=ops, parity=False,
                          pad_bonds=pad_bonds, expand_bonds=expand_bonds,
                          expand_rounds=expand_rounds,
                          width=_pole_width(fc, None, b=b, omega0=omega0,
                                            gap=Delta, delta_sub=delta_sub),
                          slopes=bool(adaptive))
        loose += found
        t_last = fc.t_last # the last hopping, on the mesh of the chain
        norm = fc.dos_factor if continuum_norm else 1.0
        w0 = omega0
        if w0 is None: # the energy resolution of this chain
            w0 = _default_omega0(p["omega"], Delta, t_last)
        bz = b
        if adaptive:
            from .. import nrgspectral
            r, unres = pole_sensitivity(p["omega"], p["slope"], gap=Delta,
                                        residual=p["residual"])
            t = np.abs(np.ravel(fc.wilson_chain[1]))
            edge = EDGE_HOPPINGS*float(np.max(t)) if len(t) else None
            sens = task_sensitivity(p["omega"], r, p["residual"], b, w0,
                                    gap=Delta, b_min=b_min, edge=edge)
            w = np.abs(p["omega"])
            xi = np.sqrt(np.maximum((w - abs(Delta))*(w + abs(Delta)), 0.0))
            bz = nrgspectral.adaptive_widths(b, sens, xi, w0, b_min)
            info["sens"].append(sens)
            info["unresolved"].append(unres)
            info["slope_seconds"].append(p["slope_seconds"])
        Az, sub = broaden_poles(es, p["omega"], p["weight"], b=bz, omega0=w0,
                                gap=Delta, delta_sub=delta_sub)
        A = A + Az
        info["A_z"].append(Az*norm)
        info["subgap"].append(sub)
        info["missing_weight"].append(p["missing_weight"])
        info["elastic"].append(p["elastic"])
        info["omega0"].append(w0)
        info["qp_gap"].append(getattr(fc, "qp_gap", None))
        # the criterion of kondo_chain's fc.reaches_gap
        info["reaches_gap"].append(bool(n > 1 and t_last < 0.1*abs(Delta)))
        if parity_gap:
            info["E_ysr"].append(pinfo["E_ysr"] if pinfo is not None
                                 else subgap_energies(fc)["E_ysr"])
    A = A*norm/nz # one mesh for all z, so one factor
    if Delta != 0.0 and not all(info["reaches_gap"]):
        gaps = [g for g in info["qp_gap"] if g is not None]
        warnings.warn("zaverage_stm_spectrum: the chain does not reach "
            "below Delta (last hopping above |Delta|/10, lowest bath "
            "quasiparticle up to %.4g |Delta|): its lowest levels are "
            "strongly coupled to the impurity, a YSR pole can sit above "
            "|Delta| and is then broadened as continuum, and the continuum "
            "near the edge is that of the chain; use a longer chain"
            % (max(gaps)/abs(Delta) if gaps else np.nan),
            RuntimeWarning, stacklevel=2)
    taskdmrg.warn_loose_poles(loose, "zaverage_stm_spectrum", width_name=
        "the half-width of the kernel, max(b |omega|, omega0), or "
        "delta_sub below the gap")
    return es, A, info
