"""Two contacts of a cluster on one metal (a shared bath) in the cluster
NRG of nrgspectral, as two independent channels, even and odd.

The model. Two orbitals d1 and d2 of the cluster (the contacts) couple
with the same strength V to one metal, at the positions r1 and r2,

    H_hyb = V sum_k sum_s c^dag_ks (e^{i k.r1} d1s + e^{i k.r2} d2s) + h.c.

Integrating out the metal gives the 2x2 hybridization

    Delta_ij(w) = V^2 sum_k e^{i k.(ri - rj)}/(w + i0 - e_k),

whose imaginary part is -pi V^2 rho(w) [[1, F], [F, 1]], with F(w) the
nonlocal ratio, the average of e^{i k.R} over the shell e_k = w,
R = r1 - r2. For an isotropic band F = sin(kR)/(kR) in 3D, J0(kR) in
2D and cos(kR) in 1D, with k = k(w) (nonlocal_ratio). With e_k = e_-k
(inversion or time reversal) Delta_12 = Delta_21, and with equal
couplings Delta_11 = Delta_22. Then in the basis d_pm = (d1 +- d2)/sqrt2
the matrix is diagonal at every w,

    Delta_pm(w) = Delta_11(w) +- Delta_12(w),
    -Im Delta_pm(w)/pi = V^2 rho(w) (1 +- F(w)),

and both are analytic in the upper half plane, so each is the Hilbert
transform of its own imaginary part. So d_+ and d_- couple to two
independent baths with densities of states rho_pm(w) = rho(w)(1 +- F(w))
and the same V, and the real parts, which carry the exchange through the
metal (the RKKY-like coupling and the effective hopping Re Delta_12(0)
between d1 and d2), come with each Wilson chain. This is exact for equal
couplings. With unequal couplings the eigenvectors of Delta depend on w,
the split is not exact, and it is refused here.

In the NRG. rho is the flat band of impurity_poles on [-D, D], and
Gamma = pi V^2 rho is the half width of a free level on one contact.
wilson_chain normalizes a density of states, so its weight goes into the
hopping of each chain: tD_pm^2 = V^2 N_pm, N_pm = (1/2D) int (1 +- F),
and the chain of channel pm is that of the density of states 1 +- F(w).
A constant F (constant k, k = k_F) gives flat channels with
Gamma_pm = Gamma (1 +- F): this is the two-bath route of impurity_poles
with no new chain, on either mesh. A w-dependent F needs a chain per
channel, built with mesh="mean" only (wilsonchain.star_levels has no zp
mesh for a general density of states), where bath_hopping adds the
A_Lambda of a flat density of states. A channel of zero weight (F = 1 or
-1 everywhere, R = 0) does not hybridize and is left out: the start is
then one bath on the other combination.

A tip on any orbital of the cluster is an operator of the start shell
(its ops), and the NRG gives its spectrum as it is: a tip on d1 holds the
cross terms of the two channels, G_11 = (G_++ + G_-- + G_+- + G_-+)/2,
without any assembly here.

The record with the measured checks is
docs/new_methods/shared_bath_nrg/README.md.
"""

import warnings

import numpy as np

from . import capabilities, nrgspectral

DIMENSIONS = (1, 2, 3)
DISPERSIONS = ("constant", "linear", "parabolic")
WEIGHT_TOL = 1e-12 # a channel with less weight than this does not hybridize
PSEUDOGAP_TOL = 1e-2 # warn when 1 +- F(0) is below this (a pseudogap)
F_GRID = 2001 # points on which a function F is checked for |F| <= 1


def _radial(x, dim):
    """The average of e^{i k.R} over the directions of k, x = kR."""
    x = np.asarray(x, dtype=float)
    if dim == 1:
        return np.cos(x)
    if dim == 2:
        from scipy.special import j0
        return j0(x)
    return np.sinc(x/np.pi)


def nonlocal_ratio(kFR, dim=3, dispersion="constant", D=1.0):
    """The nonlocal ratio F of two contacts at the distance R, with kFR =
    k_F R (R in units of 1/k_F), in dim = 1, 2 or 3 dimensions: cos(kR),
    J0(kR) or sin(kR)/(kR). dispersion sets k(w):

    - "constant": k = k_F at every energy, the flat-band standard; F is
      then a number, and the channels are flat.
    - "linear": k = k_F (1 + w/D), the linear dispersion of Eickhoff,
      Lechtenberg and Anders (arXiv:1806.03130, eqs. 38 to 40).
    - "parabolic": k = k_F sqrt(1 + w/D), a parabolic band with its bottom
      at the lower edge -D of the flat band of the NRG.

    For "linear" and "parabolic" F is a function of w (it carries kFR,
    dim, dispersion and D as attributes), and D must be that of the
    band."""
    if dim not in DIMENSIONS:
        raise ValueError("dim must be 1, 2 or 3, got %r" % (dim,))
    if dispersion not in DISPERSIONS:
        raise ValueError("dispersion must be one of %s, got %r"
                         % (", ".join('"%s"' % d for d in DISPERSIONS),
                            dispersion))
    kFR = float(kFR)
    if not kFR >= 0.0:
        raise ValueError("kFR = k_F R must be >= 0, got %r" % (kFR,))
    if dispersion == "constant":
        return float(_radial(kFR, dim))
    if not D > 0.0:
        raise ValueError("D must be > 0, got %r" % (D,))
    D = float(D)
    if dispersion == "linear":
        def F(w):
            return _radial(kFR*(1.0 + np.asarray(w, dtype=float)/D), dim)
    else:
        def F(w):
            u = np.maximum(1.0 + np.asarray(w, dtype=float)/D, 0.0)
            return _radial(kFR*np.sqrt(u), dim)
    F.kFR, F.dim, F.dispersion, F.D = kFR, dim, dispersion, D
    return F


def _check_ratio(F, D):
    """F as a number or a function of w, checked for |F| <= 1 (on a grid
    of the band for a function) and for the band it was built for."""
    if callable(F):
        own = getattr(F, "D", None)
        if own is not None and abs(own - D) > 1e-12*D:
            raise ValueError("F was built for a band of half width %g, the "
                             "NRG band has D = %g" % (own, D))
        x = np.asarray(F(np.linspace(-D, D, F_GRID)), dtype=float)
        if x.shape != (F_GRID,) or not np.all(np.isfinite(x)):
            raise ValueError("F(w) must return one finite value per energy")
        top = float(np.max(np.abs(x)))
    else:
        if np.ndim(F) != 0:
            raise ValueError("F is a number or a function of w, got %r"
                             % (F,))
        F = float(F)
        top = abs(F)
    if not top <= 1.0 + 1e-12:
        raise ValueError("the nonlocal ratio is an average of e^{ik.R}, "
                         "|F| <= 1, got %.6g" % top)
    return F


def channel_weights(F, D=1.0):
    """The weights N_pm = (1/2D) int_{-D}^{D} (1 +- F(w)) dw of the even
    and the odd channel, F a number or a function of w: tD_pm^2 = V^2 N_pm
    on the flat band."""
    F = _check_ratio(F, D)
    if callable(F):
        from scipy.integrate import quad
        m = quad(lambda w: float(F(w)), -D, D, limit=400, epsabs=0.0,
                 epsrel=1e-12)[0]/(2.0*D)
    else:
        m = F
    return 1.0 + m, 1.0 - m


def hybridization(w, Gamma, F, D=1.0):
    """The 2x2 hybridization Delta(w + i0) of the two contacts, in their
    own basis (d1, d2), on the flat band of half width D: Delta_pm(w) =
    (Gamma/pi) int_{-D}^{D} (1 +- F(e))/(w + i0 - e) de of each channel by
    quadrature, Delta_11 = (Delta_+ + Delta_-)/2 and Delta_12 = (Delta_+ -
    Delta_-)/2. Re Delta_12(0) is the hopping between d1 and d2 that the
    metal makes. Returns an array of shape (len(w), 2, 2)."""
    from scipy.integrate import quad
    F = _check_ratio(F, D)
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.zeros((len(w), 2, 2), dtype=complex)
    for sign, col in ((1.0, 0), (-1.0, 1)):
        if callable(F):
            def g(e, sign=sign):
                return 1.0 + sign*float(F(e))
        else:
            gc = 1.0 + sign*F
        for i, x in enumerate(w):
            if not callable(F):
                re = gc*np.log(abs((x + D)/(x - D))) if abs(x) != D else (
                    np.inf if gc else 0.0)
                im = -np.pi*gc if abs(x) < D else 0.0
            elif abs(x) < D:
                # P int g(e)/(e - x) de, the weight of quad
                re = -quad(g, -D, D, weight="cauchy", wvar=x, limit=400,
                           epsabs=0.0, epsrel=1e-11)[0]
                im = -np.pi*g(x)
            else:
                re = quad(lambda e: g(e)/(x - e), -D, D, limit=400,
                          epsabs=0.0, epsrel=1e-11)[0]
                im = 0.0
            out[i, col, col] = Gamma/np.pi*(re + 1j*im)
    dp, dm = out[:, 0, 0].copy(), out[:, 1, 1].copy()
    out[:, 0, 0] = out[:, 1, 1] = 0.5*(dp + dm)
    out[:, 0, 1] = out[:, 1, 0] = 0.5*(dp - dm)
    return out


def _rotate(A, B):
    """The blocks (A + B)/sqrt2 and (A - B)/sqrt2 of two operators given
    by blocks on the same labels."""
    r = 1.0/np.sqrt(2.0)
    plus, minus = {}, {}
    for key in set(A) | set(B):
        a, b = A.get(key), B.get(key)
        if a is None:
            a = np.zeros_like(b)
        if b is None:
            b = np.zeros_like(a)
        plus[key], minus[key] = r*(a + b), r*(a - b)
    return plus, minus


@capabilities.experimental("stm.nrg_cluster")
def even_odd_shell(start):
    """The start shell of the even and odd channels from a start shell of
    two contacts (nrgspectral.fermion_impurity_shell with v2, or F as a
    pair (F1, F2), F1 and F2 the annihilators of d1 and d2): F of
    d_+ = (d1 + d2)/sqrt2 and F2 of d_- = (d1 - d2)/sqrt2, with the
    energies, the tip operators (ops) and the total S^+ (Sp) of start
    unchanged, so a tip on d1 or d2 stays a tip on that orbital.
    info["basis"] is "even_odd"."""
    F2 = getattr(start, "F2", None)
    if F2 is None:
        raise ValueError("even_odd_shell needs a start shell of two contacts "
                         "(fermion_impurity_shell with v2, or F as a pair)")
    if start.info.get("basis") == "even_odd":
        raise ValueError("this start shell is in the even and odd basis "
                         "already")
    Fp, Fm = {}, {}
    for s in (1, -1):
        Fp[s], Fm[s] = _rotate(start.F[s], F2[s])
    info = dict(start.info)
    info["basis"] = "even_odd"
    return nrgspectral.StartShell(start.E, Fp, start.ops, start.shift,
                                  anti=start.anti, omega=start.omega,
                                  info=info, F2=Fm,
                                  Sp=getattr(start, "Sp", None))


def _channels(start, Gamma, F, D, mesh):
    """The start of the even and odd channels, the Gamma of each (or of
    the one left), the keywords of impurity_poles (dos) and the record of
    the split."""
    if np.ndim(Gamma) != 0:
        raise ValueError("the shared bath needs one Gamma for both contacts "
                         "(equal couplings); with unequal couplings the "
                         "even and odd channels mix at every w, got %r"
                         % (Gamma,))
    Gamma = float(Gamma)
    if not Gamma >= 0.0:
        raise ValueError("Gamma must be >= 0, got %r" % (Gamma,))
    F = _check_ratio(F, D)
    Np, Nm = channel_weights(F, D)
    eo = even_odd_shell(start)
    rec = dict(F=F, weights=(Np, Nm), mesh=mesh)
    weak = [k for k, x in enumerate((Np, Nm)) if x < WEIGHT_TOL]
    if weak:
        # F = +-1 everywhere: that channel does not hybridize, and the
        # other one is flat with twice the weight
        keep = 1 - weak[0]
        Fk = eo.F if keep == 0 else eo.F2
        one = nrgspectral.StartShell(eo.E, Fk, eo.ops, eo.shift,
                                     anti=eo.anti, omega=eo.omega,
                                     info=eo.info, Sp=eo.Sp)
        g = Gamma*(Np, Nm)[keep]
        rec.update(channels=("even", "odd")[keep:keep + 1], Gamma=(g,))
        return one, g, {}, rec
    gam = (Gamma*Np, Gamma*Nm)
    rec.update(channels=("even", "odd"), Gamma=gam)
    if not callable(F):
        return eo, gam, {}, rec
    if mesh != "mean":
        raise ValueError("a nonlocal ratio that depends on w needs a chain "
                         "per channel, which wilson_chain builds on "
                         "mesh=\"mean\" only, got mesh=%r" % (mesh,))
    f0 = float(F(0.0))
    if min(1.0 + f0, 1.0 - f0) < PSEUDOGAP_TOL:
        warnings.warn("shared bath: 1 %s F(0) = %.3g, so the %s channel has "
                      "a pseudogap at the Fermi level; the A_Lambda of "
                      "bath_hopping is that of a flat density of states "
                      "there" % ("+" if f0 < 0 else "-", 1.0 - abs(f0),
                                 "even" if f0 < 0 else "odd"),
                      RuntimeWarning, stacklevel=3)

    def plus(w):
        return 1.0 + float(F(w))

    def minus(w):
        return 1.0 - float(F(w))
    return eo, gam, dict(dos=(plus, minus)), rec


@capabilities.experimental("stm.nrg_cluster")
def shared_bath_poles(start, Gamma, F, n=40, Lambda=2.0, D=0.5, z=0.0,
                      mesh="zp", keep=2000, T=0.0, step="pair", **kwargs):
    """Poles of the tips of start, a cluster with two contacts d1 and d2
    on one metal (a start shell of two baths, fermion_impurity_shell with
    v2 or F as a pair), through the even and odd channels (module
    docstring). Gamma is pi V^2 rho, the half width of a free level on one
    contact, the same for both (a pair is refused). F is the nonlocal
    ratio of the contacts (nonlocal_ratio): a number for a constant k, or
    a function of w, which needs mesh="mean". The rest is impurity_poles
    (n, Lambda, D, z, mesh, keep, T, step, and its keywords). With two
    channels su2 is False unless given, since the route on spin
    multiplets takes one bath only; with one channel left (F = +-1) it is
    the "auto" of impurity_poles.

    Returns the NRGSpectrum of impurity_poles, with shared: F, weights
    (N_+, N_-), the channels kept ("even", "odd", or one of them when the
    other has no weight), Gamma of each channel and mesh."""
    st, gam, kw, rec = _channels(start, Gamma, F, D, mesh)
    if len(rec["channels"]) == 2:
        kwargs.setdefault("su2", False) # nrgsu2 takes one bath only
    r = nrgspectral.impurity_poles(st, gam, n=n, Lambda=Lambda, D=D, z=z,
                                   mesh=mesh, keep=keep, T=T, step=step,
                                   **kw, **kwargs)
    r.shared = rec
    return r


@capabilities.experimental("stm.nrg_cluster")
def shared_bath_didv(es, start, Gamma, F, T, nz=8, b=0.15, omega0=None,
                     spin_factor=2.0, D=0.5, mesh="zp", **kwargs):
    """dI/dV of the tips of start (shared_bath_poles) at the biases es,
    averaged over nz twists by nrgspectral.impurity_didv, with its checks
    (the comb, the window share, the cut of the cluster). D and mesh as in
    impurity_poles; extra keywords go to impurity_poles, and su2 is set
    as in shared_bath_poles. Returns (es,
    {name: dI/dV}, info), info of impurity_didv with shared (as in
    shared_bath_poles)."""
    st, gam, kw, rec = _channels(start, Gamma, F, D, mesh)
    if len(rec["channels"]) == 2:
        kwargs.setdefault("su2", False) # nrgsu2 takes one bath only
    es, out, info = nrgspectral.impurity_didv(
        es, st, gam, T, nz=nz, b=b, omega0=omega0, spin_factor=spin_factor,
        D=D, mesh=mesh, **kw, **kwargs)
    info["shared"] = rec
    return es, out, info
