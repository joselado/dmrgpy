"""The many-body density of states rho(E) = (1/D) sum_n delta(E-E_n).

rho is the normalized trace (1/D) Tr delta(E-H), expanded by the kernel
polynomial method in the Chebyshev moments mu_k = (1/D) Tr T_k(H~). Two
routes compute the trace on DMRG.

- The purified trace (method="purification", the default on a spin
  chain). Each site gets an ancilla of the same spin, and the state
  |I> = prod_i sum_s |s>_i |s>_a / sqrt(d_i) is a product of pairs, bond
  dimension d inside a pair and 1 between pairs. Its reduced state on the
  physical sites is I/D, so <I| T_k(H~) x 1 |I> = mu_k exactly: one
  deterministic recursion on the doubled chain, with H moved onto the
  even sites, and no sampling error. The Jordan-Wigner strings of a
  fermion chain are written out first (to_terms()), so that they act on the
  physical sites alone and H is an operator of the product space.
- The random states (method="random", the default on every other chain
  with no conserved sector):
  mu_k is the average of <r|T_k(H~)|r> over random normalized MPS r,
  exact on average when the average of |r><r| is I/D.

The errors, and how each is reported:

- The sampling. A random MPS is drawn with complex Gaussian tensors on
  "python" and with Haar real orthogonal isometries on v3, a law that is
  the same after a unitary (on v3 a real orthogonal) rotation of any one
  site; summing two draws as wfr + 1j*wfi, truncating and normalizing keep
  it. The defining representation of O(d) is irreducible, so the only
  operator that commutes with every product of one-site rotations is the
  identity, and the average of |r><r| is I/D at any bond dimension and
  the estimate is unbiased. One draw is far from uniform, more so at a
  small bond dimension and in the band tails, so the spread over draws is
  returned and warned about.
- The truncation of the Chebyshev vectors at kpmmaxm. T_k(H~)|r> gains
  entanglement with k, roughly as a state evolved to a time k/W, so a
  fine broadening needs a large bond dimension, and the truncation biases
  the moments in a way more draws do not remove. The doubling check of
  the accelerated recursion (kpmdmrg.check_kpm_truncation) is the
  certificate, with the check of the first two moments
  (kpmdmrg.check_kpm_first_moments) for a recursion the truncation closes
  on a single delta function; both are collected over the draws and
  warned once.
- On the purified route there is no sampling error; the truncation of
  T_k(H~) x 1 |I> is the operator entanglement of T_k(H~), certified the
  same way.
- The broadening, calibrated as on every other KPM route
  (algebra/kpm.py::polynomials_for_broadening): FWHM = 2 delta at the
  centre of the band, narrower by sqrt(1-x^2) towards its edges.

In a conserved sector rho is the density of states of the sector, with D
its dimension. The purified trace then starts from P_q|I>, the pairs
projected on the charge q of the physical sites, an MPS whose bonds count
the charge of the sites passed so far. The doubled chain is dense and X
conserves the charge, so the recursion stays in the sector up to the
truncation. The Chebyshev axis is the one of the whole band: on the band of
the sector alone, the part of a truncated vector in a sector outside of it
would grow without bound. The random route is refused in a sector, since the
random start there is a sum of product states of the sector, whose average
is not the identity of the sector. On ED the sector is the space the
operators are restricted to, and the axis is the one of the whole band there
too, since the width of a line depends on its place on the axis.
"""

import warnings

import numpy as np

from . import capabilities
from .multioperatortk.staticoperator import symbolic


# Relative standard error of rho at its peak above which the result is
# warned, naming nsamples.
STAT_TOL = 0.05
# The band [emin, emax] is mapped onto [-BAND_FRACTION, BAND_FRACTION] of
# the Chebyshev interval, a margin for the DMRG estimates of the edges.
BAND_FRACTION = 0.9
# The half width of the axis is at least this many broadenings.
DELTAS = 5
# ED takes the full spectrum up to this dimension, and a stochastic trace
# with dense random vectors above it.
ED_FULL_DIM = 4096
# With kpmmaxm left at its default, the Chebyshev vectors get the largest
# bond the chain can have when that is at most EXACT_BOND: nothing is then
# truncated, at up to 8 times the cost of a step at the default bond of 64.
EXACT_BOND = 128
# The doubling gap compares two estimates of the first half of the moments
# only, and the truncation grows along the recursion. On about 200 random
# chains with a truncation the largest error of a moment was 3 to 4 times the
# gap in the median, 12 at the 90 percent quantile and 20 at most, so the
# certificate is MOMENT_FACTOR times the gap, which covers all of them. The
# gap of a run of half the moments, extrapolated as gap^2/gap(N/2), is no
# better: 0.5 to 75 times the error. MOMENT_TOL is a compromise, set on these
# chains: one curve with a gap of 4.2e-4 was 1.2e-2 of its peak off, and two
# others at the same gap were within 1e-3, as were the Heisenberg chains of
# 10 and 14 sites at a gap of 3e-4.
MOMENT_FACTOR = 20.0
MOMENT_TOL = 8e-3
# A warning of this module points at the caller of chain.get_dos: _assemble
# and _moments_dmrg, get_dos here, the chain method, its experimental
# decorator, the caller.
STACK = 5


class DOSWarning(UserWarning):
    """The many-body density of states is not certified."""


def get_dos(self, es=None, delta=0.5, nsamples=None, state_maxm=None,
            kernel="jackson", mode="DMRG", method=None, info=False):
    """The many-body density of states, (es, rho), with
    rho(E) = (1/D) sum_n delta(E-E_n) broadened by the kernel polynomial
    method, so that rho integrates to 1. See the module docstring.

    es: the energies (default 400 points over the band).
    delta: the broadening, FWHM = 2 delta at the centre of the band
        (default 0.5, in the units of H).
    nsamples: the number of random states (default 20), on the random
        route and on ED above ED_FULL_DIM.
    state_maxm: the bond dimension of each random MPS (default 8); it is
        kept below kpmmaxm, since a draw at kpmmaxm is truncated by the
        first Chebyshev step already.
    kernel: the KPM kernel (default "jackson").
    method: on DMRG, "purification" (the exact trace on a doubled chain,
        the default on a spin chain and in a conserved sector) or
        "random" (random MPS, the default elsewhere); nsamples and
        state_maxm are read by "random" only.
    info: also return a dict: "stderr" (the standard error of rho per
        energy, None on the exact ED route), "residuals" (the doubling gap
        of each draw, of the first half of the moments), "certificate" (the
        error of the moments they stand for, MOMENT_FACTOR times the largest
        of them, or a larger first-moment gap), "converged", "nmoments",
        "band" (emin, emax), "moments" (the averaged Chebyshev moments)
        and "cost"."""
    mode = self.get_mode(mode=mode)
    if mode not in ("ED", "DMRG"):
        raise ValueError("get_dos: unknown mode %r" % mode)
    h = symbolic(self.hamiltonian)
    if h is None:
        from . import groundstate
        groundstate.require_hamiltonian(self)
    if kernel not in ("jackson", "lorentz", "plain"):
        raise ValueError("get_dos: kernel must be \"jackson\", \"lorentz\" "
                         "or \"plain\", got %r" % (kernel,))
    delta = float(delta)
    if not delta > 0.0:
        raise ValueError("get_dos: delta must be positive, got %r" % delta)
    given = [k for k, v in (("nsamples", nsamples),
                            ("state_maxm", state_maxm)) if v is not None]
    nsamples = 20 if nsamples is None else int(nsamples)
    if nsamples < 1:
        raise ValueError("get_dos: nsamples must be at least 1")
    state_maxm = 8 if state_maxm is None else int(state_maxm)
    if state_maxm < 1:
        raise ValueError("get_dos: state_maxm must be at least 1")
    if mode == "DMRG":
        _refuse_dmrg(self)
        method = _resolve_method(self, method)
        if method == "purification" and given:
            raise TypeError(
                "get_dos: %s is read by method=\"random\" only, and this "
                "call takes the purified trace, which has no random states"
                % " and ".join(given))
    if not self.is_hermitian(h):
        raise ValueError("get_dos: the density of states of a "
                         "non-Hermitian H has complex energies, which this "
                         "method does not represent")
    if mode == "ED":
        mus, stds, band, cost, gaps = _moments_ed(self, h, delta, nsamples)
    elif method == "purification":
        mus, stds, band, cost, gaps = _moments_purified(self, h, delta)
    else:
        mus, stds, band, cost, gaps = _moments_dmrg(self, h, delta,
                                                    nsamples, state_maxm)
    return _assemble(self, mus, stds, band, cost, gaps, es, kernel, info)


def _refuse_dmrg(self):
    """The inputs the DMRG route cannot take, refused before any solve."""
    if self.itensor_version not in (3, "python", "julia_live"):
        raise capabilities.REFUSAL(
            "get_dos runs on itensor_version=3, \"python\" and "
            "\"julia_live\" (and on mode=\"ED\"); itensor_version=%r is not "
            "supported" % (self.itensor_version,))


def _is_spin_chain(self):
    from .spinchain import Spin_Chain
    return isinstance(self, Spin_Chain)


def _resolve_method(self, method):
    """The DMRG route: by default the purified trace on a spin chain and in
    a conserved sector, random states elsewhere."""
    if method is None:
        return ("purification" if _is_spin_chain(self) or self.conserved_sector
                else "random")
    if method not in ("purification", "random"):
        raise ValueError("get_dos: method must be \"purification\" or "
                         "\"random\", got %r" % (method,))
    if method == "random" and self.conserved_sector:
        raise capabilities.REFUSAL(
            "get_dos: the random start of a conserved sector is a sum of "
            "product states of the sector, whose average is not the "
            "identity of the sector, so the trace would be biased; take "
            "method=\"purification\", the default in a sector")
    return method


def _band_and_axis(self, h, delta):
    if self.conserved_sector:  # the whole band, see the module docstring
        self = self.clone()
        self.set_conserved_sector()
    emin = self.lowest_eigenvalue(h)
    emax = -self.lowest_eigenvalue(-h)
    centre, scale = _axis(emin, emax, delta)
    return emin, emax, centre, scale, _npol(self, scale, delta)


def _kpm_bond(self):
    """The bond dimension of the Chebyshev vectors on the chain self: that
    of every KPM route (kpmdmrg.kpm_bond_dimension), raised to the largest
    bond the chain can have where kpmmaxm was left at its default and that
    bond is at most EXACT_BOND."""
    from . import kpmdmrg
    from .multioperatortk.charge import chain_sites
    m = kpmdmrg.kpm_bond_dimension(self)
    if self.kpmmaxm is not None:
        return m
    sites = chain_sites(self)
    dims = [float(sites.dim(i+1)) for i in range(len(self.sites))]
    left, right = np.cumprod(dims[:-1]), np.cumprod(dims[:0:-1])[::-1]
    top = int(min(np.max(np.minimum(left, right), initial=1.0), 1e9))
    return max(m, top) if top <= EXACT_BOND else m


def _pairs(self):
    """The site arrays of the normalized |I> on the doubled chain, site and
    ancilla in turn, projected on the conserved sector of the physical
    sites when one is set"""
    from .multioperatortk.charge import chain_sites, moduli
    from .pyitensor.sites.siteset import wrap
    sector = sorted((self.conserved_sector or {}).items())
    names = tuple(k for k, _ in sector)
    target = tuple(int(q) for _, q in sector)
    mod = moduli(self, names)
    sites = chain_sites(self)
    n = len(self.sites)
    dims = [sites.dim(i+1) for i in range(n)]
    qs = [[sites.state_charge(i+1, s+1, names) for s in range(d)]
          for i, d in enumerate(dims)]

    def add(a, b, sign=1):
        return wrap(tuple(x + sign*y for x, y in zip(a, b)), mod)
    # counts[i][q]: the number of states of the sites i.. of charge q
    counts = [None]*n + [{(0,)*len(names): 1}]
    for i in range(n-1, -1, -1):
        counts[i] = {}
        for q, m in counts[i+1].items():
            for ds in qs[i]:
                k = add(q, ds)
                counts[i][k] = counts[i].get(k, 0) + m
    if target not in counts[0]:
        raise ValueError("get_dos: no state of the chain has the charge %s"
                         % (dict(sector),))
    # a bond holds the charge that the sites right of it have to carry
    left, arrays = [target], []
    for i, d in enumerate(dims):
        right = sorted({add(q, qs[i][s], -1) for q in left for s in range(d)}
                       & set(counts[i+1]))
        mid = [(k, s) for k in range(len(right)) for s in range(d)]
        a = np.zeros((len(left), d, len(mid)), dtype=complex)
        b = np.zeros((len(mid), d, len(right)), dtype=complex)
        for m, (k, s) in enumerate(mid):
            b[m, s, k] = 1.0
            q = add(right[k], qs[i][s])
            if q in left:
                # with these weights the state has norm 1
                a[left.index(q), s, m] = np.sqrt(counts[i+1][right[k]]
                                                 / counts[i][q])
        arrays += [a, b]
        left = right
    return arrays


def _moments_purified(self, h, delta):
    """The exact moments from one recursion on the doubled chain, from
    the product of site-ancilla pairs."""
    from . import kpmdmrg, multioperator
    from .manybodychain import Many_Body_Chain
    from . import mpsinterop
    emin, emax, centre, scale, npol = _band_and_axis(self, h, delta)
    doubled = Many_Body_Chain([s for s in self.sites for _ in (0, 1)],
                              itensor_version=self.itensor_version)
    for name in ("maxm", "kpmmaxm", "cutoff", "kpm_accelerate",
                 "kpm_n_scale", "mpomaxm", "verbose", "compress_method"):
        if hasattr(self, name):
            setattr(doubled, name, getattr(self, name))
    doubled.kpmmaxm = _kpm_bond(doubled)
    I = mpsinterop.from_arrays(doubled, _pairs(self))
    X = multioperator.MultiOperator()
    # the strings are explicit here, and the names A, Adag and F they leave
    # get no string of their own on the doubled chain. No simplify() for
    # them: they are matrices of one site, which commute between sites
    X.op = [[c/scale] + [[name, 2*(i-1)] for (name, i) in factors]
            for (c, factors) in h.simplify().to_terms()]
    X.op.append([-centre/scale, ["Id", 0]])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mus = kpmdmrg.general_kpm_moments_cpp_ext(
            doubled, X, I, I, npol, doubled.kpm_accelerate)
    for w in caught:
        if issubclass(w.category, RuntimeWarning) and \
                str(w.message).startswith("KPM:"):
            continue
        warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    mus = np.asarray(mus)
    gap = _doubling_gap(doubled)
    mu1 = _bracket(doubled, X, I)
    miss = max(abs(complex(mus[0]) - 1.0), abs(complex(mus[1]) - mu1))
    first = [float(miss)] if miss > kpmdmrg.KPM_DOUBLING_TOL else []
    if first:
        warnings.warn(
            "get_dos: the first two Chebyshev moments differ from their "
            "exact values by %.2e of the total weight, so the Chebyshev "
            "vectors are cut from the start; raise kpmmaxm (now %d)"
            % (first[0], kpmdmrg.kpm_bond_dimension(doubled)), DOSWarning,
            stacklevel=STACK)
    cost = {"nmoments": npol, "kpmmaxm": kpmdmrg.kpm_bond_dimension(doubled),
            "route": "purification", "first_moment_gaps": first,
            "sites": 2*len(self.sites)}
    return (np.real(mus)[:npol], None, (emin, emax, centre, scale), cost,
            [gap])


def _doubling_gap(self):
    """The doubling gap of the KPM moments just computed, or None"""
    if self.itensor_version == "julia_live":
        gap = self._kpm_doubling_gap
    else:
        gap = getattr(self._session, "kpm_doubling_gap", None)
        gap = gap() if callable(gap) else gap
    if gap is None or gap < 0.0 or not np.isfinite(gap):
        return None
    return float(gap)


def _bracket(self, X, wf):
    """<wf|X|wf>, with nothing truncated"""
    if self.itensor_version == "julia_live":
        return complex(wf.aMb(X, wf))
    return complex(self._session.overlap_aMb(
        wf.cpp_handle, X.to_terms(), wf.cpp_handle))


def _draw(self, maxm):
    """A random MPS of the bond dimension maxm"""
    if self.itensor_version == "julia_live":
        from .mpsjulialive.mps import random_link_mps
        return random_link_mps(self, maxm)
    from .mpsalgebra import truncation_override
    with truncation_override(self, maxm):
        return self.random_mps()


def _axis(emin, emax, delta=0.):
    """Centre and scale of the Chebyshev axis: x = (E - centre)/scale. The
    scale is at least DELTAS*delta, since a level has the width delta (a
    sector can hold one level only)."""
    width = max(emax - emin, 1e-12)
    centre = 0.5*(emin + emax)
    scale = max(0.5*width/BAND_FRACTION, DELTAS*delta)
    return centre, scale


def _npol(self, scale, delta):
    from .algebra import kpm
    return kpm.polynomials_for_broadening(scale, delta,
                                          n_scale=self.kpm_n_scale)


def _whole_band_ed(self, h):
    """The band of H without the conserved sector, the axis of DMRG."""
    from .algebra.algebra import hermitian_edge
    self = self.clone()
    self.set_conserved_sector()
    M = self.toMPO(h, mode="ED").SO
    return hermitian_edge(M)[0][0], hermitian_edge(M, which="LA")[0][0]


def _moments_ed(self, h, delta, nsamples):
    """The exact moments from the full spectrum up to ED_FULL_DIM, and a
    stochastic trace with complex Gaussian vectors above it."""
    import scipy.sparse as sp
    M = self.toMPO(h, mode="ED").SO
    M = sp.csr_matrix(M)
    D = M.shape[0]
    if D <= ED_FULL_DIM:
        es = _full_spectrum(M)
        emin, emax = (_whole_band_ed(self, h) if self.conserved_sector
                      else (es[0], es[-1]))
        centre, scale = _axis(emin, emax, delta)
        npol = _npol(self, scale, delta)
        x = (es - centre)/scale
        mus = _cheb_mean(x, npol)
        return (mus, None, (emin, emax, centre, scale),
                {"dimension": D, "route": "full spectrum",
                 "nmoments": npol}, None)
    from .algebra.algebra import hermitian_edge
    if self.conserved_sector:
        emin, emax = _whole_band_ed(self, h)
    else:
        emin = hermitian_edge(M)[0][0]
        emax = hermitian_edge(M, which="LA")[0][0]
    centre, scale = _axis(emin, emax, delta)
    npol = _npol(self, scale, delta)
    Hn = (M - centre*sp.identity(D, format="csr"))/scale
    rng = np.random.default_rng()
    draws = []
    for _ in range(nsamples):
        v = rng.normal(size=D) + 1j*rng.normal(size=D)
        v /= np.linalg.norm(v)
        draws.append(_sparse_moments(Hn, v, npol))
    draws = np.array(draws)
    return (draws.mean(0), draws, (emin, emax, centre, scale),
            {"dimension": D, "route": "random vectors",
             "samples": nsamples, "nmoments": npol}, None)


def _full_spectrum(M):
    """The ascending eigenvalues of the sparse Hermitian M: a dense solve
    per symmetry block (edtk/eigenblocks.py), in float64 when M is real."""
    from .algebra.algebra import _real_matrix
    from .edtk import eigenblocks
    Mr = _real_matrix(M)
    if Mr is not None:
        M = Mr
    blocks = eigenblocks.find_blocks(M) if eigenblocks.use_blocks else None
    if blocks is None:
        return np.linalg.eigvalsh(M.toarray())
    return np.sort(np.concatenate(
        [np.linalg.eigvalsh(b)
         for b in eigenblocks._dense_blocks(M, blocks)]))


def _cheb_mean(x, npol):
    t0 = np.ones_like(x)
    t1 = x.copy()
    out = [1.0, float(np.mean(t1))]
    for _ in range(2, npol):
        t0, t1 = t1, 2.0*x*t1 - t0
        out.append(float(np.mean(t1)))
    return np.array(out[:npol])


def _sparse_moments(Hn, v, npol):
    t0 = v.copy()
    t1 = Hn @ v
    out = [np.vdot(v, t0).real, np.vdot(v, t1).real]
    for _ in range(2, npol):
        t0, t1 = t1, 2.0*(Hn @ t1) - t0
        out.append(np.vdot(v, t1).real)
    return np.array(out[:npol])


def _moments_dmrg(self, h, delta, nsamples, state_maxm):
    """Moments averaged over random MPS, on one Chebyshev axis fixed from
    the DMRG band edges."""
    from . import kpmdmrg
    kpm_m = _kpm_bond(self)
    if state_maxm >= kpm_m:
        new = max(1, kpm_m//8)
        warnings.warn(
            "get_dos: state_maxm=%d is not below the bond dimension of the "
            "Chebyshev vectors (kpmmaxm, now %d), and the first Chebyshev "
            "step multiplies the bond dimension by that of H, so every "
            "draw would be cut from the start; drawing at state_maxm=%d "
            "instead" % (state_maxm, kpm_m, new), DOSWarning,
            stacklevel=STACK)
        state_maxm = new
    emin, emax, centre, scale, npol = _band_and_axis(self, h, delta)
    X = ((h - centre)/scale).simplify()
    draws, gaps, first = [], [], []
    for _ in range(nsamples):
        wf = _draw(self, state_maxm)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            given = self.kpmmaxm
            self.kpmmaxm = kpm_m
            try:
                mus = kpmdmrg.general_kpm_moments_cpp_ext(
                    self, X, wf, wf, npol, self.kpm_accelerate)
            finally:
                self.kpmmaxm = given
        for w in caught:
            text = str(w.message)
            if issubclass(w.category, RuntimeWarning) and \
                    text.startswith("KPM:"):
                continue
            warnings.warn_explicit(w.message, w.category, w.filename,
                                   w.lineno)
        gaps.append(_doubling_gap(self))
        mus = np.asarray(mus)
        # the first two moments against the exact ones, <r|r> and the MPO
        # bracket <r|X|r>, which a recursion cut down to a single delta
        # function misses while its doubling gap is 1e-14
        norm = complex(wf.dot(wf))
        mu1 = _bracket(self, X, wf)
        miss = max(abs(complex(mus[0]) - norm),
                   abs(complex(mus[1]) - mu1))/abs(norm)
        if miss > kpmdmrg.KPM_DOUBLING_TOL:
            first.append(float(miss))
        draws.append(np.real(mus)[:npol])
    draws = np.array(draws)
    if first:
        warnings.warn(
            "get_dos: in %d of %d draws the first two Chebyshev moments "
            "differ from their exact values by up to %.2e of the total "
            "weight, so the Chebyshev vectors are cut from the start; raise "
            "kpmmaxm (now %d)" % (len(first), nsamples, max(first), kpm_m),
            DOSWarning, stacklevel=STACK)
    cost = {"samples": nsamples, "nmoments": npol, "kpmmaxm": kpm_m,
            "state_maxm": state_maxm, "route": "random MPS",
            "first_moment_gaps": first}
    return draws.mean(0), draws, (emin, emax, centre, scale), cost, gaps


def _assemble(self, mus, draws, band, cost, gaps, es, kernel, info):
    from .algebra.kpm import generate_profile
    emin, emax, centre, scale = band
    if es is None:
        # 5% of the band, or the tails of a level where delta sets the axis
        width = emax - emin
        pad = max(0.05*width, min(0.5*scale, 0.9*(scale - 0.5*width)))
        es = np.linspace(emin - pad, emax + pad, 400)
    es = np.asarray(es, dtype=float)
    x = (es - centre)/scale
    inside = np.abs(x) < 1.0
    xi = x[inside]

    def profile(m):
        out = np.zeros(len(es))
        if len(xi):
            out[inside] = np.real(generate_profile(
                np.asarray(m, dtype=complex), xi, use_fortran=False,
                kernel=kernel))/scale
        return out

    rho = profile(mus)
    stderr = None
    if draws is not None and len(draws) > 1:
        per = np.array([profile(m) for m in draws])
        stderr = per.std(0, ddof=1)/np.sqrt(len(draws))
        peak = int(np.argmax(rho))
        if rho[peak] > 0.0 and stderr[peak] > STAT_TOL*rho[peak]:
            warnings.warn(
                "get_dos: the standard error of rho at its peak is %.1f%% "
                "of it over %d random states (warned above %.0f%%); raise "
                "nsamples"
                % (100*stderr[peak]/rho[peak], len(draws), 100*STAT_TOL),
                DOSWarning, stacklevel=STACK)
    certificate, converged = None, True
    first = (cost or {}).get("first_moment_gaps") or []
    if first:
        converged = False
        certificate = max(first)
    if gaps is not None:
        known = [g for g in gaps if g is not None]
        if known:
            error = MOMENT_FACTOR*max(known)
            certificate = max(certificate or 0.0, error)
            if error > MOMENT_TOL:
                converged = False
                warnings.warn(
                    "get_dos: the Chebyshev vectors are truncated at "
                    "kpmmaxm=%d, and the moments carry an error of about "
                    "%.1e of the total weight (largest over %d draws, warned "
                    "above %.0e); this is a bias that more draws do not "
                    "remove: raise kpmmaxm, or a coarser delta needs fewer "
                    "moments" % (cost["kpmmaxm"], error,
                                 len(gaps), MOMENT_TOL),
                    DOSWarning, stacklevel=STACK)
        else:
            converged = False
            warnings.warn(
                "get_dos: no truncation certificate, since the doubling "
                "check needs the accelerated recursion (kpm_accelerate is "
                "off); the truncation at kpmmaxm=%d is not checked"
                % cost["kpmmaxm"], DOSWarning, stacklevel=STACK)
    if not info:
        return es, rho
    rep = {"stderr": stderr, "residuals": gaps,
           "certificate": certificate, "converged": converged,
           "nmoments": len(mus), "band": (float(emin), float(emax)),
           "moments": np.asarray(mus), "cost": cost}
    return es, rho, rep
