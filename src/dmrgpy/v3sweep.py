"""One sweep of a state for static profiles and two-point values on
itensor_version=3 and "julia_live" (correlator.sweep_vevs), in NumPy over the site arrays
of the MPS.

The per-term route builds one AutoMPO per operator in C++ and contracts
the whole chain twice per vev (the value and the norm), O(N) per
operator. Here the site tensors are read once (Chain.mps_site_arrays) and
go through the kernel of the "python" backend, pyitensor/chain.py's
sweep_values: a pass from the right closes every right operator on the
rest of the chain, and the walk of one left site and one left operator
then serves every pair that starts there. The environments are built on
both sides, so the gauge of the state does not matter, and a state with no
imaginary part (a real H solved from its real start) runs in float64.

The conventions are those of pyitensor/chain.py's Chain.sweep_measure,
which are AutoMPO's, so every value is the inner(wf, MPO, wf) of the
per-term v3 vev: a one-site product is the product in the written order,
the pair i<j of two fermion-odd names is (A F)_i F...F B_j with the F of
site i acting first, the pair i>j is -(B F)_j F...F A_i, two even names
get no string, and the diagonal i=j is A then B. The one-site matrices
come from the pyitensor site types, which are transcribed from the v3
site headers. They do NOT come from one-term v3 MPOs: an MPO site array
is a block of a bond-dimension-one operator whose basis and coefficient
placement are not those of the bare operator, and a first prototype
read that way was off by order one.

A state in a conserved sector carries QN-blocked indices; it is made
dense first (Chain.promote_mps, exact), and every term is checked
against the sector as the per-term route checks it
(pyitensor/sector.py's sector_terms, the transcription of v3's own), so
an operator that breaks the sector still raises from the per-term vev.

Only the site types checked against the per-term v3 route in
tests/test_v3_sweep_vevs.py are served (SERVED_CODES); any other chain,
and any name a site type does not define, keeps the per-term route.
"""

import numpy as np

# Site-type codes (sites.py, pyitensor/sites/siteset.py) the sweep serves:
# spinless fermions, electrons, spins 1/2 to 5/2. Bosons (100 < code <
# 200) are served too. The parafermion sites (-1, -2, -3) are not.
SERVED_CODES = (0, 1, 2, 3, 4, 5, 6)


def _served(code):
    return code in SERVED_CODES or 100 < code < 200


def adapter(chain):
    """The sweep adapter of a v3 or a julia_live chain, or None when this
    chain keeps the per-term route (a site type outside SERVED_CODES, or a
    session with no site-array export)."""
    codes = list(chain.sites)
    if not all(_served(int(c)) for c in codes):
        return None
    if chain.itensor_version == "julia_live":
        return JuliaSweep(chain)
    session = getattr(chain, "_session", None)
    if session is None or not hasattr(session, "mps_site_arrays"):
        return None
    return V3Sweep(session, codes, chain._site_spins())


class V3Sweep:
    """sweep_measure, overlap, conserves_sector and serves of a v3 session,
    the surface correlator.sweep_vevs uses (pyitensor's Chain has the
    same). One instance per sweep_vevs call: the norm of a state is kept
    between its sweep_measure and its overlap."""

    def __init__(self, session, codes, spins=None):
        from .pyitensor.sites import SiteX
        self.session = session
        self.codes = list(codes)
        self.spins = spins  # of spinless modes, for the charges of a sector
        self.sites = SiteX(self.codes)  # dense, the basis of the export
        self._norm = None  # (wf, <wf|wf>) of the last sweep
        self._graded = None

    # -- sector --------------------------------------------------------
    def _sector(self):
        return sorted((str(k), int(v))
                      for k, v in self.session.conserved_sector())

    def conserves_sector(self, factors):
        """True when the product term `factors` ([(name, 1-based site),
        ...]) conserves the session's sector, by the check of the per-term
        route. Always True outside a sector."""
        sector = self._sector()
        if not sector:
            return True
        from .pyitensor import sector as sectortk
        from .pyitensor.sites import SiteX
        names = tuple(k for k, _ in sector)
        if self._graded is None or self._graded[0] != names:
            self._graded = (names, SiteX(self.codes, conserved=list(names),
                                         spins=self.spins))
        try:
            sectortk.sector_terms(self._graded[1], sector,
                                  [(1.0, list(factors))])
        except ValueError:
            return False
        return True

    def serves(self, factors):
        """Whether every name of the product term has a matrix on its site
        type here; a name only v3 knows keeps the per-term route."""
        for name, site in factors:
            try:
                self.sites.site_type(site).matrix(name)
            except ValueError:
                return False
        return True

    # -- the state -----------------------------------------------------
    def _arrays(self, wf):
        if self.session.conserved_sector():
            wf = self.session.promote_mps(wf)  # exact, dense site indices
        A = [np.asarray(a, dtype=complex)
             for a in self.session.mps_site_arrays(wf)]
        n = self.sites.length()
        if len(A) != n or any(a.ndim != 3 or a.shape[1] != self.sites.dim(k+1)
                              for k, a in enumerate(A)):
            raise ValueError("V3Sweep: the state does not match the chain's "
                             "sites")
        return A

    def overlap(self, wf1, wf2):
        if wf1 is wf2 and self._norm is not None and self._norm[0] is wf1:
            return self._norm[1]
        return self.session.overlap(wf1, wf2)

    def sweep_measure(self, wf, ones=(), twos=(), cells=None):
        """pyitensor's Chain.sweep_measure on a v3 state: `ones` a list of
        (name, sites), `twos` a list of (nameA, nameB, pairs), 0-based,
        a name a string or a tuple multiplied on one site, `cells` as
        there. Returns (list of arrays for ones, list of arrays for twos),
        not renormalized."""
        from .pyitensor import backend
        from .pyitensor.chain import SweepCells, sweep_requests, sweep_values
        with backend.host():  # the exported arrays are NumPy arrays
            ops = SweepCells(self.sites, cells)
            ones, twos = sweep_requests(ops, ones, twos)
            out1, out2, norm = sweep_values(
                ops, lambda: self._arrays(wf), ones, twos)
        self._norm = (wf, norm)
        return out1, out2


class JuliaSweep(V3Sweep):
    """The same surface on a julia_live chain, which has no session: a state
    is the MPS object, read by mpsinterop.export_arrays (dense also in a
    sector)"""

    def __init__(self, chain):
        V3Sweep.__init__(self, None, chain.sites, chain._site_spins())
        self.sector = dict(chain.conserved_sector or {})

    def _sector(self):
        return sorted(self.sector.items())

    def _arrays(self, wf):
        from .mpsinterop import export_arrays
        return [np.asarray(a, dtype=complex) for a in export_arrays(wf)]

    def overlap(self, wf1, wf2):
        if wf1 is wf2 and self._norm is not None and self._norm[0] is wf1:
            return self._norm[1]
        return wf1.dot(wf2)
