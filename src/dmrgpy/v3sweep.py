"""One sweep of a state for static profiles and two-point values on
itensor_version=3 (correlator.sweep_vevs), in NumPy over the site arrays
of the MPS.

The per-term route builds one AutoMPO per operator in C++ and contracts
the whole chain twice per vev (the value and the norm), O(N) per
operator. Here the site tensors are read once (Chain.mps_site_arrays),
the right environments are built once, and the left environment walks
the chain once; a one-site value is then O(chi^2 d^2) and the walk of
one left site and one left operator serves every pair that starts there.
The environments are built on both sides, so the gauge of the state
does not matter.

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
    """The sweep adapter of a v3 chain, or None when this chain keeps the
    per-term route (a site type outside SERVED_CODES, or a session with no
    site-array export)."""
    session = getattr(chain, "_session", None)
    if session is None or not hasattr(session, "mps_site_arrays"):
        return None
    codes = list(chain.sites)
    if not all(_served(int(c)) for c in codes):
        return None
    return V3Sweep(session, codes)


def _right_envs(A):
    """R[k] = the contraction of sites k..n-1 of ket and bra, (ket, bra)
    link indices; R[n] is the one-by-one identity."""
    n = len(A)
    R = [None]*(n+1)
    R[n] = np.ones((1, 1), dtype=complex)
    for k in range(n-1, -1, -1):
        T = np.tensordot(A[k], R[k+1], (2, 0))  # (l, s, rbra)
        R[k] = np.tensordot(T, A[k].conj(), ([1, 2], [1, 2]))
    return R


def _fold(L, A, O=None):
    """Move the left environment L (ket, bra) over one site, with the
    operator O (out, in) on it when given."""
    T = np.tensordot(L, A, (0, 0))  # (lbra, s, r)
    if O is not None:
        T = np.tensordot(T, O, (1, 1))  # (lbra, r, s_out)
        T = T.transpose(0, 2, 1)
    return np.tensordot(T, A.conj(), ([0, 1], [0, 1]))  # (r, rbra)


class V3Sweep:
    """sweep_measure, overlap, conserves_sector and serves of a v3 session,
    the surface correlator.sweep_vevs uses (pyitensor's Chain has the
    same). One instance per sweep_vevs call: the environments of a state
    are kept only between its sweep_measure and its overlap."""

    def __init__(self, session, codes):
        from .pyitensor.sites import SiteX
        self.session = session
        self.codes = list(codes)
        self.sites = SiteX(self.codes)  # dense, the basis of the export
        self._mats = {}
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
            self._graded = (names, SiteX(self.codes, conserved=list(names)))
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

    def _matrix(self, names, site, string=False):
        """The operator (out, in) of the product names[0]*names[1]*... on
        the 0-based site, times F on the right when `string` is set:
        pyitensor's Chain._sweep_matrix, transposed out of the (in, out)
        storage of sites/base.py."""
        code = self.codes[site]
        key = (names, code, string)
        M = self._mats.get(key)
        if M is None:
            st = self.sites.site_type(site+1)
            M = st.matrix(names[0])
            for x in names[1:]:
                M = st.matrix(x) @ M  # storage of a product is reversed
            if string:
                M = st.matrix("F") @ M
            M = np.ascontiguousarray(M.T)
            self._mats[key] = M
        return M

    def _adjoint(self, na, nb, site):
        ma = self._matrix(na, site)
        mb = self._matrix(nb, site)
        scale = max(1.0, float(np.max(np.abs(ma))))
        return bool(np.allclose(mb, ma.conj().T, rtol=0.0, atol=1e-14*scale))

    def sweep_measure(self, wf, ones=(), twos=()):
        """pyitensor's Chain.sweep_measure on a v3 state: `ones` a list of
        (name, sites), `twos` a list of (nameA, nameB, pairs), 0-based,
        a name a string or a tuple multiplied on one site. Returns (list
        of arrays for ones, list of arrays for twos), not renormalized."""
        from .pyitensor.chain import _odd, _op_names
        n = self.sites.length()
        ones = [(_op_names(a), [int(s) for s in sites]) for a, sites in ones]
        twos = [(_op_names(a), _op_names(b), [(int(i), int(j)) for i, j in pairs])
                for a, b, pairs in twos]

        def in_chain(s):
            if not 0 <= s < n:
                raise IndexError("sweep_measure: site %d outside the chain's "
                                 "sites 0..%d" % (s, n - 1))
        for names, sites in ones:
            if _odd(names):
                raise ValueError(
                    "sweep_measure: %s is odd under fermion parity, so its "
                    "Jordan-Wigner string runs to the end of the chain; "
                    "take it from the per-term vev" % ("*".join(names),))
            for s in sites:
                in_chain(s)
        for na, nb, pairs in twos:
            if _odd(na) != _odd(nb):
                raise ValueError(
                    "sweep_measure: the pair %s, %s mixes a fermion-odd and "
                    "an even operator, whose string runs to the end of the "
                    "chain; take it from the per-term vev"
                    % ("*".join(na), "*".join(nb)))
            for i, j in pairs:
                in_chain(i)
                in_chain(j)

        # The plan, as in pyitensor's sweep_measure. A slot is (output
        # array, index, how): how is 0 for the value, 1 for minus it, 2
        # for its conjugate.
        out1 = [np.zeros(len(sites), dtype=complex) for _, sites in ones]
        out2 = [np.zeros(len(pairs), dtype=complex) for _, _, pairs in twos]
        local, diag, walks = {}, {}, {}
        for (names, sites), arr in zip(ones, out1):
            for k, s in enumerate(sites):
                local.setdefault(s, []).append((names, (arr, k, 0)))
        for (na, nb, pairs), arr in zip(twos, out2):
            low = 1 if _odd(na) else 0
            adjoint = {}

            def adj(site):
                code = self.codes[site]
                if code not in adjoint:
                    adjoint[code] = self._adjoint(na, nb, site)
                return adjoint[code]
            for k, (a, b) in enumerate(pairs):
                if a == b:
                    diag.setdefault(a, []).append((na + nb, (arr, k, 0)))
                    continue
                if a < b:
                    key, right, how = (a, na), nb, 0
                elif adj(a) and adj(b):
                    key, right, how, a, b = (b, na), nb, 2, b, a
                else:
                    key, right, how, a, b = (b, nb), na, low, b, a
                walks.setdefault(key, {}).setdefault(b, {}).setdefault(
                    right, []).append((arr, k, how))

        def put(slot, val):
            arr, k, how = slot
            arr[k] = val if how == 0 else (-val if how == 1 else np.conj(val))

        # every matrix first, so a name with no matrix raises before any
        # contraction
        for s, items in local.items():
            for names, _ in items:
                self._matrix(names, s)
        for s, items in diag.items():
            for names, _ in items:
                self._matrix(names, s)
        for (a, left), targets in walks.items():
            self._matrix(left, a, _odd(left))
            for b, rights in targets.items():
                for right in rights:
                    self._matrix(right, b)

        A = self._arrays(wf)
        R = _right_envs(A)
        self._norm = (wf, R[0][0, 0])
        by_start = {}
        for (a, left), targets in walks.items():
            by_start.setdefault(a, []).append((left, targets))
        last = max(set(local) | set(diag) | set(by_start), default=-1)
        L = np.ones((1, 1), dtype=complex)
        for a in range(last + 1):
            for names, slot in local.get(a, ()):
                val = np.sum(_fold(L, A[a], self._matrix(names, a))*R[a+1])
                put(slot, complex(val))
            for names, slot in diag.get(a, ()):
                val = np.sum(_fold(L, A[a], self._matrix(names, a))*R[a+1])
                put(slot, complex(val))
            for left, targets in by_start.get(a, ()):
                string = _odd(left)
                run = _fold(L, A[a], self._matrix(left, a, string))
                pos = a  # run holds the sites up to pos
                for b in sorted(targets):
                    while pos < b - 1:
                        pos += 1
                        run = _fold(run, A[pos], self._matrix(("F",), pos)
                                    if string else None)
                    for right, slots in targets[b].items():
                        val = np.sum(_fold(run, A[b], self._matrix(right, b))
                                     * R[b+1])
                        for slot in slots:
                            put(slot, complex(val))
            if a < last:
                L = _fold(L, A[a])
        return out1, out2
