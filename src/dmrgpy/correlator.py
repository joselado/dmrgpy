from . import operatornames
import numpy as np


# On itensor_version="python" and 3 the profiles and the two-point loops
# below go through one sweep of the state (pyitensor/chain.py's
# sweep_measure, the algorithm of ITensorMPS.jl's expect and
# correlation_matrix, and the same kernel over the v3 site arrays in
# v3sweep.py) instead of one MPO and one contraction of the whole chain
# per vev. Set to False to take the per-term vev on every backend: that is
# the reference the sweep is checked against
# (tests/test_pyitensor_expect_sweep.py, tests/test_v3_sweep_vevs.py).
ONE_SWEEP = True


def _route(self, kwargs):
    """(session, state) for the one-sweep route, or None when the per-term
    vev answers: another backend, mode="ED" (asked or forced), a chain too
    short for DMRG, a keyword other than mode= and wf= (npow=, T=, or one
    vev() refuses), an ED state in wf=, or on v3 and
    julia_live a site type the sweep does not serve (v3sweep.SERVED_CODES)."""
    version = getattr(self, "itensor_version", None)
    if not ONE_SWEEP or version not in ("python", 3, "julia_live"):
        return None
    if set(kwargs) - {"mode", "wf"}:
        return None
    if getattr(self, "ns", 0) < 2:
        return None  # get_mode() falls back to ED, and prints it
    if self.get_mode(mode=kwargs.get("mode", "DMRG")) != "DMRG":
        return None
    if version != "python":
        from . import v3sweep
        session = v3sweep.adapter(self)
    else:
        session = getattr(self, "_session", None)
    if not hasattr(session, "sweep_measure"):
        return None
    wf = kwargs.get("wf")
    if wf is None:
        wf = self.get_gs()  # as multi_vev does
    else:
        from . import mpsinterop
        wf = mpsinterop.native(self, wf)  # as multi_vev does
        if mpsinterop.kind(wf) is None:
            return None  # an ED state, which vev() sends to the ED reader
    return session, wf if version == "julia_live" else wf.cpp_handle


def _pieces(op, cells=None):
    """op as a sum of products on one or two sites: [(c, groups)], groups
    a tuple of (0-based site, names) in the written order, names the tuple
    of one-site names multiplied there. An empty groups is a constant.
    None when a term touches three sites or more, or comes back to a site
    it has left. The names are those the operator was built with, before
    the Jordan-Wigner transform of to_terms(), since the sweep threads the
    string as AutoMPO does. With `cells`, the number of sites of every cell
    from the left (the orbitals of the interleaved spinful chain), the
    products are on one or two cells, and a name is (name, offset in the
    cell)."""
    from . import multioperator
    if type(op) != multioperator.MultiOperator:
        return None
    if cells is not None:
        where = [(k, o) for k, size in enumerate(cells) for o in range(size)]
    out = []
    for c, factors in op.to_terms(jordan_wigner_transform=False):
        groups = []
        for name, site in factors:
            if name == "Id":
                continue
            s = site - 1
            if cells is not None:
                s, offset = where[s]
                name = (name, offset)
            if groups and groups[-1][0] == s:
                groups[-1][1].append(name)
            elif len(groups) == 2 or any(g[0] == s for g in groups):
                return None
            else:
                groups.append((s, [name]))
        out.append((c, tuple((s, tuple(names)) for s, names in groups)))
    return out


def sector_part(self, op):
    """The part of op that conserves the chain's conserved sector, which
    is all of op that a state of the sector can measure: a part that
    changes a conserved charge maps the state out of the sector, so its
    expectation value is exactly zero. op itself when no sector is set or
    when op conserves the sector, None when no part of op conserves it
    (Sx, Sy or S+ in an Sz sector), and the conserving part of an
    operator of no definite charge (Sx + Sz gives Sz). The charges are
    those of the site types (multioperatortk.charge), the same rules the
    sector applies to H. op itself, measured and refused as before, when
    the split is not defined (a factor that is neither of definite charge
    nor an Sx or Sy of a site with S+ and S-)."""
    sector = getattr(self, "conserved_sector", None)
    if not sector:
        return op
    from .multioperatortk import charge
    names = tuple(sorted(sector))
    zero = tuple(0 for _ in names)
    q = charge.multioperator_charge(self, op, names)
    if q is not None:
        return op if tuple(q) == zero else None
    parts = charge.charge_components(self, op, names)
    if parts is None:
        return op
    return parts.get(zero)


def sector_vevs(self, ops, **kwargs):
    """<op> for every operator of ops by vev(), each one by its part that
    conserves the sector (sector_part), and an exact zero for an operator
    with no such part (a pairing <c c> in an Nf sector). The per-term
    counterpart of profile_vevs, for the readers that do not sweep."""
    kept = _measured_parts(self, list(ops), kwargs)
    return np.array([0j if o is None else self.vev(o, **kwargs)
                     for o in kept])


def _measured_parts(self, ops, kwargs):
    """The sector_part of every operator of ops, for the state and the
    keywords of vev() in kwargs. A power of an operator (npow=) can conserve
    the sector where the operator does not, <Sx^2> in an Sz sector, so there
    each one goes to vev() as it is. The zeros are those of a state of the
    sector: with wf= and no operator left to measure, the state is read once
    by vev(), which refuses one with weight outside the sector."""
    if kwargs.get("npow", 1) != 1:
        return ops
    kept = [sector_part(self, o) for o in ops]
    if kept and kwargs.get("wf") is not None \
            and all(o is None for o in kept):
        from .multioperator import identity
        self.vev(identity(), **kwargs)
    return kept


def real_averages(self,out,T=0.,**kwargs):
    """The averages out of Hermitian operators at the temperature T of the
    call: real, but for the thermal state of a non-Hermitian H, whose
    e^{-H/T} is not Hermitian, complex as those of vev(T=)"""
    out = np.array(out)
    if T and not self.is_hermitian(self.hamiltonian): return out
    return out.real


def profile_vevs(self, ops, **kwargs):
    """<op> for every operator of ops, by one sweep where sweep_vevs
    serves the list and by vev() otherwise. In a conserved sector each
    operator is measured by its conserving part (sector_part), and one
    with no such part gives an exact zero without a measurement, so a
    profile of Sx, Sy and Sz in an Sz sector reads 0 for the first two
    instead of raising. The profile readers of the chains go through
    here."""
    ops = list(ops)
    kept = _measured_parts(self, ops, kwargs)
    idx = [k for k, o in enumerate(kept) if o is not None]
    out = np.zeros(len(ops), dtype=np.complex128)
    if idx:
        sub = [kept[k] for k in idx]
        r = sweep_vevs(self, sub, **kwargs)
        if r is None:
            r = [self.vev(o, **kwargs) for o in sub]
        out[idx] = np.asarray(r)
    return out


def sweep_vevs(self, ops, **kwargs):
    """<op> for every operator of `ops`, normalized as vev() normalizes,
    from one sweep of the state on itensor_version="python", 3 and
    "julia_live". None when
    the per-term vev has to answer: see _route, plus an operator with a
    term on three sites or more, a fermion-odd one-site term or pair (its
    string runs to the end of the chain), and, in a conserved sector, a
    term that does not conserve the sector on its own (vev() then raises,
    or answers a sum such as Sx Sx + Sy Sy that conserves it as a sum),
    and on v3 a name the pyitensor site type does not define.

    On a chain with several sites per orbital (its site_cells, the number
    of sites of every orbital), a list with a term on three sites or more
    is measured orbital by orbital: S_i.S_j is on four spinless sites and on
    two orbitals."""
    ops = list(ops)
    if not ops:
        return None
    route = _route(self, kwargs)
    if route is None:
        return None
    session, wf = route
    cells = None
    split = [_pieces(op) for op in ops]
    if any(p is None for p in split):
        cells = getattr(self, "site_cells", None)
        if cells is None or sum(cells) != self.ns:
            return None
        split = [_pieces(op, cells) for op in ops]
        if any(p is None for p in split):
            return None
        first = np.cumsum([0] + list(cells))
    from .pyitensor.sites.base import is_fermionic
    def odd(names):
        if cells is not None: names = [x for x, _ in names]
        return sum(1 for x in names if is_fermionic(x)) % 2 == 1
    serves = getattr(session, "serves", None)
    ones, twos = {}, {}
    for pieces in split:
        for c, groups in pieces:
            if cells is None:
                factors = [(x, s+1) for s, names in groups for x in names]
            else:
                factors = [(x, int(first[k])+o+1)
                           for k, names in groups for x, o in names]
            if not session.conserves_sector(factors):
                return None
            if serves is not None and not serves(factors):
                return None
            if len(groups) == 1:
                (s, p), = groups
                if odd(p):
                    return None
                ones.setdefault(p, {})[s] = None
            elif len(groups) == 2:
                (i, p), (j, q) = groups
                if odd(p) != odd(q):
                    return None
                twos.setdefault((p, q), {})[(i, j)] = None
    ones = [(p, list(sites)) for p, sites in ones.items()]
    twos = [(p, q, list(pairs)) for (p, q), pairs in twos.items()]
    v1, v2 = session.sweep_measure(wf, ones=ones, twos=twos, cells=cells)
    one = {(p, s): v for (p, sites), vals in zip(ones, v1)
           for s, v in zip(sites, vals)}
    two = {(p, q, i, j): v for (p, q, pairs), vals in zip(twos, v2)
           for (i, j), v in zip(pairs, vals)}
    norm = session.overlap(wf, wf).real
    if not np.isfinite(norm) or norm <= 0.0:  # as groundstate.unit_copy
        raise ValueError("the state has zero norm (<wf|wf> = %r): an "
                         "expectation value of it is not defined" % (norm,))
    out = []
    for pieces in split:
        total = 0j
        for c, groups in pieces:
            if len(groups) == 0:
                total += c
            elif len(groups) == 1:
                (s, p), = groups
                total += c*one[(p, s)]/norm
            else:
                (i, p), (j, q) = groups
                total += c*two[(p, q, i, j)]/norm
        out.append(total)
    return np.array(out)


def _ladder_ss(self, pairs):
    """S_i.S_j as Sz Sz + (S+ S- + S- S+)/2 for every pair, the form whose
    every term conserves Sz, so that the sweep also serves an Sz sector.
    None unless Sx, Sy and Sz are the sites' own one-site operators and
    every site of the session (the dense pyitensor sites of the v3
    adapter) defines S+ and S-."""
    if getattr(self, "itensor_version", None) == 3:
        from . import v3sweep
        session = v3sweep.adapter(self)
    else:
        session = getattr(self, "_session", None)
    sites = getattr(session, "sites", None)
    if sites is None:
        return None
    for k in range(self.ns):
        for name, ops in (("Sx", self.Sx), ("Sy", self.Sy), ("Sz", self.Sz)):
            if _pieces(ops[k]) != [(1.0, ((k, (name,)),))]:
                return None
        try:
            sites.site_type(k+1).matrix("S+")
            sites.site_type(k+1).matrix("S-")
        except ValueError:
            return None
    op = lambda name, i: self.get_operator(name, range(self.ns)[i])
    return [op("Sz", i)*op("Sz", j)
            + 0.5*(op("S+", i)*op("S-", j) + op("S-", i)*op("S+", j))
            for (i, j) in pairs]


def get_correlator(self,pairs=[[]],name="SS",**kwargs):
    """Compute a certain static correlator in the spin chain"""
    if name=="SS":
        def getop(i,j):
            m = self.Sx[i]*self.Sx[j]
            m = m + self.Sy[i]*self.Sy[j]
            m = m + self.Sz[i]*self.Sz[j]
            return m
    else:
      namei,namej = operatornames.recognize(name) # return that one
      opi = operatornames.name2MO(namei,self)
      opj = operatornames.name2MO(namej,self)
      def getop(i,j):
          return opi[i]*opj[j]
    ops = [getop(i,j) for (i,j) in pairs]
    ladder = None
    if name=="SS" and ONE_SWEEP and getattr(self,"itensor_version",None) in ("python",3,"julia_live"):
        ladder = _ladder_ss(self,pairs)
    if ladder is not None:
        out = sweep_vevs(self,ladder,**kwargs)
        if out is not None: return out
    return profile_vevs(self,ops,**kwargs)
