"""MPS exchanged between backends, sessions and storages.

A state of one chain can meet a chain on another backend (v3 and
"python"), another session of the same backend (a copy of the chain, a
chain built the same way, the same chain after setup_python() or
set_conserved_sector()), or another storage (a conserved sector or dense
sites). Every entry point that receives a state converts it here, with
no warning, into a state native to the chain it reaches, exactly except
for the import of a dense state into a sector (below)
(docs/mps_interop_plan.md):

- native(chain, wf): for an operator of the chain. The state on the
  chain's current site set: its sector sites when a sector is set, its
  dense sites otherwise. A state of dense storage enters the sector by
  the import of a dense state of definite charge (below), which raises
  when the state has weight outside the sector, unless project=True.
- common(chain, *wfs): for an operation between states (overlap, sum).
  The sector when every state is in the chain's sector, dense otherwise.

What a state is follows from its handle, never from wf.MBO, which names
the chain that made it, not where the handle lives now: the pybind MPS of
mpscpp3, pyitensor.mpscontainer.MPS ("python"), a Julia MPS (jlmps), the
pybind MPS of mpscpp2 (v2, which has no array bridge). Its site indices
tell whether it is native to the session (Chain.mps_site_set) and whether
it is stored in a sector (QN indices on v3 and julia_live, graded site
indices on "python").

The routes. A native state is returned as it is. A state of another v3
session goes by ITensor's replaceSiteInds (promote_mps for dense storage,
relabel_sector_mps for the same sector); a dense state of another
"python" session by the same relabel (sector.promote_chain). Everything
else goes by the site arrays, which every backend exports in the basis of
its site types, the same on v3, "python" and julia_live: dense onto the
dense sites, or graded into the sector.

The import into a sector grades the state with pyitensor/grading.py: a
sweep of block SVDs that gives every bond state a definite charge of the
block left of it, the entries of the last tensor off the target charge
dropped, and a block-wise sweep back. The weight it drops, read directly
as the norm of those entries (Grading.last_outside), is refused above
SECTOR_IMPORT_TOL = grading.LOSS_TOL = 1e-6 of the norm squared, the bound
the package already holds a state of a sector to (Grading.grade,
rebase_sector_mps, the settle of a "python" sector solve). Not the
rounding of a norm: a dense ground state solved at a bond dimension that
truncates is out of its sector at the level of its truncation, which the
dense SVD mixes across the charges of a degenerate group. Measured on D22
(2026-12-19), J1-J2 Heisenberg chains, three solves each: 1e-28 to 2e-23
at 24 sites and maxm 8 or 16, 1e-17 to 2e-13 at 40 sites and maxm 12, and
at 60 sites and maxm 16 4e-11 to 6e-11 on v3 and 8.8e-8 on "python";
julia_live at 24 sites and maxm 16 up to 1.3e-8 in 10 solves. Those
chains had a small field that lifts the spin multiplets. Without it, the
plain Heisenberg chain at the default maxm 64 had 3e-12 to 1e-11 outside
at 40 sites and 1.9e-9 to 3.2e-8 at 100 sites (v3 and "python"), so it
enters; at maxm 12 it had 1e-5 to 1e-4 at 40 sites and up to 4.7e-3 at
100 sites, since at a small bond dimension the variational state mixes
the singlet with the triplets, and such a state raises. The projection
lowered the energy of the 100-site state by 1.3e-6 (of -44). The sweep
is cut at the chain's cutoff: the Schmidt vectors of the leak sit on
every charge of a bond, and kept all they took the bonds from 64 to 699
and 4 GB at 100 sites (now 66 and 0.3 GB, 4 s). States held
in a sector by a backend (a solve, an operator applied, a sum, TDVP
steps, at a maxm that truncates) were at most 1.2e-19 off theirs. A state
of mixed charge is far above the bound (a ground state plus S^x_0 of it
has 0.2 outside S^z = 0), and project=True keeps the part inside. On
"python" the graded state is the native one; v3 and julia_live take the
graded arrays with one witness per bond state
(Chain::mps_from_graded_arrays, arrays.jl), from which they compute the
QN blocks.
"""

import numpy as np

from . import mps

# The largest weight outside a sector, relative to <psi|psi>, that the
# import of a state into the sector drops without a word, see the module
# docstring for the measurements: the value of pyitensor.grading.LOSS_TOL,
# written out, since importing it put all of pyitensor (18 ms) on the
# import path of every chain
SECTOR_IMPORT_TOL = 1e-6


class SectorWeightError(ValueError):
    """A state with weight outside the conserved sector of the chain it
    should enter (raised by native(); a ValueError)"""

    def __init__(self, msg, weight):
        ValueError.__init__(self, msg)
        self.weight = weight


# ---------------------------------------------------------------- handles

def kind(wf):
    """The backend a state lives on, from its handle: 3, 2, "python" or
    "julia_live"; None for a state that is not an MPS (an ED State)."""
    if hasattr(wf, "jlmps"):
        return "julia_live"
    h = getattr(wf, "cpp_handle", None)
    if h is None:
        return None
    mod = type(h).__module__ or ""
    if "mpscpp3" in mod:
        return 3
    if "mpscpp2" in mod:
        return 2
    from .pyitensor.mpscontainer import MPS as PMPS
    if isinstance(h, PMPS):
        return "python"
    return None


def _v3():
    from . import cppext
    return cppext.get_backend(3)


def export_arrays(wf):
    """The site arrays of a state, (left link, site, right link), complex
    and on the host, read by the state's own backend, with no change of
    gauge or norm; QN blocks are made dense."""
    from .mpsalgebratk.hadamard import _host
    k = kind(wf)
    if k == 3:
        ext = _v3()
        if hasattr(ext, "mps_site_arrays"):
            return _host(ext.mps_site_arrays(wf.cpp_handle))
        # an extension built before the module function: any session reads it
        n = len(wf.MBO.sites)
        return _host(ext.Chain([2]*n).mps_site_arrays(wf.cpp_handle))
    if k == "python":
        from .pyitensor.chain import _mps_arrays_lpr
        return _host(_mps_arrays_lpr(wf.cpp_handle))
    if k == "julia_live":
        from .mpsjulialive.juliasession import Main
        return _host([np.asarray(a) for a in Main.mps_site_arrays(wf.jlmps)])
    if k == 2:
        raise NotImplementedError(
            "a state of itensor_version=2 cannot leave its own session: v2 "
            "has no array bridge. Solve on itensor_version=3 or 'python' to "
            "exchange states between chains, backends or storages")
    raise TypeError("expected an MPS of a DMRG backend, got %s"
                    % type(wf).__name__)


def in_sector_storage(wf):
    """True when the site indices of a state carry charges: a state of a
    conserved sector (QN indices on v3 and julia_live, graded indices on
    "python")."""
    k = kind(wf)
    if k == 3:
        ext = _v3()
        if hasattr(ext, "mps_has_qns"):
            return bool(ext.mps_has_qns(wf.cpp_handle))
        return False
    if k == "python":
        from .pyitensor import sector as sectortk
        s = sectortk.chain_site_index(wf.cpp_handle)
        return s is not None and s.hasqns()
    if k == "julia_live":
        from .mpsjulialive.juliasession import Main
        return bool(Main.mps_hasqns(wf.jlmps))
    return False


def _site_set(chain, wf):
    """0 when wf is on the chain's current site set, 1 on its dense one
    while a sector is set, -1 otherwise; wf of the chain's backend."""
    if chain.itensor_version == "julia_live":
        if getattr(chain, "jlsites", None) is None:
            return 0  # a chain with no Julia sites to compare: as before
        from .mpsjulialive.juliasession import Main
        if Main.mps_on_sites(wf.jlmps, chain.jlsites):
            return 0
        dense = getattr(chain, "jlsites_dense", None)
        if (dense is not None and getattr(chain, "_sector_on_session", False)
                and Main.mps_on_sites(wf.jlmps, dense)):
            return 1
        return -1
    session = chain._session
    if not hasattr(session, "mps_site_set"):
        return 0  # an extension built before the classifier: as before
    return int(session.mps_site_set(wf.cpp_handle))


def _chain_backend(chain):
    """The backend whose states the chain holds, or None when it holds
    none (no session: ED, or a C++ extension that is not compiled)."""
    v = getattr(chain, "itensor_version", None)
    if v == "julia_live":
        return v
    if v in (2, 3, "python") and getattr(chain, "_session", None) is not None:
        return v
    return None


def _has_sector(chain):
    """True while the chain's session holds a conserved sector: what the
    session holds, not conserved_sector, which also names a quantum number
    only ED targets (Sz on the interleaved spinful chain, whose session
    stays sector-free), where a state would have been graded by Sz on
    spinless sites"""
    return bool(getattr(chain, "_sector_on_session", False))


def _labels(sites):
    return [str(s) for s in sites]


def check_sites(chain, wf):
    """Refuse a state of a chain with another site list (another model or
    size): its arrays may have the right dimensions and mean another
    basis, so it is never contracted."""
    src = getattr(wf, "MBO", None)
    if src is None:
        raise ValueError("this state has no chain attached (MBO is None), so "
                         "its site list cannot be checked against this chain")
    if src is chain:
        return
    here, there = getattr(chain, "sites", None), getattr(src, "sites", None)
    if here is None or there is None or _labels(here) != _labels(there):
        from .statefile import _short
        raise ValueError(
            "this state belongs to a chain with sites %s; this chain has "
            "sites %s. A state moves only between chains with the same site "
            "list" % (_short(_labels(there or [])), _short(_labels(here or []))))


# ---------------------------------------------------------------- imports

def _wrap(chain, handle):
    return mps.MPS(chain, cpp_handle=handle)


def _dense_from_arrays(chain, arrays):
    backend = _chain_backend(chain)
    if backend == "julia_live":
        from .mpsalgebra import _julia_mps
        from .mpsjulialive.juliasession import Main
        sites = getattr(chain, "jlsites_dense", None)
        if sites is None:
            sites = chain.jlsites
        return _julia_mps(chain, Main.mps_from_site_arrays(arrays, sites))
    session = chain._session
    try:
        handle = session.mps_from_site_arrays(arrays, dense=True)
    except TypeError:  # an extension built before dense=
        if _has_sector(chain):
            raise NotImplementedError(
                "this compiled mpscpp3 extension predates the exchange of "
                "states across storages; rebuild it with 'python install.py "
                "--extension-only'") from None
        handle = session.mps_from_site_arrays(arrays)
    return _wrap(chain, handle)


def _graded(chain, arrays, project, sites=None):
    """The state of the arrays graded into the chain's sector: a "python"
    MPS on the graded site set `sites` (a fresh one of the chain's site
    types when None), and the Grading. Raises SectorWeightError above the
    bound, unless project."""
    from .pyitensor.chain import Chain as PChain
    from .pyitensor.grading import Grading
    from .pyitensor.sites import SiteX
    from .pyitensor import sector as sectortk
    sector = sorted((str(k), int(v))
                    for k, v in chain.conserved_sector.items())
    names = [k for k, _ in sector]
    if sites is None:
        sites = SiteX(list(chain.sites), conserved=names,
                      spins=chain._site_spins())
    psi = PChain(list(chain.sites)).mps_from_site_arrays(arrays)
    psi = sectortk.promote_chain(psi, sites)
    psi.center = 1
    g = Grading(sites, sector)
    # cut at the chain's cutoff, as every operation on the chain is: the
    # Schmidt vectors of a small leak sit on every charge of a bond, and
    # keeping all of them grew a 100-site state at maxm 64 to bonds of 699
    # up to a tenth of the bound over the bonds: a weight the cut drops
    # never reaches last_outside, and at cutoff=1e-2 a state with 7.6e-5
    # outside entered the sector with 4e-8 read
    cut = min(float(getattr(chain, "cutoff", 0.0) or 0.0),
              SECTOR_IMPORT_TOL/(10.0*max(len(arrays), 1)))
    # and a cap of max(input bond, maxm) per bond, for a chain with
    # cutoff=0: a 40-site dense ground state at maxm 32 grew to bonds of
    # 240 there. A state of definite charge needs no more than its own
    # bond; what the cut and the cap drop counts as outside
    # (Grading.last_outside), so a leak is never hidden by them
    bond = max(max(np.shape(a)[0], np.shape(a)[-1]) for a in arrays)
    cap = max(int(bond), int(getattr(chain, "maxm", 0) or 0), 1)
    if not g._reshape(psi, np.inf, renormalize=False, uncapped=True,
                      cutoff=cut, maxdim=cap):
        raise SectorWeightError(
            "the state is zero, so it has no part in the sector %s"
            % sectortk._sector_string(sector), 1.0)
    weight = g.last_outside
    tol = SECTOR_IMPORT_TOL
    if weight > tol and not project:
        raise SectorWeightError(
            "the state has a weight %.3e outside the conserved sector %s of "
            "this chain (relative to its norm squared; the bound is %.0e). "
            "Its part in the sector is chain.import_mps(wf, project=True), "
            "or leave the sector with promote_to_dense()"
            % (weight, sectortk._sector_string(sector), tol), weight)
    return psi, g


def _witnesses(g, labels, site_q, n):
    """For every bond state of the graded state, a state of the bond left
    of its site and a basis state of the site whose charges add up to its
    left charge (0-based)."""
    out = []
    prev = np.zeros_like(g.target)
    for j in range(n):
        lab = labels[j] if j < n - 1 else g.target
        key = g.wrap_key(g._key(prev)[:, None] + g._key(site_q[j])[None, :])
        first = {}
        for a in range(key.shape[0]):
            for b in range(key.shape[1]):
                first.setdefault(int(key[a, b]), (a, b))
        wit = []
        for k in g._key(lab):
            if int(k) not in first:
                raise RuntimeError("mpsinterop: a bond state of the graded "
                                   "state has a charge no state left of it "
                                   "reaches")
            wit.append(first[int(k)])
        out.append(wit)
        prev = lab
    return out


def _graded_arrays(chain, arrays, project):
    """The graded site arrays of the state, on the host, and the witnesses
    of the charges of its bond states, for a backend that builds the QN
    blocks itself (v3, julia_live)"""
    from .pyitensor.grading import _site_array
    from .mpsalgebratk.hadamard import _host
    psi, g = _graded(chain, arrays, project)
    n = psi.length()
    arrs, labels = [], []
    for i in range(1, n + 1):
        arr, _, _, right = _site_array(psi, i)
        arrs.append(arr)
        if i < n:
            labels.append(g._labels(right))
    arrs = [np.asarray(a) for a in _host(arrs)]
    _drop_unreached(g, arrs, labels, g.site_q)
    return arrs, _witnesses(g, labels, g.site_q, n)


def _drop_unreached(g, arrs, labels, site_q):
    """Take out, in place, the bond states whose charge no state left of
    them reaches. Their column is zero, so the state does not change. The
    backward sweep of the grading leaves some when the only state left of
    them had a weight at rounding (a dense v3 state at cutoff 0)."""
    prev = np.zeros_like(g.target)
    for j in range(len(labels)):
        key = g.wrap_key(g._key(prev)[:, None] + g._key(site_q[j])[None, :])
        keep = np.isin(g._key(labels[j]), key)
        if not keep.all():
            arrs[j] = arrs[j][:, :, keep]
            arrs[j + 1] = arrs[j + 1][keep]
            labels[j] = labels[j][keep]
        prev = labels[j]


def _sector_from_arrays(chain, arrays, project):
    """The state of the arrays on the chain's sector sites"""
    backend = _chain_backend(chain)
    if backend == "python":
        session = chain._session
        psi, _ = _graded(chain, arrays, project, sites=session.sites)
        return _wrap(chain, psi)
    if backend == 3:
        arrs, wit = _graded_arrays(chain, arrays, project)
        session = chain._session
        if not hasattr(session, "mps_from_graded_arrays"):
            raise NotImplementedError(
                "this compiled mpscpp3 extension predates the import of a "
                "state into a conserved sector; rebuild it with 'python "
                "install.py --extension-only'")
        return _wrap(chain, session.mps_from_graded_arrays(arrs, wit))
    if backend == "julia_live":
        from .mpsalgebra import _julia_mps
        from .mpsjulialive.juliasession import Main
        arrs, wit = _graded_arrays(chain, arrays, project)
        wit = [np.array(w, dtype=np.int64).reshape(-1, 2) for w in wit]
        return _julia_mps(chain, Main.mps_from_graded_arrays(arrs, wit,
                                                             chain.jlsites))
    raise NotImplementedError("itensor_version=%r has no array bridge"
                              % (chain.itensor_version,))


def to_storage(chain, wf, target, project=False):
    """wf as a state of the chain's session, on its sector sites
    (target="sector", which needs a sector set) or on its dense sites
    (target="dense"). The same object when it is there already."""
    backend = _chain_backend(chain)
    k = kind(wf)
    if backend is None or k is None:
        return wf  # no session to convert into (ED), or an ED state
    sector = _has_sector(chain)
    if target == "sector" and not sector:
        target = "dense"
    if k == backend:
        where = _site_set(chain, wf)
        if where == 0 and (target == "sector" or not sector):
            return wf
        if where == 1 and target == "dense":
            return wf
    if backend == 2 or k == 2:
        raise NotImplementedError(
            "itensor_version=2 has no array bridge, so its states stay in "
            "their own session and it receives no other: use "
            "itensor_version=3 or 'python' to exchange states")
    check_sites(chain, wf)
    if k == backend == 3:  # another session of v3: relabel the site indices
        session = chain._session
        if target == "dense":
            return _wrap(chain, session.promote_mps(wf.cpp_handle))
        if in_sector_storage(wf):
            try:
                return _wrap(chain, session.relabel_sector_mps(wf.cpp_handle))
            except (ValueError, RuntimeError):
                pass  # another sector: graded below, which names the weight
    if k == backend == "python" and target == "dense":
        from .pyitensor import sector as sectortk
        session = chain._session
        return _wrap(chain, sectortk.promote_chain(wf.cpp_handle,
                                                   session.dense_sites))
    arrays = export_arrays(wf)
    if len(arrays) != len(chain.sites):
        raise ValueError("a state of %d sites on a chain of %d"
                         % (len(arrays), len(chain.sites)))
    if target == "dense":
        return _dense_from_arrays(chain, arrays)
    return _sector_from_arrays(chain, arrays, project)


def from_arrays(chain, arrays, project=False):
    """The state of site arrays on the chain's current site set: graded
    into its sector when one is set, dense otherwise"""
    from .mpsalgebratk.hadamard import _host
    arrays = _host(arrays)
    if len(arrays) != len(chain.sites):
        raise ValueError("a state of %d sites on a chain of %d"
                         % (len(arrays), len(chain.sites)))
    if _has_sector(chain):
        return _sector_from_arrays(chain, arrays, project)
    return _dense_from_arrays(chain, arrays)


# ------------------------------------------------------- what entries use

def native(chain, wf, project=False):
    """wf on the chain's current site set, for an operator of the chain:
    in the sector when one is set, raising SectorWeightError for weight
    outside it unless project=True, dense otherwise"""
    if wf is None:
        return None
    return to_storage(chain, wf, "sector", project=project)


def _try_sector(chain, wf):
    """wf in the chain's sector, or None when it has weight outside it or
    no sector storage to come from"""
    if kind(wf) == _chain_backend(chain) and _site_set(chain, wf) == 0:
        return wf
    if not in_sector_storage(wf):
        return None
    try:
        return to_storage(chain, wf, "sector")
    except (SectorWeightError, NotImplementedError):
        return None # weight outside the sector, or no route into it: dense


def common(chain, *wfs):
    """The states in one representation of the chain's session, for an
    operation between them: on the sector sites when every one is in the
    chain's sector (sector storage, with no weight outside the sector),
    on the dense sites otherwise. No weight is lost and nothing is
    refused, other than a state of another site list."""
    wfs = list(wfs)
    if _chain_backend(chain) is None:
        return wfs
    if all(kind(w) is None for w in wfs):
        return wfs  # ED states
    if not _has_sector(chain):
        return [to_storage(chain, w, "dense") for w in wfs]
    sectored = [_try_sector(chain, w) for w in wfs]
    if all(s is not None for s in sectored):
        return sectored
    return [to_storage(chain, w, "dense") for w in wfs]


def common_one(chain, wf):
    """common() of one state"""
    return common(chain, wf)[0]
