"""Conserved-sector mode on itensor_version="julia_live".

The same Many_Body_Chain.set_conserved_sector(Nf=6)/(Sz=0)/(Nf=8,Sz=0)
API as itensor_version=3 and "python", implemented with ITensors.jl's own
QN-carrying site indices (sites_qn.jl), so the confinement is structural
as on v3: ITensorMPS's dmrg() conserves the flux of its start state
exactly, and no penalty is needed.

The chain keeps two site sets. `jlsites_dense` is the one sites.jl builds,
the chain's reference, and never changes. `jlsites` is what every MPO and
every start state is built on: the QN set while a sector is set, the dense
set otherwise. So mpo.get_MPO, mps.start_mps and excited.jl build on the
right one without knowing about sectors, and promote_to_dense()/clearing
the sector only point `jlsites` back at the dense set.

The charge bookkeeping (which names a site type offers, which basis state
carries which charge, the in-sector product state of the start, the
normalization and charge check of every operator) is pyitensor's
(pyitensor/sector.py), run over a pyitensor SiteX built from the same site
codes and used for nothing else. The two agree on units and on basis-state
order (see sites_qn.jl), so the plan it returns is the start state here
too, and an operator that breaks the sector raises the same ValueError on
both backends, before ITensors ever sees it.
"""

from ..pyitensor import sector as pysector
from ..pyitensor.sites.siteset import SiteX


def _qns(MBO):
    """The chain's sector as a sorted list of (name,target) pairs"""
    sector = getattr(MBO, "conserved_sector", None)
    return sorted((str(k), int(v)) for k, v in (sector or {}).items())


def _bookkeeping_sites(MBO, names):
    """pyitensor site set graded by `names`, for charges only. Raises the
    same ValueError pyitensor.chain.Chain.set_conserved_sector raises for a
    name no site carries, or a site that carries none of them."""
    return SiteX(list(MBO.sites), conserved=names, spins=_spins(MBO, names))


def _spins(MBO, names):
    """The spin label of every site (Many_Body_Chain._site_spins), 0 for
    none; read only when Sz or a charge that counts spin steps is fixed"""
    from ..pyitensor.sites.siteset import LABELLED
    spins = MBO._site_spins() if any(
        k == "Sz" or k in LABELLED for k in names) else None
    return [0]*len(MBO.sites) if spins is None else [int(s) for s in spins]


def apply(MBO):
    """Put the chain's conserved sector on its Julia site set, or take it
    off. Returns True when a sector is now on the site set.

    Every check runs before anything changes, so a request that fails
    (an unknown name, an empty sector, a site type with no QN version on
    this backend) leaves the chain on the site set it was on."""
    qns = _qns(MBO)
    if not qns:
        MBO.jlsites = MBO.jlsites_dense
        MBO._jl_sector_plan = None
        return False
    if (getattr(MBO, "_jl_sector_plan", None) is not None
            and getattr(MBO, "_jl_sector_qns", None) == qns):
        # already on this sector's site set: keep it, and with it the Index
        # identity of every state built on it. A rejected request puts the
        # previous sector back through here, and a fresh QN set would leave
        # the chain's state on indices its operators no longer have.
        return True
    names = [k for k, _ in qns]
    if len(set(names)) != len(names):
        raise ValueError("set_conserved_sector: repeated quantum number "
                         "in %s" % (names,))
    sites = _bookkeeping_sites(MBO, names)
    plan = even_plan(sites, qns)  # ValueError if empty
    from juliacall import convert as jlconvert
    from .juliasession import Main, to_julia_strvec
    from .sites import sites_text
    ints = lambda v: jlconvert(Main.Vector[Main.Int], [int(x) for x in v])
    charges = [q for i in range(1, len(MBO.sites) + 1)
               for st in range(1, sites.dim(i) + 1)
               for q in sites.state_charge(i, st, names)]
    jl = Main.get_sites_qn(to_julia_strvec(sites_text(MBO)),
                           to_julia_strvec(names), ints(sites.moduli(names)),
                           ints(charges))
    MBO.jlsites = jl
    MBO._jl_sector_plan = [int(s) for s in plan]
    MBO._jl_sector_qns = qns
    return True


EVEN_KEEP = 200  # partial charges per bond that even_plan() follows


def even_plan(sites, qns):
    """The product state (1-based state of every site) of the sector whose
    charge is spread most evenly along the chain: of all of them, the one
    with the least sum over the bonds of the squared distance between the
    charge to the left and its share, target*i/N. Found bond by bond, keeping
    the best path to each of the EVEN_KEEP most even partial charges.

    The plan of pysector.sector_state_plan() is the first one that adds up,
    which is a domain wall: at Sz=0 all the down spins stand on one side.
    The random circuit of random_mps does not melt it, and every sweep of
    dmrg() moves charge over one or two bonds only, so the number of sweeps
    grew with the length: a Heisenberg chain of 56 sites at Sz=0 was 3 percent
    above its ground state after nine sweeps. A charge modulo n has no share
    and does not count in the distance."""
    first = pysector.sector_state_plan(sites, qns)  # ValueError if empty
    names, n = tuple(k for k, _ in qns), sites.length()
    mod = sites.moduli(names)
    target = pysector.wrap(tuple(v for _, v in qns), mod)
    charges = [[sites.state_charge(i, st, names)
                for st in range(1, sites.dim(i) + 1)] for i in range(1, n + 1)]
    layers = [{(0,)*len(qns): (0., None, None)}]
    for i, site in enumerate(charges):
        layer = {}
        for part, (cost, _, _) in layers[-1].items():
            for st, c in enumerate(site):
                new = pysector.wrap(tuple(a + b for a, b in zip(part, c)), mod)
                d = cost + sum((x - t*(i + 1)/n)**2
                               for x, t, m in zip(new, target, mod) if not m)
                if new not in layer or d < layer[new][0]:
                    layer[new] = (d, part, st + 1)
        if len(layer) > EVEN_KEEP:
            layer = dict(sorted(layer.items(), key=lambda x: x[1][0])[:EVEN_KEEP])
        layers.append(layer)
    if target not in layers[-1]:
        return first
    at, plan = target, []
    for layer in reversed(layers[1:]):
        _, at, st = layer[at]
        plan.append(st)
    return plan[::-1]


def active(MBO):
    """True when the chain's Julia site set carries a sector"""
    return bool(_qns(MBO)) and getattr(MBO, "_jl_sector_plan", None) is not None


def fresh_noise(MBO):
    """(noise, whether it was raised) of a fresh solve. In an Sz sector of
    electrons on spinless modes every hopping skips a site, and only the
    noise term of dmrg() opens a charge that is missing on two neighboring
    bonds, so it is at least 1e-4 there, as in the open_spin_charges of
    mpscpp3/chain_session.h. With the default 1e-7 a 12-orbital Hubbard
    chain at Nf=12, Sz=0 ended 0.81 above the ground state."""
    noise = float(MBO.noise)
    if not active(MBO) or not any(_spins(MBO, [q for q, _ in _qns(MBO)])):
        return noise, False
    return max(noise, 1e-4), True


def start_state(MBO, linkdims):
    """Random MPS of link dimension `linkdims` inside the chain's sector
    (a Julia MPS), or None outside sector mode"""
    if not active(MBO):
        return None
    from .juliasession import Main
    return Main.sector_start_state(MBO.jlsites, start_plan(MBO), int(linkdims))


def random_state(MBO, plan, linkdims):
    """Random MPS of the sector around the product state plan (1-based)"""
    from juliacall import convert as jlconvert
    from .juliasession import Main
    return Main.sector_start_state(MBO.jlsites, jlconvert(
        Main.Vector[Main.Int], list(plan)), int(linkdims))


def block_plans(MBO):
    """The lowest product state of each block of a charge that H conserves
    and the sector does not fix (groundstate._sector_block_starts), 1-based;
    empty when there is no such charge or it cannot be read.

    random_mps() mixes neighboring sites only. On electrons stored as pairs
    of modes no gate of two neighbors changes the number of electrons and
    keeps both parities Pf and Ps, so the start around one product state is
    in one block, and dmrg() does not leave it: three Hubbard sites at Pf=1,
    Ps=0 ended in the state of one electron, -0.449 for an exact -2.472."""
    from ..groundstate import _sector_block_starts
    if getattr(MBO, "hamiltonian", None) is None:
        return []
    try:
        starts = _sector_block_starts(MBO)
    except (RuntimeError, ValueError, NotImplementedError, TypeError,
            AttributeError):
        return []
    if starts is None or len(starts) < 2:
        return []
    return [[int(x) + 1 for x in plan] for _, plan in starts]


def start_plan(MBO):
    """The product states of the sector that a start is built around, one
    after the other, as a Julia Vector{Int}, or None outside a sector"""
    if not active(MBO):
        return None
    from juliacall import convert as jlconvert
    from .juliasession import Main
    plans = [list(MBO._jl_sector_plan)]
    plans += [p for p in block_plans(MBO) if p not in plans]
    return jlconvert(Main.Vector[Main.Int], [s for p in plans for s in p])


def prepare_operator(MO, MBO, allow_charge=None):
    """The operator to build on the chain's site set: MO itself outside
    sector mode; inside one, MO rewritten with Sx/Sy expanded into S+/S-
    and exactly cancelling strings dropped, after checking that every
    remaining term conserves the sector (ValueError naming it otherwise,
    rather than a JuliaError from inside OpSum).

    allow_charge, a tuple over the sector's quantum numbers in sorted
    order, asks instead for an operator whose every term changes them by
    exactly that much (multioperatortk/charge.py::charged_terms): OpSum
    builds it as an MPO of that QN flux, which moves a state of the
    sector to the sector shifted by it (KPM in a sector, kpmsector.py).
    Every other caller keeps the conserving check."""
    if MBO is None or not active(MBO):
        return MO
    from ..multioperator import MultiOperator, MO2list
    qns = _qns(MBO)
    sites = _bookkeeping_sites(MBO, [k for k, _ in qns])
    terms = []
    for o in MO2list(MO):  # un-transformed names, 1-based sites
        factors = [(o[2 + 2 * k], int(o[3 + 2 * k]))
                   for k in range((len(o) - 2) // 2)]
        terms.append((complex(o[0], o[1]), factors))
    if allow_charge is None:
        terms = pysector.sector_terms(sites, qns, terms)
    else:
        from ..multioperatortk.charge import charged_terms
        terms = charged_terms(sites, tuple(k for k, _ in qns), terms,
                              allow_charge)
    out = MultiOperator(term=False)
    for c, factors in terms:
        out.new_term(c=c)
        for name, site in factors:
            out.add_operator(name, site - 1)
    return out


def promote(MBO, jlmps):
    """A Julia MPS on the sector's QN sites, converted exactly to the
    chain's dense site set; returned unchanged when it is already dense"""
    from .juliasession import Main
    if not bool(Main.mps_hasqns(jlmps)):
        return jlmps
    return Main.promote_dense_mps(jlmps, MBO.jlsites_dense)
