"""Which method answers a call of get_dynamical_correlator, as data.

mode="ED" goes through it. On DMRG the dispatch of Many_Body_Chain and of
dynamics.py still decides, and tests/test_resolver.py checks that the tables
below give the same routes (docs/method_resolver_plan.md).

A Kernel computes the curve of one state (or of one thermal ensemble, on ED).
A Reduction turns a call into a simpler one: T>0 into T=0 on the doubled chain,
a pair that leaves the conserved sector into the same pair on a chain without
it. resolve() applies the first reduction of REDUCTIONS that holds, starts
again from the top with the simpler call, and takes the kernel when none
holds. It reads the chain and never solves or changes it. Route.run() then
builds the chain of each step and calls the kernel.

The order of REDUCTIONS carries physics:

- complex_levels is before level_average and purify, so that a method that
  needs real levels is replaced before it is asked for a member of a level,
  which SECTOR refuses, or for a thermal state. It is asked again after
  each step, since H can be Hermitian inside of a sector and not on the chain
  without it.
- hermitian_part is before purify, since the doubled chain has no sector, and
  there a loss that needs two particles acts on the states of one.
- no_continuation is before purify: the continuation of CVMimag does not
  resolve the lines of a thermal state, which are on both sides of w=0.
- level_average is before lowest_of_sector: each member of a level is a state
  that is set by hand, and EX of such a state is not the SECTOR sum of the
  solved one.

The steps of a sector are for T=0 only and leave_sector is not for EX, so their
place after the others does not matter.
"""

from . import capabilities


class Call:
    """What a call asks for: the fields that the tables read. chain is only
    read. A field given as a function is a question that costs something (the
    Hermiticity can be an MPS probe), computed once and when it is asked."""

    FIELDS = ("chain", "solver", "backend", "submode", "T", "pair", "sector",
              "changes_charge", "hermitian", "hermitian_here",
              "hermitian_beyond", "given", "manifold", "keywords", "many")

    def __init__(self, **fields):
        assert set(fields) == set(self.FIELDS)
        self._fields = fields

    def __getattr__(self, name):
        fields = self.__dict__.get("_fields", {})
        if name not in fields:
            raise AttributeError(name)
        if callable(fields[name]):
            fields[name] = fields[name]()
        return fields[name]

    def but(self, **changes):
        """The same call with other fields"""
        return Call(**dict(self._fields, **changes))


def describe(chain, /, mode="DMRG", name=None, i=None, j=None, submode=None,
             T=0., manifold=False, **keywords):
    """The Call of chain.get_dynamical_correlator with these arguments"""
    import numpy as np
    from . import groundstate, operatornames, sectorpair
    from .algebra import algebra
    from .dynamics import is_list_of_pairs
    from .multioperatortk.staticoperator import symbolic
    if name is None:
        raise ValueError("get_dynamical_correlator: name (the two-operator "
                         "tuple) must be given")
    if T > 0. and hasattr(chain, "_thermal_chain"):
        raise NotImplementedError("resolver: a Spinon_Chain at T>0 has its own "
                                  "dispatch, which is not in the tables yet")
    # None is the default of these
    keywords = {k: v for k, v in keywords.items()
                if v is not None or k not in ("es", "wf0", "dex")}
    solver = chain.get_mode(mode=mode)
    sector = bool(getattr(chain, "conserved_sector", None))
    listed = is_list_of_pairs(name)
    if listed or np.ndim(keywords.get("delta")) > 0:
        single = dict(keywords, mode=mode, i=i, j=j, submode=submode, T=T,
                      manifold=manifold)
        if np.ndim(keywords.get("delta")) > 0: # it does not enter the choice
            single["delta"] = float(np.ravel(keywords["delta"])[0])
        many = [describe(chain, name=x, **single)
                for x in (name if listed else [name])]
        pair = None
    else:
        many = None
        pair = operatornames.str2MO(chain, name, i=0 if i is None else i,
                                    j=0 if j is None else j)
        if T > 0. or submode == "SECTOR" or sector:
            pair = [symbolic(x) for x in pair]
    changes = pair is not None and sectorpair.changes_charge(chain, pair)

    def here():
        if solver == "ED":
            return algebra.is_hermitian(chain._ed_reader().get_hamiltonian())
        return chain.is_hermitian(chain.hamiltonian)

    def beyond():
        return sectorpair.hermitian_beyond(chain) if sector else here()

    def given():
        if "wf0" in keywords:
            return True
        if solver == "ED":
            return chain._ed_reader().state_given()
        return groundstate.state_supplied(chain)
    return Call(chain=chain, solver=solver, backend=chain.itensor_version,
                submode=submode, T=T, pair=pair, sector=sector,
                changes_charge=changes,
                # of the space that the pair reaches
                hermitian=beyond if changes else here, hermitian_here=here,
                hermitian_beyond=beyond, given=given, manifold=manifold,
                keywords=keywords, many=many)


# The conditions of a kernel, each with what is said when it fails.
CONDITIONS = {
    "T=0": (lambda c: not c.T > 0., "it has no version at T>0"),
    "T>0": (lambda c: c.T > 0., "it is the thermal version"),
    "hermitian": (lambda c: c.hermitian,
                  "it needs a Hermitian Hamiltonian"),
    "non_hermitian": (lambda c: not c.hermitian,
                      "it is the version for a non-Hermitian Hamiltonian"),
    "keeps_charge": (lambda c: not c.changes_charge,
                     "the pair changes the charge of the conserved sector"),
    "changes_charge": (lambda c: c.changes_charge,
                       "the pair keeps the charge of the conserved sector"),
    "solved_state": (lambda c: not c.given,
                     "the state of the chain was given by hand"),
    "given_state": (lambda c: c.given, "the state of the chain is the solved "
                    "one"),
    "hermitian_beyond": (lambda c: c.hermitian_beyond,
                         "it needs a Hermitian Hamiltonian outside of the "
                         "conserved sector too"),
}


class Kernel:
    """One method. name is the one of the route, submodes the names it answers
    to, needs keys of CONDITIONS, keywords the ones it takes besides name= and
    es=, run "module:function" of the code, called with the chain, name= and the
    keywords, and with the fields of the call that follow the function there
    (mode, T, submode). row is its row of capabilities.py, which says on which
    backend it runs, None on ED, and v2 whether it runs on itensor_version=2,
    which has no column there."""
    __slots__ = ("name", "solver", "submodes", "needs", "keywords", "run",
                 "passes", "row", "v2")

    def __init__(self, name, solver, submodes, needs, keywords, run, row=None,
                 v2=False):
        assert set(needs) <= set(CONDITIONS)
        self.name, self.solver = name, solver
        self.run, *self.passes = run.split()
        self.submodes, self.needs = submodes.split(), needs
        self.keywords = keywords.split()
        self.row, self.v2 = row, v2

    def takes(self, call):
        """Whether the call is in the domain, on any backend"""
        return (call.solver == self.solver and call.submode in self.submodes
                and all(CONDITIONS[n][0](call) for n in self.needs))

    def runs_on(self, backend):
        if self.solver == "ED":
            return True
        if backend == 2:
            return self.v2
        return capabilities.supports(self.row, backend)

    def __call__(self, chain, call):
        """The curve of the call on the chain"""
        from importlib import import_module
        module, function = self.run.split(":")
        fields = {"mode": call.solver, "T": call.T, "submode": call.submode}
        return getattr(import_module("." + module, __package__), function)(
            chain, name=call.pair, **{k: fields[k] for k in self.passes},
            **{k: v for k, v in call.keywords.items()
               if k == "es" or k in self.keywords})


_KPM = "delta kernel hodc_order hodc_eta"
_NHKPM = "delta E_max n kernel"
_FOURIER = ("delta dt nt window factor damping_periods damping predict "
            "lp_order lp_extend_factor lp_fit_start_fraction "
            "lp_max_pole_radius")
_TD = _FOURIER + " split restart" # which change nothing on ED
_EXCITED = "delta nex scale method noise nguard"
_SECTOR = ("delta nex sector conserve return_poles weight_tol quiet scale "
           "method noise nguard")
_TASK = ("delta nkry return_poles variance pad_bonds expand_bonds "
         "expand_rounds")

KERNELS = (
    # -- DMRG, every one at T=0: a thermal state is a state of another chain
    Kernel("KPM", "DMRG", "KPM", ("T=0", "keeps_charge", "hermitian"),
           _KPM, "kpmdmrg:get_dynamical_correlator", "dynamical.kpm", v2=True),
    Kernel("KPM per sector", "DMRG", "KPM",
           ("T=0", "changes_charge", "hermitian"),
           _KPM, "kpmsector:dynamical_correlator", "dynamical.kpm"),
    Kernel("NH-KPM", "DMRG", "KPM", ("T=0", "keeps_charge", "non_hermitian"),
           _NHKPM, "nonhermitian.kpm:dynamical_correlator_nhkpm",
           "dynamical.kpm_non_hermitian"),
    Kernel("NH-KPM", "DMRG", "KPM",
           ("T=0", "changes_charge", "non_hermitian"),
           _NHKPM, "nonhermitian.kpm:charged_correlator",
           "dynamical.kpm_non_hermitian"),
    Kernel("TD", "DMRG", "TD", ("T=0", "keeps_charge", "hermitian"),
           _TD, "timedependent:dynamical_correlator",
           "dynamical.td", v2=True),
    Kernel("TDZ", "DMRG", "TDZ", ("T=0", "keeps_charge", "hermitian"),
           _FOURIER + " alpha0 n_max tmax", "tdz:dynamical_correlator_tdz",
           "dynamical.tdz", v2=True),
    # which linear solver runs (the sweeps, a conjugate gradient, BiCGSTAB)
    # follows cvm_solver, the sector and the operators, inside of these two
    Kernel("CVM", "DMRG", "CVM", ("T=0", "keeps_charge", "hermitian"),
           "delta info", "cvm:dynamical_correlator", "dynamical.cvm",
           v2=True),
    Kernel("CVM_explicit", "DMRG", "CVM_explicit",
           ("T=0", "keeps_charge"), "delta info",
           "nonhermitian.dynamics:dynamical_correlator_cvm_explicit",
           "dynamical.cvm_explicit", v2=True),
    Kernel("CVM_explicit", "DMRG", "CVM",
           ("T=0", "keeps_charge", "non_hermitian"), "delta info",
           "nonhermitian.dynamics:dynamical_correlator_cvm_explicit",
           "dynamical.cvm_explicit", v2=True),
    Kernel("CVMimag", "DMRG", "CVMimag",
           ("T=0", "keeps_charge", "hermitian"), "delta info",
           "cvm:dynamical_correlator_analytic_continuation",
           "dynamical.cvm_explicit", v2=True),
    Kernel("ROOTN", "DMRG", "ROOTN", ("T=0", "keeps_charge", "hermitian"),
           "delta N nkry", "rootndmrg:dynamical_correlator",
           "dynamical.rootn", v2=True),
    Kernel("TASK", "DMRG", "TASK", ("T=0", "keeps_charge", "hermitian"),
           _TASK, "taskdmrg:dynamical_correlator", "dynamical.task"),
    Kernel("maxent", "DMRG", "maxent", ("T=0", "keeps_charge", "hermitian"),
           "n bnds", "distribution:dynamical_correlator_positive_defined",
           "dynamical.maxent", v2=True),
    Kernel("EX", "DMRG", "EX", ("T=0", "keeps_charge"),
           _EXCITED, "dcex:dynamical_correlator", "dynamical.ex", v2=True),
    Kernel("EX, thermal", "DMRG", "EX", ("T>0", "keeps_charge", "hermitian"),
           _EXCITED, "dcex:thermal_correlator", "thermal.dynamical"),
    Kernel("EX per sector", "DMRG", "EX",
           ("T=0", "changes_charge", "hermitian", "given_state"),
           _EXCITED + " purify weight_tol", "sectorpair:lowest_states",
           "dynamical.ex"),
    Kernel("EX per sector", "DMRG", "EX",
           ("T>0", "changes_charge", "hermitian"),
           _EXCITED + " purify weight_tol", "sectorpair:lowest_states",
           "thermal.dynamical"),
    Kernel("EX per sector, L and R", "DMRG", "EX",
           ("T=0", "changes_charge", "non_hermitian", "solved_state"),
           "delta nex", "sectorpair:_nh_ex", "dynamical.ex"),
    Kernel("SECTOR", "DMRG", "SECTOR", ("T=0", "hermitian_beyond"),
           _SECTOR, "sectordc:dynamical_correlator", "dynamical.sector"),

    # -- ED at T=0. An exact state has nothing to truncate, so TASK and
    # CVMimag are the resolvent and the contour of TDZ is real time
    Kernel("KPM", "ED", "KPM", ("T=0", "keeps_charge", "hermitian"),
           _KPM + " wf0", "edtk.dynamics:kpm_of_state"),
    Kernel("KPM per sector", "ED", "KPM",
           ("T=0", "changes_charge", "hermitian"),
           _KPM + " wf0", "kpmsector:dynamical_correlator mode"),
    Kernel("NH-KPM", "ED", "KPM", ("T=0", "keeps_charge", "non_hermitian"),
           _NHKPM + " wf0", "edtk.dynamics:nhkpm_of_state"),
    Kernel("NH-KPM", "ED", "KPM", ("T=0", "changes_charge", "non_hermitian"),
           _NHKPM, "nonhermitian.kpm:charged_correlator mode"),
    Kernel("TD", "ED", "TD", ("T=0", "keeps_charge", "hermitian"),
           _TD + " wf0", "edtk.dynamics:time_of_state"),
    Kernel("TD", "ED", "TDZ", ("T=0", "keeps_charge", "hermitian"),
           _TD + " alpha0 n_max tmax wf0",
           "edtk.dynamics:contour_of_state"),
    Kernel("resolvent", "ED", "INV CVMimag TASK",
           ("T=0", "keeps_charge", "hermitian"), "delta rtol wf0",
           "edtk.dynamics:inverse_of_state"),
    Kernel("resolvent", "ED", "CVM CVM_explicit",
           ("T=0", "keeps_charge", "hermitian"), "delta rtol wf0",
           "edtk.dynamics:resolvent_of_state"),
    Kernel("resolvent", "ED", "CVM CVM_explicit INV",
           ("T=0", "keeps_charge", "non_hermitian"), "delta info wf0",
           "edtk.dynamics:nh_resolvent_of_state"),
    Kernel("ROOTN", "ED", "ROOTN", ("T=0", "keeps_charge", "hermitian"),
           "delta N nkry wf0", "edtk.dynamics:rootn_of_state"),
    Kernel("sum", "ED", "ED",
           ("T=0", "keeps_charge", "hermitian", "solved_state"),
           "delta dex", "edtk.dynamics:sum_of_level"),
    Kernel("sum", "ED", "ED",
           ("T=0", "keeps_charge", "hermitian", "given_state"),
           "delta wf0", "edtk.dynamics:sum_of_state"),
    Kernel("sum", "ED", "ED",
           ("T=0", "changes_charge", "hermitian", "solved_state"),
           "delta dex", "sectorpair:_lehmann_ed"),
    Kernel("sum", "ED", "ED", ("T=0", "keeps_charge", "non_hermitian"),
           "delta wf0", "edtk.dynamics:nh_sum_of_state"),
    Kernel("maxent", "ED", "maxent", ("T=0", "keeps_charge", "hermitian"),
           "n bnds", "distribution:dynamical_correlator_positive_defined mode"),
    Kernel("EX", "ED", "EX", ("T=0", "keeps_charge"),
           _EXCITED + " wf0", "edtk.dynamics:excited_of_state"),
    Kernel("EX per sector", "ED", "EX",
           ("T=0", "changes_charge", "hermitian", "given_state"),
           _EXCITED + " purify weight_tol wf0",
           "sectorpair:lowest_states mode"),
    Kernel("EX per sector, L and R", "ED", "EX",
           ("T=0", "changes_charge", "non_hermitian", "solved_state"),
           "delta nex", "sectorpair:_nh_ex mode"),
    Kernel("SECTOR", "ED", "SECTOR", ("T=0", "hermitian_beyond"),
           _SECTOR, "sectordc:correlator_on mode"),

    # -- ED at T>0, on the thermal ensemble; the pair can leave the sector
    Kernel("KPM", "ED", "KPM", ("T>0", "hermitian"),
           _KPM, "sectorpair:thermal_ed T submode"),
    Kernel("TD", "ED", "TD", ("T>0", "hermitian"),
           _TD, "sectorpair:thermal_ed T submode"),
    Kernel("TD", "ED", "TDZ", ("T>0", "hermitian"),
           _TD + " alpha0 n_max tmax", "sectorpair:thermal_ed T submode"),
    Kernel("ROOTN", "ED", "ROOTN", ("T>0", "hermitian"),
           "delta N nkry", "sectorpair:thermal_ed T submode"),
    Kernel("sum", "ED", "ED INV CVM CVM_explicit CVMimag TASK",
           ("T>0", "keeps_charge", "hermitian"), "delta rtol",
           "edtk.dynamics:thermal_sum T"),
    Kernel("sum", "ED", "ED INV CVM CVM_explicit CVMimag TASK",
           ("T>0", "changes_charge", "hermitian"), "delta rtol",
           "sectorpair:_lehmann_ed T"),
    Kernel("sum", "ED", "ED INV CVM CVM_explicit", ("T>0", "non_hermitian"),
           "delta rtol", "sectorpair:nh_thermal_ed T submode"),
    Kernel("NH-KPM", "ED", "KPM", ("T>0", "non_hermitian"),
           _NHKPM, "sectorpair:nh_thermal_ed T submode"),
    Kernel("EX, thermal", "ED", "EX", ("T>0", "keeps_charge", "hermitian"),
           _EXCITED, "edtk.dynamics:thermal_excited T"),
    Kernel("EX per sector", "ED", "EX",
           ("T>0", "changes_charge", "hermitian"),
           _EXCITED + " purify weight_tol", "sectorpair:lowest_states mode T"),
)


def kernel_of(call):
    """The kernel whose domain holds the call, or None"""
    for k in KERNELS:
        if k.takes(call):
            return k
    return None


class Reduction:
    """One step to a simpler call. when(call) says whether it applies, to(call)
    gives the simpler call as a description (no chain is built and no state is
    solved for), warns(call) what the user is told, or None. build(chain, call)
    gives the chains that answer the simpler call, whose curves are averaged,
    or is None when it is the same chain."""
    __slots__ = ("name", "when", "to", "warns", "build")

    def __init__(self, name, when, to, warns=None, build=None):
        self.name, self.when, self.to = name, when, to
        self.warns, self.build = warns, build


# complex_levels

def _needs_real_levels(call):
    from .nonhermitian.dynamics import HERMITIAN_ONLY
    if call.submode is None:
        # the exact sum of ED, or the non-Hermitian KPM, named by its E_max=
        if (call.solver == "ED" and call.T > 0.) or "E_max" in call.keywords:
            return False
    elif not (call.submode in HERMITIAN_ONLY
              or (call.submode == "EX" and call.T > 0.)):
        return False
    return not call.hermitian


def _to_resolvent(call):
    from .nonhermitian.dynamics import COMMON
    if call.keywords.get("return_poles"):
        raise capabilities.REFUSAL(
            "get_dynamical_correlator: submode=%r has no poles to return for "
            "a non-Hermitian Hamiltonian" % (call.submode,))
    return call.but(submode="CVM", keywords={
        k: v for k, v in call.keywords.items() if k in COMMON})


def _why_resolvent(call):
    from .nonhermitian.dynamics import COMMON, HERMITIAN_ONLY
    if call.submode is None:
        why = ("the default submode='KPM' gives a density per area of the "
               "complex plane there")
    else:
        why = "submode=%r has no version for it (%s)" % (
            call.submode, HERMITIAN_ONLY.get(
                call.submode, "its thermal sum needs orthogonal eigenstates"))
    left = sorted(set(call.keywords) - set(COMMON))
    return ("get_dynamical_correlator: the Hamiltonian is not Hermitian and "
            "%s, so submode='CVM', the resolvent at each frequency, is used "
            "instead%s. A level whose imaginary part is more than delta away "
            "from that of E_0 has no weight in its integral"
            % (why, ", without the keyword(s) " + ", ".join(left)
               if left else ""))


# level_average

def _averages(call):
    dex = call.keywords.get("dex")
    if call.manifold:
        if call.T > 0.:
            raise ValueError("get_dynamical_correlator: manifold=True is the "
                             "average at T=0; leave it out with T>0")
        if dex is not None:
            raise ValueError("get_dynamical_correlator: manifold=True averages "
                             "over the ground level and dex= over the states "
                             "below it; give one")
        return True
    if dex is None or call.T > 0.:
        return False
    if call.solver == "ED" and call.submode == "ED" \
            and call.hermitian_here:
        return False # it reads dex= off the full spectrum
    return not call.given # a state given by hand is the one measured


def _to_member(call):
    if call.submode == "SECTOR":
        raise capabilities.REFUSAL(
            "get_dynamical_correlator: submode=\"SECTOR\" measures the ground "
            "state of one sector and not a state it is given; use "
            "manifold=True or dex= with another submode")
    if call.keywords.get("return_poles") or "wf0" in call.keywords \
            or (call.keywords.get("info") and call.hermitian_here):
        raise ValueError("get_dynamical_correlator: manifold=True and dex= "
                         "return the average of the curves over a level, so "
                         "they take no state wf0= and give no poles and no "
                         "info")
    # the level of a non-Hermitian H is the solved state, with its left partner
    return call.but(manifold=False, given=call.hermitian_here, keywords={
        k: v for k, v in call.keywords.items() if k != "dex"})


def _members(chain, call):
    from .dynamicstk import groundlevel
    return groundlevel.chains(chain, call.solver, call.keywords.get("dex"),
                              call.keywords.get("delta"))


# the steps of a sector

def _dense_resolvent(call):
    from . import sectorpair
    return call.T == 0. and not call.changes_charge and \
        sectorpair.dense_resolvent(call.chain, call.solver, call.submode,
                                   call.pair) and call.sector


def _on_all_sites(call):
    """The call on the chain without the sector, which holds the same state"""
    return call.but(sector=False, changes_charge=False, given=True,
                    hermitian=lambda: call.hermitian_beyond,
                    hermitian_here=lambda: call.hermitian_beyond,
                    keywords={k: v for k, v in call.keywords.items()
                              if k != "wf0"}) # the copy holds it


def _without_sector(chain, call):
    from .sectorpair import without_sector
    return [without_sector(chain, call.solver, wf0=call.keywords.get("wf0"))]


# the submodes that measure a state in the middle of a spectrum, as the
# purified state is (thermalmps.SUBMODES without EX, which sums states of the
# chain itself)
_PURIFIED = ("KPM", "TD", "TDZ", "CVM", "CVM_explicit", "CVMimag", "ROOTN",
             "TASK")

REDUCTIONS = (
    Reduction("complex_levels", _needs_real_levels, _to_resolvent,
              _why_resolvent),
    # not a step of the route: the submode of a call that names none
    Reduction(None, lambda c: c.submode is None,
              lambda c: c.but(submode="ED" if c.solver == "ED" and c.T > 0.
                              else "KPM")),
    Reduction("level_average", _averages, _to_member, build=_members),
    Reduction("hermitian_part",
              lambda c: c.solver == "DMRG" and c.T > 0. and c.sector
              and not c.changes_charge and c.hermitian
              and not c.hermitian_beyond,
              lambda c: c.but(hermitian_beyond=True)),
    Reduction("no_continuation",
              lambda c: c.solver == "DMRG" and c.T > 0.
              and c.submode == "CVMimag",
              lambda c: c.but(submode="CVM_explicit"),
              lambda c: "submode='CVMimag': at T>0 the analytic continuation "
              "does not resolve the lines of a thermal state; "
              "submode='CVM_explicit', the resolvent at each frequency, is "
              "used instead"),
    Reduction("purify",
              lambda c: c.solver == "DMRG" and c.T > 0.
              and c.submode in _PURIFIED,
              lambda c: c.but(T=0., sector=False, changes_charge=False,
                              given=True, hermitian_beyond=c.hermitian)),
    Reduction("lowest_of_sector",
              lambda c: c.submode == "EX" and not c.T > 0.
              and c.changes_charge and not c.given and c.hermitian,
              lambda c: c.but(submode="SECTOR")),
    Reduction("dense_resolvent", _dense_resolvent, _on_all_sites,
              build=_without_sector),
    Reduction("leave_sector",
              lambda c: not c.T > 0. and c.changes_charge
              and c.submode != "EX" and kernel_of(c) is None,
              _on_all_sites, build=_without_sector),
)
# where a reduction runs, for the ones that not every backend has
_ROWS = {"purify": "thermal.dynamical"}


class Route:
    """How a call is answered: the names of the reductions in order, the
    kernel, the call that reaches it and the warnings of the steps. builds
    holds (build, the call before the step) of the steps that make a chain. For
    a list of pairs parts holds one Route each and kernel is None."""

    def __init__(self, steps, kernel, call, warnings, parts=None, builds=()):
        self.steps, self.kernel, self.call = tuple(steps), kernel, call
        self.warnings, self.parts, self.builds = warnings, parts, builds

    def run(self):
        """What the kernel returns, or (es, the average) of several states"""
        import warnings
        for w in self.warnings:
            warnings.warn(w, RuntimeWarning, stacklevel=3)

        def chains(chain, builds):
            if not builds:
                yield chain
                return
            (build, call), *rest = builds
            for c in build(chain, call):
                yield from chains(c, rest)
        out, total, n = None, 0., 0
        for chain in chains(self.call.chain, self.builds):
            out = self.kernel(chain, self.call)
            total, n = total + out[1], n + 1
        return out if n == 1 else (out[0], total/n)

    def __str__(self):
        if self.parts is not None:
            return "several(%s)" % ", ".join(str(p) for p in self.parts)
        return " > ".join(self.steps + (self.kernel.name,))


def _refuse(call):
    """The error of a call that no kernel takes"""
    from .dynamics import SUBMODES
    if call.solver == "DMRG" and not call.T > 0. \
            and call.submode not in SUBMODES:
        raise ValueError("get_dynamical_correlator: unrecognized submode %r; "
                         "expected one of %s"
                         % (call.submode, ", ".join(SUBMODES)))
    why = []
    for k in KERNELS:
        if k.solver == call.solver and call.submode in k.submodes:
            failed = [n for n in k.needs if not CONDITIONS[n][0](call)]
            why.append((len(failed), "; ".join(CONDITIONS[n][1]
                                               for n in failed)))
    works = sorted({s for k in KERNELS for s in k.submodes
                    if k.takes(call.but(submode=s))}
                   | (set(_PURIFIED) if call.solver == "DMRG" and call.T > 0.
                      and call.hermitian else set()))
    raise capabilities.REFUSAL(
        "get_dynamical_correlator: submode=%r on %s: %s. Here %s work"
        % (call.submode, call.solver, min(why)[1] if why else
           "there is no such method", ", ".join(works)))


def _check_keywords(call, kernel):
    """Refuse the keywords that the kernel does not take"""
    common = {"es"} if call.T > 0. else {"es", "dex"}
    unknown = sorted(set(call.keywords) - set(kernel.keywords) - common)
    if unknown:
        raise TypeError("get_dynamical_correlator: submode=%r on %s takes no "
                        "keyword(s) %s; it takes %s"
                        % (call.submode, call.solver, ", ".join(unknown),
                           ", ".join(kernel.keywords)))


def resolve(call):
    """The Route of a Call. It raises NotImplementedError when no method
    answers it, ValueError for a submode that does not exist, and TypeError
    for a keyword that the method does not take, all before any solve."""
    if call.many is not None:
        parts = [resolve(c) for c in call.many]
        return Route((), None, call, [w for p in parts for w in p.warnings],
                     parts)
    if call.T > 0. and "wf0" in call.keywords:
        raise ValueError("get_dynamical_correlator: give a state wf0 or a "
                         "temperature T")
    if call.T > 0. and "dex" in call.keywords:
        raise TypeError("get_dynamical_correlator: dex= is of the average "
                        "over a level at T=0; with T>0 the Boltzmann factors "
                        "weight the levels")
    steps, warnings, builds = [], [], []
    while True:
        r = next((r for r in REDUCTIONS if r.when(call)), None)
        if r is None:
            break
        assert r.name not in steps, "a step that does not simplify the call"
        if r.name in _ROWS and not (call.backend in capabilities.BACKENDS and
                capabilities.supports(_ROWS[r.name], call.backend)):
            raise capabilities.REFUSAL(
                "get_dynamical_correlator: T>0 on DMRG does not run on "
                "itensor_version=%r; use mode=\"ED\"" % (call.backend,))
        if r.name is not None:
            steps.append(r.name)
        if r.warns is not None:
            warnings.append(r.warns(call))
        if r.build is not None:
            builds.append((r.build, call))
        call = r.to(call)
    kernel = kernel_of(call)
    if kernel is None:
        _refuse(call)
    if not kernel.runs_on(call.backend):
        raise capabilities.REFUSAL(
            "get_dynamical_correlator: submode=%r does not run on "
            "itensor_version=%r" % (call.submode, call.backend))
    _check_keywords(call, kernel)
    if "delta" in call.keywords:
        from .cvm import check_delta
        check_delta(call.keywords["delta"])
    return Route(steps, kernel, call, warnings, builds=builds)
