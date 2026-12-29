"""The tables of resolver.py against the measured routes of every case of
get_dynamical_correlator (docs/method_resolver_plan/cases.md): the method that
computes the curve, the steps that lead to it, the warnings and the refusals.
"""
import importlib
import os
import re

import numpy as np
import pytest

from dmrgpy import resolver, spinchain

CASES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))), "docs", "method_resolver_plan", "cases.md")
SECTORS = ("none", "keeps", "changes")
ERRORS = {"refused": NotImplementedError, "ValueError": ValueError}
# the choice between the two linear solvers is inside of these kernels
SOLVED_INSIDE = {"CVM": ("sweeps", "resolvent"),
                 "CVM_explicit": ("sweeps", "resolvent")}


def measured():
    """{(solver, T, hermitian, sector, submode): cell} of cases.md"""
    out, head = {}, None
    for line in open(CASES, encoding="utf-8"):
        m = re.match(r"## (DMRG|ED), T ([=>]) 0, (Hermitian|non-Hermitian) H",
                     line)
        if m:
            head = (m[1], 0. if m[2] == "=" else 0.5, m[3] == "Hermitian")
        elif head and line.startswith("| ") and "submode" not in line:
            cells = [x.strip() for x in line.strip().strip("|").split("|")]
            submode = None if cells[0] == "default" else cells[0].strip("`")
            for sector, cell in zip(SECTORS, cells[1:]):
                out[head + (sector, submode)] = cell
    return out


def chain(hermitian, sector):
    sc = spinchain.Spin_Chain([2]*4, itensor_version="python")
    h = 0
    for i in range(3):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i+1]
    for i in range(4):
        h = h + 0.3*(1 + 0.1*i)*sc.Sz[i]
    if not hermitian:
        h = h + 0.2j*sc.Sz[0]
    if sector != "none":
        sc.set_conserved_sector(Sz=0)
    sc.set_hamiltonian(h)
    return sc


def pair(sc, sector):
    if sector == "changes":
        return (sc.Sx[0] - 1j*sc.Sy[0], sc.Sx[1] + 1j*sc.Sy[1])
    return (sc.Sz[0], sc.Sz[1])


@pytest.mark.parametrize("sector", SECTORS)
@pytest.mark.parametrize("hermitian", [True, False])
def test_the_tables_give_the_measured_routes(hermitian, sector):
    sc = chain(hermitian, sector)
    wrong, n = [], 0
    for (solver, T, h, s, submode), cell in measured().items():
        if (h, s) != (hermitian, sector):
            continue
        n += 1
        case = (solver, T, submode)
        call = resolver.describe(sc, mode=solver, name=pair(sc, sector),
                                 submode=submode, T=T)
        if cell in ERRORS:
            try:
                wrong.append((case, cell, str(resolver.resolve(call))))
            except ERRORS[cell]:
                pass
            continue
        name, marks = re.match(r"(.*?)(?: \((\w+)\))?$", cell).groups()
        marks = marks or ""
        r = resolver.resolve(call)
        if submode == "EX" and "w" in marks and not T > 0.:
            # nex holds every level, which EX learns inside
            ok = r.kernel.name == "EX" and not r.steps
        else:
            left = {"leave_sector", "dense_resolvent"} & set(r.steps)
            if solver == "DMRG" and r.kernel.run.endswith(
                    (":charged_correlator", ":_nh_ex")):
                left = {"inside of the kernel"}
            ok = (name in SOLVED_INSIDE.get(r.kernel.name, ()) if solver
                  == "DMRG" and name in ("sweeps", "resolvent")
                  else name == r.kernel.name) \
                and ("s" in marks) == bool(left) \
                and ("t" in marks) == ("purify" in r.steps) \
                and ("w" in marks) == bool(r.warnings)
        if not ok:
            wrong.append((case, cell, str(r), r.warnings))
    assert n == 56
    assert not wrong
    assert not sc.computed_gs and sc.wf0 is None # nothing was solved


# cells where the code ignores info=True and the table refuses it, until step 4
IGNORED = {("EX", 0., "none"), ("EX", 0., "keeps"), ("KPM", 0.5, "none"),
           ("KPM", 0.5, "keeps"), ("KPM", 0.5, "changes")}


@pytest.mark.parametrize("sector", SECTORS)
@pytest.mark.parametrize("hermitian", [True, False])
def test_info_is_taken_by_the_resolvents(hermitian, sector):
    sc = chain(hermitian, sector)
    for (solver, T, h, s, submode), cell in measured().items():
        if (h, s) != (hermitian, sector) or cell in ERRORS:
            continue
        marks = (re.match(r".*?(?: \((\w+)\))?$", cell)[1] or "")
        call = resolver.describe(sc, mode=solver, name=pair(sc, sector),
                                 submode=submode, T=T, info=True)
        ignored = (solver == "DMRG" and not h
                   and (submode, T, s) in IGNORED)
        assert ignored <= ("n" in marks)
        if set("in") & set(marks) and not ignored:
            resolver.resolve(call)
        else:
            with pytest.raises(TypeError):
                resolver.resolve(call)


def test_the_level_of_a_non_hermitian_chain_is_its_solved_state():
    """It has a left partner, so EX takes it where a state set by hand is
    refused, and a method that needs real levels is replaced first"""
    sc = chain(False, "changes")
    kw = dict(name=pair(sc, "changes"), delta=0.1)
    for average in (dict(manifold=True), dict(dex=1e-3)):
        r = resolver.resolve(resolver.describe(sc, submode="EX", **average,
                                               **kw))
        assert str(r) == "level_average > EX per sector, L and R"
        r = resolver.resolve(resolver.describe(sc, submode="SECTOR",
                                               **average, **kw))
        assert str(r) == "complex_levels > level_average > leave_sector " \
            "> CVM_explicit"


def test_a_member_of_a_level_is_a_given_state():
    """EX of a state set by hand sums over the sectors itself, and is not the
    SECTOR sum of the solved ground state"""
    sc = chain(True, "changes")
    kw = dict(name=pair(sc, "changes"), submode="EX", delta=0.1)
    assert str(resolver.resolve(resolver.describe(sc, **kw))) \
        == "lowest_of_sector > SECTOR"
    r = resolver.resolve(resolver.describe(sc, manifold=True, **kw))
    assert str(r) == "level_average > EX per sector"


def test_a_loss_that_acts_beyond_the_sector():
    """A two-magnon loss is zero in the sector of one magnon. A pair that keeps
    the sector sees a Hermitian H, and one that leaves it does not"""
    sc = spinchain.Spin_Chain([2]*4, itensor_version="python")
    up = [0.5 + sc.Sz[i] for i in range(4)]
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] for i in range(3))
    sc.set_conserved_sector(Sz=-2)
    sc.set_hamiltonian(h - 0.3j*up[0]*up[1])

    def route(sector, **kw):
        return str(resolver.resolve(resolver.describe(
            sc, name=pair(sc, sector), **kw)))
    assert route("keeps", submode="TD") == "TD"
    assert route("changes", submode="TD") \
        == "complex_levels > leave_sector > CVM_explicit"
    assert route("keeps", submode="TD", T=0.5) \
        == "hermitian_part > purify > TD"
    # the resolvent leaves the sector, where H has complex levels
    assert route("keeps", submode="CVM") == "dense_resolvent > CVM_explicit"


def test_lists_of_pairs_and_keywords():
    sc = chain(True, "keeps")
    r = resolver.resolve(resolver.describe(
        sc, name=[pair(sc, "keeps"), pair(sc, "changes")], submode="TASK",
        delta=np.array([0.1, 0.2]), nkry=5))
    assert str(r) == "several(TASK, leave_sector > TASK)"
    with pytest.raises(TypeError):
        resolver.resolve(resolver.describe(sc, name=pair(sc, "keeps"),
                                           submode="TASK", nkyr=5))


def test_every_kernel_names_code_that_exists():
    for k in resolver.KERNELS:
        module, function = k.run.split(":")
        assert callable(getattr(importlib.import_module("dmrgpy." + module),
                                function)), k.run


@pytest.mark.parametrize("sector", SECTORS)
@pytest.mark.parametrize("hermitian", [True, False])
def test_the_chain_that_is_built_is_the_one_described(hermitian, sector):
    """A step says what the simpler call is before its chain exists, and the
    kernel is chosen on that"""
    sc, built = chain(hermitian, sector), 0
    for submode in ("CVM", "TD", "EX", "ED"):
        for average in ({}, dict(manifold=True)):
            r = resolver.resolve(resolver.describe(
                sc, mode="ED", name=pair(sc, sector), submode=submode,
                delta=0.1, **average))
            c = sc
            for build, call in r.builds:
                c, built = next(iter(build(c, call))), built + 1
            now = resolver.describe(c, mode="ED", name=pair(c, sector),
                                    submode=r.call.submode)
            for f in ("sector", "changes_charge", "given", "hermitian"):
                assert bool(getattr(now, f)) == bool(getattr(r.call, f)), \
                    (submode, str(r), f)
    assert built
