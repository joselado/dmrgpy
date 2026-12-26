"""The capability table (src/dmrgpy/capabilities.py) against the rest of
the repository: ROADMAP.md shows the same statuses, every public chain
method is accounted for, and the experimental mark works.

What a status cell claims is checked by running the call in
test_capability_conformance.py; this file checks the bookkeeping.
"""
import importlib
import inspect
import os
import re
import warnings

import pytest

from dmrgpy import capabilities as cap
from dmrgpy import manybodychain

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROADMAP = os.path.join(REPO, "ROADMAP.md")
TAG = "<!-- cap:"

# These two sets can only shrink. A new public method goes into a row of
# the table, and a new row is experimental or names its gate tests; raise
# one of these numbers only with the author's word.
MAX_UNLISTED = 51
MAX_GRANDFATHERED = 67
# The method names that sit outside the gate: those of INFRASTRUCTURE, of
# UNLISTED and of the grandfathered rows. With this pin a new method
# cannot be put into one of them; it needs a row of its own, after the
# gate.
MAX_NAMES_OUTSIDE_THE_GATE = 113


def _cells(line):
    """Split a markdown table row on the bars that are not inside code."""
    out, cur, code = [], "", False
    for ch in line.rstrip("\n"):
        if ch == "`":
            code = not code
        if ch == "|" and not code:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [c.strip() for c in out[1:-1]]


def _roadmap_rows():
    """The data rows of the numbered sections of ROADMAP.md, as
    (line number, section number, key or None, status cells)."""
    rows, section = [], None
    with open(ROADMAP, encoding="utf-8") as f:
        for n, line in enumerate(f, 1):
            if line.startswith("## "):
                head = line[3:].strip()
                section = int(head[0]) if head[0].isdigit() else None
            if section is None or not line.startswith("|"):
                continue
            cells = _cells(line)
            first = cells[0]
            if set(first) <= set("-: "):
                continue  # the separator under a header
            if cells[1:4] == ["v3", "pyitensor", "Julia"]:
                continue  # a header
            key = None
            if first.startswith(TAG):
                key = first[len(TAG):first.index("-->")].strip()
            rows.append((n, section, key, tuple(cells[1:4])))
    return rows


def test_roadmap_columns_are_the_backends_of_the_table():
    """The three status columns of ROADMAP.md are BACKENDS, in order."""
    assert cap.BACKENDS == (3, "python", "julia_live")
    headers = 0
    with open(ROADMAP, encoding="utf-8") as f:
        for line in f:
            if line.startswith("|") and _cells(line)[1:4] == [
                    "v3", "pyitensor", "Julia"]:
                headers += 1
    assert headers == 6  # one table per numbered section


def test_every_roadmap_row_has_a_key_of_the_table():
    rows = _roadmap_rows()
    untagged = [n for n, _, key, _ in rows if key is None]
    assert not untagged, "ROADMAP.md rows with no <!-- cap:key -->: %s" % (
        untagged,)
    unknown = [(n, key) for n, _, key, _ in rows
               if key not in cap.CAPABILITIES]
    assert not unknown, "ROADMAP.md keys that are not in the table: %s" % (
        unknown,)


def test_every_key_of_the_table_has_one_roadmap_row():
    keys = [key for _, _, key, _ in _roadmap_rows()]
    assert len(keys) == len(set(keys)), "a key tags two rows"
    missing = sorted(set(cap.CAPABILITIES) - set(keys))
    assert not missing, "table keys with no ROADMAP.md row: %s" % (missing,)


def test_roadmap_status_cells_are_those_of_the_table():
    wrong = []
    for n, section, key, cells in _roadmap_rows():
        if key not in cap.CAPABILITIES:
            continue
        if cells != cap.roadmap_cells(key):
            wrong.append((n, key, cells, cap.roadmap_cells(key)))
        assert section == cap.CAPABILITIES[key].section, key
    assert not wrong, "ROADMAP.md line, key, cells, table: %s" % (wrong,)


def _chain_classes():
    classes = [manybodychain.Many_Body_Chain]
    for name in ("spinchain", "fermionchain", "bosonchain",
                 "parafermionchain", "mixedchain", "spinfermionchain"):
        module = importlib.import_module("dmrgpy." + name)
        for _, c in inspect.getmembers(module, inspect.isclass):
            if issubclass(c, manybodychain.Many_Body_Chain) and (
                    c.__module__ == module.__name__):
                classes.append(c)
    return classes


def _public_methods():
    names = set()
    for c in _chain_classes():
        names |= {n for n, _ in inspect.getmembers(c, callable)
                  if not n.startswith("_")}
    return names


def test_every_public_chain_method_is_accounted_for():
    """A new public method needs a row, so it gets a status per backend."""
    orphans = sorted(n for n in _public_methods() if cap.owner(n) is None)
    assert not orphans, (
        "public chain methods in no row of dmrgpy.capabilities (add each "
        "to the methods= of a row, a new row if needed): %s" % (orphans,))


def test_no_method_is_accounted_for_twice_or_is_stale():
    public = _public_methods()
    seen = {}
    for c in cap.CAPABILITIES.values():
        for m in c.methods:
            assert m not in seen, (m, c.key, seen.get(m))
            seen[m] = c.key
    for m in cap.INFRASTRUCTURE:
        assert m not in seen, (m, "INFRASTRUCTURE", seen.get(m))
        seen[m] = "INFRASTRUCTURE"
    for m in cap.UNLISTED:
        assert m not in seen, (m, "UNLISTED", seen.get(m))
        seen[m] = "UNLISTED"
    stale = sorted(set(seen) - public)
    assert not stale, "names that no chain class has: %s" % (stale,)


def test_the_gaps_of_the_table_only_shrink():
    assert len(cap.UNLISTED) <= MAX_UNLISTED
    assert len(cap.GRANDFATHERED) <= MAX_GRANDFATHERED
    outside = len(cap.INFRASTRUCTURE) + len(cap.UNLISTED) + sum(
        len(c.methods) for c in cap.CAPABILITIES.values()
        if c.key in cap.GRANDFATHERED)
    assert outside <= MAX_NAMES_OUTSIDE_THE_GATE, (
        "a new public method needs a row in _ROWS_SINCE_GATE of "
        "dmrgpy.capabilities, experimental or with its gate tests")


def _test_exists(node):
    path, _, name = node.partition("::")
    full = os.path.join(REPO, path)
    if not name or not os.path.isfile(full):
        return False
    with open(full, encoding="utf-8") as f:
        return ("def %s(" % name.split("[")[0]) in f.read()


def test_a_stable_row_names_its_gate_tests():
    """Experimental, or gate tests that exist, or older than the gate."""
    for c in cap.CAPABILITIES.values():
        if c.experimental or c.key in cap.GRANDFATHERED:
            continue
        assert c.gate, "%s is stable and names no gate test" % (c.key,)
    for c in cap.CAPABILITIES.values():
        missing = [node for node in c.gate if not _test_exists(node)]
        assert not missing, "%s: gate tests not found: %s" % (c.key, missing)


def _entry_points(c):
    """The functions behind a row: its methods on every chain class that
    has them (a mixin included), and its functions."""
    out, seen = [], set()
    for m in c.methods:
        for cls in _chain_classes():
            f = inspect.getattr_static(cls, m, None)
            if f is not None and id(f) not in seen:
                seen.add(id(f))
                out.append(("%s.%s" % (cls.__name__, m), f))
    for spec in c.functions:
        module, _, name = spec.partition(":")
        out.append((spec, getattr(
            importlib.import_module("dmrgpy." + module), name)))
    return out


def test_an_experimental_row_warns_from_every_entry_point():
    """Every method and function a row lists carries the decorator. A row
    that is reached by a keyword lists none: it warns at its branch, with
    warn_experimental, and its probe checks that
    (test_capability_conformance.py)."""
    for c in cap.CAPABILITIES.values():
        if not c.experimental:
            continue
        points = _entry_points(c)
        bare = [name for name, f in points
                if getattr(f, "__capability__", None) != c.key]
        assert not bare, (
            "%s: entry points without @capabilities.experimental(%r): %s"
            % (c.key, c.key, bare))


def test_an_experimental_row_is_warned_from_the_source():
    """Each experimental row is named by a decorator or by a call of
    warn_experimental somewhere in the package, so its mark can fire."""
    source = ""
    package = os.path.join(REPO, "src", "dmrgpy")
    for name in sorted(os.listdir(package)):
        if name.endswith(".py") and name != "capabilities.py":
            with open(os.path.join(package, name), encoding="utf-8") as f:
                source += f.read()
    for c in cap.CAPABILITIES.values():
        if c.experimental:
            named = re.search(
                r'experimental\(\s*"%s"' % re.escape(c.key), source)
            assert named, (
                "%s is experimental and nothing warns for it" % (c.key,))


def test_roadmap_names_the_experimental_rows():
    """A row of ROADMAP.md says "(experimental)" when the table does."""
    with open(ROADMAP, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("| " + TAG):
                continue
            first = _cells(line)[0]
            key = first[len(TAG):first.index("-->")].strip()
            said = "(experimental)" in first
            assert said == cap.CAPABILITIES[key].experimental, key


@pytest.fixture
def rows(monkeypatch):
    """Two rows for the mechanism, added to the table for one test."""
    status = (cap.YES, cap.YES, cap.YES)
    monkeypatch.setitem(cap.CAPABILITIES, "test.new", cap.Capability(
        "test.new", 1, status, experimental=True))
    monkeypatch.setitem(cap.CAPABILITIES, "test.stable", cap.Capability(
        "test.stable", 1, status))
    cap.reset_experimental_warnings()
    yield
    cap.reset_experimental_warnings()


def test_an_experimental_method_warns_once(rows):
    @cap.experimental("test.new")
    def method(x):
        return 2 * x

    assert method.__capability__ == "test.new"
    with pytest.warns(cap.ExperimentalWarning, match="test.new"):
        assert method(2) == 4
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert method(3) == 6  # the second call is silent
    cap.reset_experimental_warnings()
    with pytest.warns(cap.ExperimentalWarning):
        method(1)


def test_the_warning_points_at_the_caller(rows):
    @cap.experimental("test.new")
    def method():
        return None

    with pytest.warns(cap.ExperimentalWarning) as record:
        method()
    assert record[0].filename == __file__


def test_a_stable_method_does_not_warn(rows):
    @cap.experimental("test.stable")
    def method():
        return 1

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert method() == 1


def test_graduation_is_one_edit_of_the_table(rows):
    """The row is the switch: the decorator stays when a method graduates."""
    @cap.experimental("test.new")
    def method():
        return 1

    cap.CAPABILITIES["test.new"].experimental = False
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert method() == 1


def test_the_decorator_refuses_a_key_that_is_not_in_the_table():
    with pytest.raises(KeyError):
        cap.experimental("no.such.capability")


def test_status_and_supports():
    assert cap.status("gs.energy", "python") == cap.YES
    assert cap.supports("gs.energy", 3)
    assert not cap.supports("dynamical.kpm_energy_truncate", "julia_live")
    assert cap.supports("krylov.spectrum", "julia_live")  # in part
    assert cap.REFUSAL is NotImplementedError
