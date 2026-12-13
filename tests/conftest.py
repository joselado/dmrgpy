import os
import sys

# Make "import dmrgpy" work when running pytest from a source checkout,
# without requiring the package to be installed / PYTHONPATH-configured.
_SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)


# The default suite and the full suite. The node ids listed in
# full_suite.txt (the v2 and julia_live cases beyond one per capability, and
# the heavy v3/"python" tests whose property a smaller default test already
# shows) run only with DMRGPY_FULL_SUITE=1, the sweep before a release. A
# node id named explicitly on the command line always runs.
_FULL_SUITE_LIST = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "full_suite.txt")


def _full_suite_ids():
    if not os.path.exists(_FULL_SUITE_LIST):
        return frozenset()
    with open(_FULL_SUITE_LIST) as fh:
        return frozenset(line.strip() for line in fh
                         if line.strip() and not line.startswith("#"))


def pytest_collection_modifyitems(config, items):
    if os.environ.get("DMRGPY_FULL_SUITE", "") not in ("", "0"):
        return
    if any("::" in str(a) for a in config.args):
        return
    listed = _full_suite_ids()
    if not listed:
        return
    keep, drop = [], []
    for item in items:
        nodeid = item.nodeid
        if nodeid in listed or nodeid.split("[")[0] in listed:
            drop.append(item)
        else:
            keep.append(item)
    if drop:
        config.hook.pytest_deselected(items=drop)
        items[:] = keep
