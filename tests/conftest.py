import os
import sys

import pytest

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


# Several processes that share one suite (run_tests.py -j N). Each process
# collects every test and, on the first test of a file, tries to create the
# marker of that file in a common folder. The one that creates it runs the
# whole file, and the others pass over it.
_CLAIMED = {}


def _is_mine(folder, path):
    if path not in _CLAIMED:
        marker = os.path.join(folder, path.replace("/", "__"))
        try:
            os.close(os.open(marker, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            _CLAIMED[path] = True
        except FileExistsError:
            _CLAIMED[path] = False
    return _CLAIMED[path]


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_protocol(item, nextitem):
    folder = os.environ.get("DMRGPY_SUITE_CLAIMS", "")
    if folder and not _is_mine(folder, item.nodeid.split("::")[0]):
        return True  # another process runs this file
