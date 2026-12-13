"""Coverage for dmrgpy.blasthreads -- the opt-in BLAS/LAPACK thread limiter.

See the module's own docstring for the measurements motivating it. These
tests deliberately assert only *behaviour* (limits applied inside, restored
after, no-op degradation when threadpoolctl is missing) and never a timing,
which would be flaky on any shared machine.
"""
import warnings

import pytest

from dmrgpy import blasthreads


def _have_threadpoolctl():
    try:
        import threadpoolctl  # noqa: F401
        return True
    except ImportError:
        return False


def test_limit_is_a_context_manager_that_restores():
    """Inside the block every threadpool reports the requested limit; after
    it, the original counts are back. Skipped rather than xfailed without
    threadpoolctl -- there is nothing to restore in that case."""
    if not _have_threadpoolctl():
        pytest.skip("threadpoolctl not installed")
    before = {(d["internal_api"], d.get("filepath")): d["num_threads"]
              for d in blasthreads.info()}
    if not before:
        pytest.skip("no threadpool-backed library loaded")
    with blasthreads.limit(1):
        inside = [d["num_threads"] for d in blasthreads.info()]
        assert inside and all(t == 1 for t in inside)
    after = {(d["internal_api"], d.get("filepath")): d["num_threads"]
             for d in blasthreads.info()}
    assert after == before


def test_limit_restores_even_when_the_block_raises():
    if not _have_threadpoolctl():
        pytest.skip("threadpoolctl not installed")
    before = [d["num_threads"] for d in blasthreads.info()]
    if not before:
        pytest.skip("no threadpool-backed library loaded")
    with pytest.raises(ValueError):
        with blasthreads.limit(1):
            raise ValueError("boom")
    assert [d["num_threads"] for d in blasthreads.info()] == before


def test_limit_is_a_no_op_without_threadpoolctl(monkeypatch):
    """Without threadpoolctl the context manager must still run the block,
    warn once, and not raise -- it is a performance aid, never a hard
    requirement."""
    monkeypatch.setattr(blasthreads, "_controller", lambda: None)
    monkeypatch.setattr(blasthreads, "_WARNED", [False])
    ran = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with blasthreads.limit(1):
            ran.append(True)
        with blasthreads.limit(1):   # second time: no further warning
            ran.append(True)
    assert ran == [True, True]
    assert sum(1 for w in caught if issubclass(w.category, RuntimeWarning)) == 1
