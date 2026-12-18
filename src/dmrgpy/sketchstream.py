"""One stream of random draws for the sketched operations of a public call.

A sketched apply, sum or MPO product (compress_method, docs/development.md
4.17) draws its random product states from a generator of seed 0 of its
own, so that one call repeats. A recursion made of separate calls then
reuses one draw at every step, and where maxm cuts, the error of the sketch
is correlated from step to step. The Taylor anneal of Thermal_Spin_Chain
ended 1.4 to 1.8 times further from ED than the density matrices, and 1.02
to 1.07 times when the steps draw differently (2026-12-18b hole hunt).

Inside `with sketch_stream(chain):` the apply, the sum and the product of
the chain's session draw from one generator, seeded with 0 at the entry
and carried over the block, so the block still repeats bit for bit
(`begin_sketch_stream`/`end_sketch_stream` of the "python" and v3
sessions). A stream inside another keeps the outer one. Where the session
has no stream (v2, julia_live, mode="ED", an older extension) the block
runs as it is.
"""

from contextlib import contextmanager


@contextmanager
def sketch_stream(chain):
    """One generator for the sketched operations of chain's session over
    the block, also closed when the block raises"""
    session = getattr(chain, "_session", None)
    if session is None or not hasattr(session, "begin_sketch_stream"):
        yield
        return
    session.begin_sketch_stream()
    try:
        yield
    finally:
        session.end_sketch_stream()
