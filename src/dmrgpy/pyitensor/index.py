"""Index: the identity/bookkeeping half of the tensor engine.

Mirrors the subset of ITensor v3's Index type that dmrgpy's mpscpp3 backend
actually uses (see mpscpp3/chain_session.h): a stable identity ("this leg,
regardless of prime level"), a prime level (distinguishes a "bra" copy of a
leg from its "ket" original after prime()/dag()), a dimension, and a small
set of string tags ("Site", "Link", plus free-form labels like "n=3" for
readability), plus -- only in conserved-sector mode -- a *charge grading*:
one integer charge per basis state, per conserved quantity.

That grading is the whole of the quantum-number bookkeeping here, and it
is deliberately much less than real ITensor v3's. A QN-carrying v3 Index
also reorders its basis states into contiguous per-charge blocks and makes
every tensor built on it block-sparse; this one only *labels* the states it
already had, leaving storage dense (see sector.py's module docstring for
what that buys and what it costs). Two consequences worth stating plainly:
the labels never affect Index equality or contraction (a graded Index and
its dense twin differ only by identity, exactly as a v3 QN site index does),
and Link indices minted by svd()/sim() stay ungraded. The one exception
is grading.py: the Link indices of a solved sector state carry the charge
of the block left of the bond, set by the pass that grades its bond
bases at the end of the solve.

Two Index objects are the "same leg" for contraction/addition purposes iff
they compare equal, which requires both the same identity and the same
prime level -- exactly ITensor's own rule (priming turns a leg into a
distinguishable one on purpose, e.g. bra vs ket copies of a physical index).
"""

import itertools
import os

_id_counter = None


def _random_ids():
    """Start the ids of this process at a random 60-bit number. An Index is
    pickled with its id, so two processes that both count from 0 give the
    same id to different legs, and a chain, an MPS or an MPO loaded from
    the other one is then contracted over the wrong legs."""
    global _id_counter
    _id_counter = itertools.count(int.from_bytes(os.urandom(8), "little") >> 4)


_random_ids()
if hasattr(os, "register_at_fork"):  # not on Windows, which does not fork
    os.register_at_fork(after_in_child=_random_ids)


_NO_TAGS = frozenset()
_PARSED = {} # a few hundred strings: "Site", "Link,l=3", ...


def _parse_tags(tags):
    if tags is None:
        return _NO_TAGS
    if isinstance(tags, str):
        out = _PARSED.get(tags)
        if out is None:
            out = frozenset(t for t in tags.split(",") if t)
            if len(_PARSED) < 4096:
                _PARSED[tags] = out
        return out
    return frozenset(tags)


class Index:
    __slots__ = ("_id", "_dim", "_tags", "_plev", "_qnnames", "_qn")

    def __init__(self, dim, tags=(), plev=0, _id=None, qnnames=None, qn=None):
        self._id = next(_id_counter) if _id is None else _id
        self._dim = int(dim)
        self._tags = _parse_tags(tags)
        self._plev = plev
        # Charge grading, conserved-sector mode only (None when off): a
        # tuple of quantum-number names, and one integer charge per name
        # per basis state -- qn[state][k] is the charge of basis state
        # `state` (0-based) under quantum number qnnames[k].
        self._qnnames = None if qnnames is None else tuple(qnnames)
        if qn is None:
            self._qn = None
        else:
            self._qn = tuple(tuple(int(c) for c in row) for row in qn)
            if len(self._qn) != self._dim:
                raise ValueError("Index: %d charge rows for a dim-%d index"
                                 % (len(self._qn), self._dim))
            nq = len(self._qnnames or ())
            if any(len(row) != nq for row in self._qn):
                raise ValueError("Index: charge rows don't match qnnames %s"
                                 % (self._qnnames,))

    @property
    def id(self):
        return self._id

    @property
    def dim(self):
        return self._dim

    @property
    def tags(self):
        return self._tags

    @property
    def plev(self):
        return self._plev

    @property
    def qnnames(self):
        """The conserved quantities this index is graded by, or None."""
        return self._qnnames

    @property
    def qn(self):
        """Per-basis-state charges (a tuple of tuples), or None when this
        index carries no grading."""
        return self._qn

    def hasqns(self):
        return self._qn is not None

    def charge(self, state):
        """The charge tuple of (0-based) basis state `state`."""
        return self._qn[state]

    def hastags(self, tagmatch):
        """True if this Index carries every tag in tagmatch (a str or iterable
        of str). None/empty matches everything -- the "no filter" case used
        throughout chain_session.h's prime(T)/noPrime(T) with no tag arg."""
        want = _parse_tags(tagmatch)
        return want <= self._tags

    def prime(self, inc=1):
        return self.setprime(self._plev + inc)

    def setprime(self, plev):
        # the fields are already in their final form, so __init__ is skipped
        out = Index.__new__(Index)
        out._id, out._dim, out._tags = self._id, self._dim, self._tags
        out._plev, out._qnnames, out._qn = plev, self._qnnames, self._qn
        return out

    def noprime(self):
        return self.setprime(0)

    def sim(self):
        """A fresh Index with the same dim/tags but a brand-new identity --
        unrelated to this one for contraction/equality purposes. Used
        whenever an algorithm must mint a new Link index (SVD splitting,
        building a product-state MPS, ...), mirroring ITensor's sim(Index)."""
        return Index(self._dim, self._tags)

    def __eq__(self, other):
        return isinstance(other, Index) and self._id == other._id and self._plev == other._plev

    def __hash__(self):
        return hash((self._id, self._plev))

    def __repr__(self):
        tagstr = ",".join(sorted(self._tags))
        qnstr = "" if self._qn is None else ",qns='{}'".format(
            ",".join(self._qnnames))
        return "Index(dim={},tags='{}',plev={},id={}{})".format(
            self._dim, tagstr, self._plev, self._id, qnstr)


def sim(index):
    return index.sim()


def reseed_id_counter_past(max_seen_id):
    """Advance the process-local id counter so the next Index() minted in
    *this* process gets an id strictly greater than max_seen_id.

    The random start of every process (_random_ids) already keeps the ids
    of two processes apart. This is the certain form of it, for the
    workers of pyitensor/metts.py's njobs>1, which receive the MPOs of
    their parent and return numbers only: an MPS sent back from a worker
    that called this could collide with what its parent builds later."""
    global _id_counter
    _id_counter = itertools.count(max_seen_id + 1)
