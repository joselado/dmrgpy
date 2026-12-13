"""The MPO build of "python", a speedup from the sixth hunt of
docs/audit_2026_12_13_hole_hunt.md that must not move a bit.

`HTerm.from_factors` sorts a term once where `HTerm.add` inserted factor
by factor. The old insertion is kept here verbatim (from c6808ec6) as the
reference for the sign of a fermionic reordering, compared bit for bit,
and the automaton still refuses an operator off the chain."""
import struct

import pytest

from dmrgpy.pyitensor import mpobuilder as mb
from dmrgpy.pyitensor.autompo import AutoMPO, HTerm
from dmrgpy.pyitensor.sites import SiteX
from dmrgpy.pyitensor.sites.base import is_fermionic


# ---------------------------------------------------------------------------
# The old construction, verbatim (HTerm.add), with only the name changed.
# ---------------------------------------------------------------------------

def _old_add(self, opname, site, x=1.0):
    idx = 0
    while idx < len(self.ops) and self.ops[idx][1] <= site:
        idx += 1
    if idx < len(self.ops) and is_fermionic(opname):
        right_ops = self.ops[idx:]
        if sum(1 for name, _ in right_ops if is_fermionic(name)) % 2 == 1:
            self.coef *= -1
    self.coef *= x
    self.ops.insert(idx, (opname, site))
    return self


# ---------------------------------------------------------------------------
# Bitwise comparisons
# ---------------------------------------------------------------------------

def _bits(c):
    """A complex number as its two doubles, so that -0.0 and 0.0 differ."""
    c = complex(c)
    return struct.pack("dd", c.real, c.imag)


def _same_hterms(old, new):
    assert len(old) == len(new)
    for a, b in zip(old, new):
        assert a.ops == b.ops
        assert [type(s) for _, s in a.ops] == [type(s) for _, s in b.ops]
        assert type(a.coef) is type(b.coef)
        assert _bits(a.coef) == _bits(b.coef)


SPIN_HALF = 2


def test_an_operator_off_the_chain_still_raises():
    sites = SiteX([SPIN_HALF]*3)
    ampo = AutoMPO.from_terms(sites, [(1.0, [("Sz", 1)]), (2.0, [("Sz", 4)])])
    with pytest.raises(IndexError, match="outside the chain's sites 1..3"):
        mb._automaton_mpo(ampo)


# ---------------------------------------------------------------------------
# HTerm.from_factors: the sign of the fermionic reordering
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("factors,sign,ops", [
    ([("C", 2), ("Cdag", 1)], -1, [("Cdag", 1), ("C", 2)]),
    ([("C", 3), ("C", 2), ("C", 1)], -1, [("C", 1), ("C", 2), ("C", 3)]),
    ([("C", 3), ("N", 2), ("Cdag", 1)], -1, [("Cdag", 1), ("N", 2), ("C", 3)]),
    ([("C", 2), ("Cdag", 2)], 1, [("C", 2), ("Cdag", 2)]),
    ([("Cdag", 4), ("C", 2), ("Cdag", 3), ("C", 1)], -1,
     [("C", 1), ("C", 2), ("Cdag", 3), ("Cdag", 4)]),
    ([("Cdagup", 3), ("Cup", 1), ("Sz", 2), ("Cdn", 1)], 1,
     [("Cup", 1), ("Cdn", 1), ("Sz", 2), ("Cdagup", 3)]),
    ([("Sz", 3), ("Sx", 1), ("Sz", 1)], 1, [("Sx", 1), ("Sz", 1), ("Sz", 3)]),
])
def test_a_fermionic_term_out_of_order_takes_its_sign(factors, sign, ops):
    """The sign, worked out by hand, is the parity of the pairs of
    fermionic factors the sort exchanges; the order is the stable sort by
    site. The old insertion gives the same, to the bit."""
    new = HTerm.from_factors(0.5, factors)
    old = HTerm(0.5)
    for name, site in factors:
        _old_add(old, name, site)
    assert new.ops == ops
    assert new.coef == sign*0.5
    _same_hterms([old], [new])
