"""Expectation values of operators on a few sites.

<psi|O|psi> needs only the sites between the first and the last one that a
term of O acts on: what is left and right of them is the overlap <psi|psi>
up to that bond, the same for every O. These environments are kept from one
call to the next, so that a loop over the sites of a chain costs one overlap
in all, and not two for every value. A term is taken as one matrix per site
(mpobuilder._resolve_terms, Jordan-Wigner strings included), with no MPO.
"""

import numpy as np

from .blocks import site_array
from .mpobuilder import _resolve_terms

# The terms go one by one while the sites they span, summed, are at most this
# many times the length of the chain. Beyond it one sweep with an MPO is
# cheaper.
MAX_SPAN = 2
# The largest memory of the environments and the copy of the state.
MAX_BYTES = 1 << 28


def _phase(m):
    """(c, m/c) with c = 1 or 1j and the matrix real when one of them does
    it, as for Sx and Sy"""
    if not np.any(m.imag):
        return 1.0, m.real
    if not np.any(m.real):
        return 1j, m.imag
    return 1.0, m


class Environments:
    """The overlap environments of one state, E[bra link, ket link]: left[k]
    over the sites 1..k and right[k] over k+1..n, built when they are asked
    for."""

    def __init__(self, psi, old=None):
        n = self.n = psi.length()
        self.tensors = [psi.A(k) for k in range(1, n + 1)]
        same = ([a is b for a, b in zip(self.tensors, old.tensors)]
                if old is not None and old.n == n else [False]*n)
        arrs = [old.arrays[k] if same[k]
                else np.ascontiguousarray(site_array(psi, k + 1, False)[0])
                for k in range(n)]
        self.arrays = [a.real.copy() if np.iscomplexobj(a)
                       and not np.any(a.imag) else a for a in arrs]
        one = np.ones((1, 1))
        self.left, self.right = {0: one}, {n: one}
        if old is not None and old.n == n:
            # a state that differs on some sites only, a rescaled one, keeps
            # the environments that do not hold them
            head = same.index(False) if False in same else n
            tail = n - same[::-1].index(False) if False in same else 0
            self.left.update((k, E) for k, E in old.left.items() if k <= head)
            self.right.update((k, E) for k, E in old.right.items()
                              if k >= tail)
        self.norm2 = old.norm2 if all(same) else None

    @staticmethod
    def cost(psi):
        """The bytes this object can grow to for the state psi"""
        return sum(16*(T.array.size + 2*max(T.array.shape)**2)
                   for T in (psi.A(k) for k in range(1, psi.length() + 1)))

    def step(self, E, k, op=None):
        """E over the sites up to k - 1 moved over site k with op there"""
        A = self.arrays[k - 1]
        a, d, b = A.shape
        X = (E @ A.reshape(a, d*b)).reshape(-1, d, b)
        if op is not None:
            X = np.matmul(op, X)
        return A.reshape(a*d, b).conj().T @ X.reshape(-1, b)

    def upto(self, k):
        j = max(i for i in self.left if i <= k)
        E = self.left[j]
        while j < k:
            j += 1
            E = self.left[j] = self.step(E, j)
        return E

    def beyond(self, k):
        j = min(i for i in self.right if i >= k)
        E = self.right[j]
        while j > k:
            A = self.arrays[j - 1]
            a, d, b = A.shape
            X = (A.reshape(a*d, b) @ E.T).reshape(a, d*b)
            j -= 1
            E = self.right[j] = A.reshape(a, d*b).conj() @ X.T
        return E

    def term(self, mats, first, last):
        """<psi|O|psi> of the product of mats over the sites first..last"""
        E, c = self.upto(first - 1), 1.0
        for k in range(first, last + 1):
            f, m = _phase(mats[k - 1])
            c, E = c*f, self.step(E, k, m)
        return c*complex(np.sum(E*self.beyond(last)))

    def norm(self, k):
        if self.norm2 is None:
            self.norm2 = float(np.sum(self.upto(k)*self.beyond(k)).real)
        return self.norm2


def vev(ampo, psi, old=None):
    """(<psi|O|psi>/<psi|psi>, Environments of psi) for the sum of terms
    ampo, or (None, old) when one sweep with the MPO of O serves it better.
    old is what the call before returned."""
    n = psi.length()
    terms = [t for t in ampo.terms if t.coef != 0]
    if not terms or len(terms) > MAX_SPAN*n:
        return None, old
    resolved, spans = _resolve_terms(terms, ampo.sites)
    if (sum(j - i + 1 for i, j in spans) > MAX_SPAN*n
            or Environments.cost(psi) > MAX_BYTES):
        return None, old
    env = Environments(psi, old)
    total = sum(t.coef*env.term(m, i, j)
                for t, m, (i, j) in zip(terms, resolved, spans))
    return complex(total/env.norm(spans[0][1])), env
