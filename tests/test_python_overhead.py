"""The Python layer around the compiled backends, made cheaper without
changing what reaches them.

Three changes are pinned here. The canonical signature of a term with one
or two factors is written out (multioperatortk/canonical.py), and has to
give the general rewrite's signature and coefficient bit for bit. The sum
of two MultiOperators no longer builds a copy it throws away. And
importing dmrgpy, or running the first one-sweep correlator, no longer
imports jax, numba, scipy.signal, scipy.interpolate or scipy.integrate,
which cost about 0.6 s of every script.
"""

import subprocess
import sys
import os

import numpy as np
import pytest

from dmrgpy import multioperator
from dmrgpy.multioperatortk import canonical


_NAMES = ["Id", "Sx", "Sy", "Sz", "Sp", "Sm", "S+", "S-", "X", "Z",
          "N", "density", "Nup", "Ndn", "Ntot", "Nupdn", "N0", "N3",
          "C", "Cdag", "Cup", "Cdagup", "Cdn", "Cdagdn",
          "A", "Adag", "Aup", "Adagup", "Adn", "Adagdn",
          "F", "Fup", "Fdn", "Sig", "Tau", "ISy", "Sx2", "made_up"]


def _battery():
    """Every one- and two-factor term over the names above, on sites in
    both orders and on one site, with coefficients of each type a term
    can carry."""
    coeffs = [1.0, -0.5, 2+3j, np.float64(0.25), np.complex128(1-1j), 3]
    terms = []
    k = 0
    for a in _NAMES:
        terms.append([coeffs[k % len(coeffs)], [a, k % 5]])
        k += 1
        for b in _NAMES:
            for (i, j) in ((0, 3), (3, 0), (2, 2)):
                terms.append([coeffs[k % len(coeffs)], [a, i], [b, j]])
                k += 1
    return terms


def _same(x, y):
    """Bitwise equality of two (signature, coefficient) pairs, type of
    the coefficient included."""
    (sx, cx), (sy, cy) = x, y
    return sx == sy and type(cx) is type(cy) and \
        np.array(cx).tobytes() == np.array(cy).tobytes()


def test_the_fast_signature_is_the_general_one_bit_for_bit():
    for term in _battery():
        fast = canonical._canonical_signature(term)
        general = canonical._canonical_signature_general(term)
        assert _same(fast, general), term


def test_a_term_of_three_factors_takes_the_general_rewrite():
    term = [1.5, ["Cdag", 3], ["Sz", 1], ["C", 0]]
    assert _same(canonical._canonical_signature(term),
                 canonical._canonical_signature_general(term))


def _general_canonical_dict(MO, monkeypatch):
    with monkeypatch.context() as m:
        m.setattr(canonical, "_canonical_signature",
                  canonical._canonical_signature_general)
        return canonical.canonical_dict(MO)


@pytest.mark.parametrize("build", ["heisenberg", "hubbard", "fermions",
                                   "bosons", "mixed", "isy", "dust"])
def test_canonical_dict_and_the_proofs_are_unchanged(build, monkeypatch):
    from dmrgpy import spinchain, fermionchain, bosonchain
    if build == "heisenberg":
        sc = spinchain.Spin_Chain(["S=1/2"]*6)
        h = sum([(1./(j-i)**2)*(sc.Sx[i]*sc.Sx[j]+sc.Sy[i]*sc.Sy[j]
                 + sc.Sz[i]*sc.Sz[j]) for i in range(6)
                 for j in range(i+1, 6)], 0) + 0.3*sum(sc.Sz)
    elif build == "hubbard":
        fc = fermionchain.Spinful_Fermionic_Chain(4)
        h = sum([fc.Cdagup[i]*fc.Cup[i+1]+fc.Cdagdn[i]*fc.Cdn[i+1]
                 for i in range(3)], 0)
        h = h + h.get_dagger()
        h = h + sum([2.*fc.Nup[i]*fc.Ndn[i] for i in range(4)], 0)
        h = h + sum([fc.Ndn[i]*fc.Nup[i] for i in range(4)], 0)
    elif build == "fermions":
        fc = fermionchain.Fermionic_Chain(5)
        h = sum([(0.5+1j)*fc.Cdag[i]*fc.C[j] for i in range(5)
                 for j in range(5)], 0)
        h = h + h.get_dagger() + fc.Cdag[3]*fc.Cdag[1]*fc.C[2]*fc.C[0]
    elif build == "bosons":
        bc = bosonchain.Bosonic_Chain(3)
        h = sum([bc.A[i]*bc.Adag[i+1] for i in range(2)], 0)
        h = h + h.get_dagger()
        h = h + sum([bc.N[i]*bc.N[i] for i in range(3)], 0)
    elif build == "mixed":
        h = multioperator.MultiOperator(term=False)
        h.op = [[1.0, ["C", 2], ["A", 0]], [1.0, ["A", 0], ["C", 2]],
                [2.0, ["made_up", 1], ["Sz", 0]], [1j, ["Sig", 0]]]
        h.i = len(h.op)-1
    elif build == "isy":
        sc = spinchain.Spin_Chain(["S=1/2"]*3)
        h = multioperator.MultiOperator(term=False)
        h.op = [[1j, ["ISy", 0], ["Sz", 1]], [0.5, ["Sz", 2], ["ISy", 1]]]
        h.i = len(h.op)-1
    else: # a cancellation that leaves rounding dust near the threshold
        sc = spinchain.Spin_Chain(["S=1/2"]*4)
        h = sum([0.1*sc.Sx[0]*sc.Sx[1] for _ in range(2000)], 0) \
            - 200.0*sc.Sx[0]*sc.Sx[1] + 1e-11*sc.Sz[2]*sc.Sz[3]
    for op in (h, h - h.get_dagger(), h + h.get_dagger()):
        fast = canonical.canonical_dict(op)
        general = _general_canonical_dict(op, monkeypatch)
        assert list(fast) == list(general) # same order, same signatures
        for k in fast:
            assert np.array(fast[k]).tobytes() == \
                np.array(general[k]).tobytes()
    with monkeypatch.context() as m:
        m.setattr(canonical, "_canonical_signature",
                  canonical._canonical_signature_general)
        verdicts = (canonical.is_hermitian(h), canonical.is_antihermitian(h),
                    canonical.is_zero(h))
    assert (canonical.is_hermitian(h), canonical.is_antihermitian(h),
            canonical.is_zero(h)) == verdicts


def test_a_sum_of_operators_is_the_concatenation_and_leaves_its_terms():
    from dmrgpy import spinchain
    sc = spinchain.Spin_Chain(["S=1/2"]*3)
    a = sc.Sx[0]*sc.Sx[1]
    b = 2.0*sc.Sz[2]
    before = [list(t) for t in a.op]
    s = a + b
    assert s.op == a.op + b.op
    assert s.op is not a.op and s.op is not b.op
    assert s.i == len(s.op)-1 and s.name == a.name
    assert [list(t) for t in a.op] == before # the operand is untouched
    s.op.append([1.0, ["Sz", 0]]) # and does not share the list
    assert [list(t) for t in a.op] == before


def _fresh_python(code):
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                       "src")
    env = dict(os.environ, PYTHONPATH=os.path.abspath(src))
    out = subprocess.run([sys.executable, "-c", code], env=env,
                         capture_output=True, text=True, timeout=300)
    assert out.returncode == 0, out.stderr
    return out.stdout.split()


def test_importing_a_chain_leaves_the_slow_modules_unloaded():
    loaded = _fresh_python(
        "import sys\n"
        "from dmrgpy import spinchain, fermionchain\n"
        "import dmrgpy.pyitensor.kernels as k\n"
        "for m in ('jax','numba','scipy.signal','scipy.interpolate',"
        "'scipy.integrate'):\n"
        "    print(m in sys.modules)\n"
        "print(k.available())\n")
    assert loaded == ["False"]*6


def test_jax_is_imported_and_set_to_64_bit_when_its_path_is_asked_for():
    pytest.importorskip("jax")
    out = _fresh_python(
        "import sys\n"
        "import dmrgpy.pyitensor.kernels as k\n"
        "print('jax' in sys.modules)\n"
        "k.USE_JAX = True\n"
        "print(k.available())\n"
        "print(k.jax.config.jax_enable_x64, k._einsum_jax is not None)\n")
    assert out == ["False", "True", "True", "True"]


def test_numba_is_imported_when_its_path_is_asked_for():
    pytest.importorskip("numba")
    out = _fresh_python(
        "import sys\n"
        "import dmrgpy.pyitensor.kernels as k\n"
        "print('numba' in sys.modules)\n"
        "k.USE_NUMBA = True\n"
        "print(k.available_numba(), 'numba' in sys.modules)\n")
    assert out == ["False", "True", "True"]
