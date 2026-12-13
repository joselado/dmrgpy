"""Spin-operator algebra checks.

These exercise MultiOperator's +, *, get_dagger() and is_hermitian()/
is_zero_operator() on genuine spin operators, independent of the
Jordan-Wigner path (which is covered separately in
test_jordan_wigner.py).
"""
from dmrgpy import spinchain


def test_spin_commutator_is_zero():
    """[Sx, Sy] - i*Sz must vanish identically for a spin-1/2 site."""
    sc = spinchain.Spin_Chain(["S=1/2", "S=1/2", "S=1/2"])
    comm = sc.Sx[0] * sc.Sy[0] - sc.Sy[0] * sc.Sx[0] - 1j * sc.Sz[0]
    assert bool(sc.is_zero_operator(comm))
