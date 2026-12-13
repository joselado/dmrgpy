"""The NRG tail of nrgspectral, from the third hunt of
docs/audit_2026_12_13_hole_hunt.md: a cluster with a field is not
averaged over the spin flip."""
import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral


def modes(nm):
    """Jordan-Wigner annihilation matrices of nm modes."""
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def dimer():
    """A Hubbard dimer and its S^z, as dense matrices."""
    c = modes(4)
    cu, cd = c[0::2], c[1::2]
    n = [cu[i].T @ cu[i] + cd[i].T @ cd[i] for i in range(2)]
    H = 0.05*n[0] - 0.1*n[1]
    for i, U in enumerate((0.9, 0.6)):
        H = H + U*(cu[i].T @ cu[i]) @ (cd[i].T @ cd[i])
    for cs in (cu, cd):
        h = cs[0].T @ cs[1]
        H = H + 0.3*(h + h.T)
    Sz = 0.5*sum(cu[i].T @ cu[i] - cd[i].T @ cd[i] for i in range(2))
    return H, Sz, cu, cd


def test_a_field_switches_the_flip_average_off():
    """H(B) = H(0) + B S^z has the eigenvectors of B = 0, so the average of
    (Ne, 2Sz) and (Ne, -2Sz) gave the start shell of B = 0 exactly and the
    field was gone with no warning (1e-14 of the peak on a trimer at
    B = 0.05, against 0.29 with flip=False). The average is now switched
    off, with a warning, and the shell is the one of flip=False."""
    H, Sz, cu, cd = dimer()
    E, F, ops = nrgspectral.dense_cluster_blocks(H + 0.05*Sz, cu, cd,
                                                 v=[0.6, 0.8],
                                                 tips={"o0": 0})
    with pytest.warns(RuntimeWarning, match="flip=False"):
        a = nrgspectral.fermion_impurity_shell(E, F, ops=ops)
    b = nrgspectral.fermion_impurity_shell(E, F, ops=ops, flip=False)
    assert not nrgspectral._flip_symmetric(a)
    for lab in b.E:
        assert np.allclose(a.E[lab], b.E[lab], rtol=0, atol=1e-14)
    E0, F0, ops0 = nrgspectral.dense_cluster_blocks(H, cu, cd, v=[0.6, 0.8],
                                                    tips={"o0": 0})
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        s = nrgspectral.fermion_impurity_shell(E0, F0, ops=ops0)
    assert nrgspectral._flip_symmetric(s)
