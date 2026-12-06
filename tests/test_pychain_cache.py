"""pychainwrapper.get_pychain keeps its pychain object while the
Hamiltonian, the conserved sector and the sites stay the same, and
get_full_hamiltonian hands out a copy of the matrix kept on it. Both are
held against the old construction, a new pychain object per call."""
import numpy as np

from dmrgpy import spinchain, pychainwrapper


def _chain(n=6):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    sc.set_hamiltonian(sum(sc.SS(i, i + 1) for i in range(n - 1))
                       + 0.3 * sc.Sz[0] + 0.2 * sc.Sx[1])
    return sc


def _old(sc):
    """The old get_full_hamiltonian: a new pychain object every call"""
    return pychainwrapper.build_pychain(sc).get_operator(sc.hamiltonian)


def _same(a, b):
    a, b = a.tocsr(), b.tocsr()
    return (a.shape == b.shape and np.array_equal(a.indptr, b.indptr)
            and np.array_equal(a.indices, b.indices)
            and np.array_equal(a.data, b.data))


def test_full_hamiltonian_is_the_old_matrix_and_a_copy():
    sc = _chain()
    h1 = sc.get_full_hamiltonian()
    assert _same(h1, _old(sc))
    h1.data[:] = 0. # the caller's copy, not the cached one
    assert _same(sc.get_full_hamiltonian(), _old(sc))
    assert sc.get_pychain() is sc.get_pychain() # kept


def test_cache_follows_the_hamiltonian_the_sector_and_restart():
    sc = _chain()
    p = sc.get_pychain()
    sc.set_hamiltonian(sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(5)))
    assert sc.get_pychain() is not p
    assert _same(sc.get_full_hamiltonian(), _old(sc))
    p = sc.get_pychain()
    sc.set_conserved_sector(Sz=0)
    h = sc.get_full_hamiltonian()
    assert h.shape[0] == 20 # 6 choose 3 states with total Sz=0
    assert _same(h, _old(sc))
    sc.set_conserved_sector()
    assert sc.get_full_hamiltonian().shape[0] == 64
    p = sc.get_pychain()
    sc.restart()
    assert sc.get_pychain() is not p
    p = sc.get_pychain()
    sc.set_hamiltonian(sc.hamiltonian, restart=False) # same object, new call
    assert sc.get_pychain() is not p


def test_the_ed_object_is_not_the_cached_one():
    sc = _chain()
    p = sc.get_pychain()
    ed = sc.get_ED_obj()
    assert ed is not p
    e0 = sc.gs_energy(mode="ED")
    assert not p.computed_gs # a solve never reaches the cache
    exact = np.linalg.eigvalsh(sc.get_full_hamiltonian().toarray())[0]
    assert abs(e0 - exact) < 1e-10
    c = sc.clone()
    assert c.pychain_object is None # a clone rebuilds its own
