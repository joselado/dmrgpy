"""The correlation entropy, from the fifth hunt of
docs/audit_2026_12_13_hole_hunt.md."""
import numpy as np
import pytest

from dmrgpy import fermionchain


def chain(n, U, version):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i + 1]
        h = h + U*(fc.N[i] - .5)*(fc.N[i + 1] - .5)
    fc.set_hamiltonian(h + h.get_dagger())
    return fc


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_the_nambu_entropy_counts_each_mode_once(mode):
    """The Nambu eigenvalues come in pairs (nu, 1 - nu), and the two-term
    entropy counted each mode twice: S_Nambu = 2 S_electron exactly on a
    state that conserves N. It is now -Tr G ln G, equal to S_electron."""
    fc = chain(6, 0.5, "python")
    wf = fc.get_gs(mode=mode)
    se = wf.get_correlation_entropy()
    sn = wf.get_correlation_entropy(basis="Nambu")
    assert sn == pytest.approx(se, rel=1e-8)
    dens = wf.get_correlation_entropy_density(basis="Nambu")
    assert np.sum(dens) == pytest.approx(se, rel=1e-8)


def test_a_keyword_with_wf_is_not_swallowed():
    """With wf= the keywords went nowhere: a typo of operators= returned
    the matrix of the whole chain (6 x 6) instead of the subsystem."""
    fc = chain(6, 0.5, "python")
    wf = fc.get_gs(mode="ED")
    sub = [fc.C[i] for i in range(3)]
    with pytest.raises(TypeError, match="operator"):
        fc.get_correlation_matrix(wf=wf, operator=sub)
    assert fc.get_correlation_matrix(wf=wf, operators=sub).shape == (3, 3)


@pytest.mark.parametrize("maxnb0", [0, 100, 2.5])
def test_a_boson_dimension_out_of_range_raises(maxnb0):
    """The site code of a boson is 100 + dim, so maxnb 0 or 100 named
    another site type, and v3 aborted the process (SIGABRT) where "python"
    raised; it is refused before any session is built."""
    from dmrgpy import bosonchain
    with pytest.raises(ValueError, match="maxnb"):
        bosonchain.Bosonic_Chain(3, maxnb=[maxnb0, 4, 4])


def test_a_site_code_without_a_site_set_raises_on_v3():
    """The label "S=3" is site code 7, for which the C++ site set has no
    site: v3 aborted the process (SIGABRT), also for a chain meant for ED,
    since the session is built at construction. It raises now, as on
    "python" and julia_live."""
    from dmrgpy import cppext, spinchain
    if not cppext.available(3):
        pytest.skip("no v3 extension")
    with pytest.raises(ValueError, match="code 7"):
        spinchain.Spin_Chain(["S=3"]*3, itensor_version=3)
