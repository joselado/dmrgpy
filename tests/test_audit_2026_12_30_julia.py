"""TDVP_GSE from a product state of three Hubbard sites, against ED. On
julia_live the Krylov vectors of the expansion were cut to a bond of 2, and the
evolution was 1.6e-2 off."""
import numpy as np
import pytest

from dmrgpy import fermionchain, timedependent


@pytest.mark.parametrize("version", ["julia_live", 3, "python"])
def test_gse_from_a_product_state_of_electrons(version):
    if version == "julia_live": pytest.importorskip("juliacall")
    n = 3
    f = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    f.maxm = 64
    up, dn = f.Nup, f.Ndn
    h = sum(f.Cdagup[i]*f.Cup[i+1] + f.Cdagdn[i]*f.Cdn[i+1]
            for i in range(n-1))
    h = h + h.get_dagger() + sum(2.*up[i]*dn[i] for i in range(n))
    # one electron per site, down, up, down
    neel = sum((-1)**i*(up[i] - dn[i]) - 0.5*(up[i] + dn[i])
               for i in range(n))
    out = []
    for mode in ("DMRG", "ED"):
        f.set_hamiltonian(neel)
        wf = f.get_gs(mode=mode)
        f.set_hamiltonian(h)
        f.tevol_method = "TDVP_GSE"
        out.append(timedependent.evolve_and_measure(
            f, operator=up[0] - dn[0], wf=wf, dt=0.05, nt=20, mode=mode)[1])
    # the default cutoff of 1e-12 is an amplitude of 1e-6
    assert np.max(np.abs(out[0] - out[1])) < 1e-5
