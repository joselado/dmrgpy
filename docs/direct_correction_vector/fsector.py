"""F: the variational route (cvm_solver="variational") inside a conserved
sector on v3, against ED restricted to the same sector, and the norm of b
the sector route loses (density-matrix apply at cutoff 1e-16).
python3 fsector.py"""
import warnings
import numpy as np
from dmrgpy import spinchain, fermionchain, mode

warnings.simplefilter("ignore")


def heis(n, version, sector):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.1*sc.Sz[0]*sc.Sz[3])
    sc.maxm, sc.nsweeps = 64, 20
    if sector:
        sc.set_conserved_sector(Sz=0)
    return sc


def ferm(n, version, sector):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + 0.5*fc.N[i]*fc.N[i+1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 0.2*(1 + 0.1*i)*fc.N[i]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 20
    if sector:
        fc.set_conserved_sector(Nf=n//2)
    return fc


es = np.linspace(0.2, 3.0, 5)
for label, make, ops in (("heisenberg n=8 Sz=0", lambda v, s: heis(8, v, s),
                          lambda c: (c.Sz[1], c.Sz[1])),
                         ("fermions n=8 Nf=4", lambda v, s: ferm(8, v, s),
                          lambda c: (c.N[2], c.N[2]))):
    ref_chain = make(3, True)
    ref_chain.mode = "ED"
    A, B = ops(ref_chain)
    _, ref = ref_chain.get_dynamical_correlator(mode="ED", submode="INV",
                                                name=(A, B), es=es, delta=0.2)
    ref = np.real(np.asarray(ref))
    for chi in (8, 16, 32):
        sc = make(3, True)
        assert mode.resolve_mode(sc) == "DMRG"
        sc.cvm_solver = "variational"
        sc.cvm_maxm = chi
        A, B = ops(sc)
        try:
            _, y, rep = sc.get_dynamical_correlator(submode="CVM", name=(A, B),
                                                    es=es, delta=0.2, info=True)
            y = np.real(np.asarray(y))
            err = np.max(np.abs(y - ref))/np.max(np.abs(ref))
            print("%s cvm_maxm=%d: max |DMRG-ED|/peak %.2e, truncation loss %s, "
                  "b norm lost %s" % (label, chi, err,
                  ["%.1e" % v for v in rep["truncation_loss"]],
                  ["%.1e" % v for v in rep["b_norm_lost"]]), flush=True)
            print("   DMRG", np.round(y, 7), "\n   ED  ", np.round(ref, 7), flush=True)
        except Exception as e:
            print("%s cvm_maxm=%d: raised %s: %s" % (label, chi, type(e).__name__,
                                                   str(e)[:300]), flush=True)
    # the norm of b on the sector route against the exact one
    sc = make(3, True)
    sc.gs_energy()
    A, B = ops(sc)
    wf = sc.get_gs()
    bw = B*wf
    exact = np.real(sc.vev(B.get_dagger()*B))
    print("%s: <GS|B^dag B|GS> = %.15f, ||B*GS||^2 by the chain's apply = %.15f"
          % (label, exact, np.real(bw.dot(bw))), flush=True)
