import scipy.sparse as sp
from dmrgpy import spinchain, fermionchain
def pt(n, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"]*n); h = 0
    for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
    for i in range(n): h = h + 1j*g*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h); return sc, h
def asym(n, tr=1.0, tl=0.6, gamma=0.7):
    fc = fermionchain.Fermionic_Chain(n); h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n): h = h + 1j*gamma*(-1)**i*fc.N[i]
    for i in range(n-1): h = h + 0.5*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h
def ferro(n, g=0.5):
    sc = spinchain.Spin_Chain(["S=1/2"]*n); h = 0
    for i in range(n-1):
        ss = sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + (-1+1j*g)*ss - 1j*g*0.25
    sc.set_hamiltonian(h); return sc, h
def mat(ch): return sp.csr_matrix(ch.get_ED_obj().get_hamiltonian())
