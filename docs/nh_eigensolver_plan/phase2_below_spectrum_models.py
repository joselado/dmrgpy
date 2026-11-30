from dmrgpy import fermionchain
def hn(n, tr, tl=1.0, v=0.5):
    """interacting Hatano-Nelson chain with open ends: hopping tr to the right, tl to the left"""
    fc = fermionchain.Fermionic_Chain(n); h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n-1): h = h + v*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h
