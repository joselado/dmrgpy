# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

import numpy as np # conventional numpy library
from dmrgpy import spinchain # library dealing with DMRG for spin chains
import matplotlib.pyplot as plt # library to plot the results

n = 10 # total number of spins
spins = [2 for i in range(n)] # list with the different spins of your system
# the spins are labeled by 2s+1, so that 2 means s=1/2, 3 meand S=1 ....
sc = spinchain.Spin_Chain(spins) # create the spin chain object
h = 0 
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1]
    h = h + sc.Sy[i]*sc.Sy[i+1]
    h = h + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h) # add the exchange couplings

ls = range(2,n+1,2) # lengths of the string Sx_0 Sx_1 ... (odd ones vanish)
dmrg,ed = [],[]
for l in ls:
    op = sc.Sx[0]
    for i in range(1,l): op = op*sc.Sx[i]
    dmrg.append(sc.vev(op,mode="DMRG").real)
    ed.append(sc.vev(op,mode="ED").real)
print("VEV with DMRG",dmrg)
print("VEV with ED",ed)

plt.plot(ls,np.abs(ed),linewidth=4,label="ED")
plt.plot(ls,np.abs(dmrg),"o--",label="DMRG")
plt.yscale("log")
plt.xlabel("length l of the string")
plt.ylabel("|<Sx_0 Sx_1 ... Sx_{l-1}>|")
plt.legend()
plt.show()









