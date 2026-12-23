import numpy as np


def get_r2h_d(orbs):
    """"Unitary transformation from d orbitals to spherical harmonics"""
    # we assume input cartesian basis dz2,dxz,dyz,dx2y2,dxy
    # spherical basis is -2,-1,0,1,2
    T1 = np.array([
    [0,   0,              0,              1/np.sqrt(2),  -1j/np.sqrt(2)],
    [0,  -1/np.sqrt(2),  +1j/np.sqrt(2),       0,              0],
    [1,   0,              0,                   0,              0],
    [0,  1/np.sqrt(2),  +1j/np.sqrt(2),        0,              0],
    [0,   0,                0,            1/np.sqrt(2),   +1j/np.sqrt(2)]
    ])
    # now the mapping between the orbitals
    odict = dict()
    odict["dz2"] = 0 # orbital
    odict["dxz"] = 1 # orbital
    odict["dyz"] = 2 # orbital
    odict["dx2y2"] = 3 # orbital
    odict["dxy"] = 4 # orbital
    # now the permutation
    T2 = np.zeros((5,5))
    for io in range(len(orbs)):
        ii = orbs[io] # input orbital
        jj = odict[ii] # output index
#        print(ii,io,jj)
        T2[io,jj] = 1.0 # permutation
#    print(T2)
#    print(T2.T@np.array([0.,0.,1.,0.,0.]))
    return T1@T2.T # output



def get_T(orbs):
    """Get the transformation from real to spherical harmonics"""
    return get_r2h_d(orbs)




from .. import fermionchain
from .. import multioperator


def _filling_penalty(h1,U,J):
    """lamb such that 2*lamb*(N-Ne)^2 puts every state of N != Ne above all
    those of Ne, for the one-body matrix h1 of the ten spin orbitals of a d
    shell and the interaction -U S^2 - J L^2. The interaction spans at most
    V = |U| 35/4 + |J| 42 (S up to 5/2, L up to 6), and the one-body
    energies of N and Ne electrons differ by at most (10 + |N-Ne|)*|h1|,
    so 2*lamb = 2 V + 20 |h1| is enough."""
    lamb = 8.75*abs(U) + 42.*abs(J) + 10.*np.linalg.norm(h1,2)
    return lamb if lamb>0. else 1.


def generate_atom(orbs=None, # orbitals
                  tij=None,  # single particle spinless hopping
                          U=4., # interaction 
                          B=[0.,0.,0.], # magnetic field
                          Js=[0.,0.,0.], # exchange field, to spin channel
                          soc=0., # SOC
                          J=0.5, # Hund's coupling
                          Ne = 5, # number of electrons
                          lamb_Ne = None, # penalty of the filling
                          ):
    """The chain of an atom with five d orbitals, one site per orbital:

        H = sum tij c^dag_i c_j + soc sum l.s + B.(2 S + L) + Js.S
            - U S^2 - J L^2 + 2 lamb_Ne (N - Ne)^2,

    with the energies in any one unit. The last term fixes the number of
    electrons and is zero for N = Ne. By default lamb_Ne follows the scale of
    the other terms, so that every state of another N lies above all those
    of Ne (_filling_penalty)."""
    # first some initial checks
    if tij is None: 
        raise ValueError("Hopping matrix must be provided")
    if orbs is None: 
        raise ValueError("Orbital indexes must be provided")
    if len(tij)!=len(orbs):
        raise ValueError("tij size %d must be the same as the number of orbitals given, %d" % (len(tij),len(orbs)))
#    orbs = ["dz2","dxz","dyz","dx2y2","dxy"]
    # get transformation from real orbital to spherical harmonics
    T = get_T(orbs)

    if len(orbs)!=5:
        raise NotImplementedError("So far only implemented for d-orbitals, got %d orbitals" % len(orbs))
    # angular momenta operators
    Lzp = np.diag([2, 1, 0, -1, -2])

    # angular momenta for L=2
    Lxp = (1./ 2) * np.array([
    [0, 2, 0, 0, 0],
    [2, 0, np.sqrt(6), 0, 0],
    [0, np.sqrt(6), 0, np.sqrt(6), 0],
    [0, 0, np.sqrt(6), 0, 2],
    [0, 0, 0, 2, 0]
    ])
    Lyp = (1./ (2j)) * np.array([
    [0, 2, 0, 0, 0],
    [-2, 0, np.sqrt(6), 0, 0],
    [0, -np.sqrt(6), 0, np.sqrt(6), 0],
    [0, 0, -np.sqrt(6), 0, 2],
    [0, 0, 0, -2, 0]
    ])
    Td = np.conjugate(T.T) # dagger of transformation
    lz = Td@Lzp@T # spherical to cartesian
    lx = Td@Lxp@T # spherical to cartesian
    ly = Td@Lyp@T # spherical to cartesian

    # Pauli matrices
    sigma_z = 0.5*np.array([[1, 0],
                            [0, -1]])

    sigma_x = 0.5*np.array([[0, 1],
                            [1, 0]])

    sigma_y = 0.5*np.array([[0, -1j],
                            [1j, 0]])

    #################################################################

    n = len(orbs)  # Orbitals
    fc = fermionchain.Spinful_Fermionic_Chain(n)  # Fermionic chain

    def one2many(ml=None,ms=None):
        """Return the many body representation of the single particle
        operators ml in orbital basis and ms in spin basis"""
        # Collect the individual contributions and sum them all at once
        # with multioperator.msum() instead of "o = o + term" per
        # iteration: each "+" on a MultiOperator copies/concatenates its
        # whole term list, which turns this loop (up to n*n*4 iterations)
        # into an accidental O(m^2) (see msum()'s own docstring).
        terms = [] # individual contributions
        if ml is None: ml = np.identity(n) # identity matrix
        if ms is None: ms = np.identity(2) # identity matrix
        # relative, so that the unit of the energies does not matter
        cut = 1e-12*np.max(np.abs(ml))*np.max(np.abs(ms))
        for io in range(n): # loop over spinful orbitals
            cas = [fc.Cdagup[io],fc.Cdagdn[io]] # first operator, depends only on io
            for jo in range(n): # loop over spinful orbitals
                cbs = [fc.Cup[jo],fc.Cdn[jo]] # second operator
                for si in range(2): # loop over spin
                    for sj in range(2): # loop over spin
                        coeff = ml[io,jo]*ms[si,sj] # orbital times spin
                        if abs(coeff)>cut: # if non-zero
                            terms.append(coeff*cas[si]*cbs[sj]) # this contribution
        return multioperator.msum(terms) # return

    # initialize Hamiltonian
    h = 0

    # constrain the density
    if lamb_Ne is None: # one-body matrix of the atom, orbital times spin
        one, s0 = np.identity(n), np.identity(2)
        h1 = np.kron(np.array(tij),s0)
        for l,s,b,js in zip((lx,ly,lz),(sigma_x,sigma_y,sigma_z),B,Js):
            h1 = h1 + soc*np.kron(l,s) + b*(np.kron(l,s0) + 2*np.kron(one,s))
            h1 = h1 + js*np.kron(one,s)
        lamb_Ne = _filling_penalty(h1,U,J)
    N_tot = sum(fc.N) # total electron operator
    h += lamb_Ne*(N_tot-Ne)*(N_tot-Ne) # force a filling
    h = h + h.get_dagger() # Lagrange multiplier for the total electron number

    # Hopping in the Hamiltonian
    h = h + one2many(ml=tij) # hopping in many-body basis

    # add the SOC
    Hsoc = one2many(ml=lx,ms=sigma_x) # XX
    Hsoc += one2many(ml=ly,ms=sigma_y) # YY
    Hsoc += one2many(ml=lz,ms=sigma_z) # ZZ
    h = h + soc*Hsoc # add SOC contribution

    Lx = one2many(ml=lx) # Lx operator
    Ly = one2many(ml=ly) # Ly operator
    Lz = one2many(ml=lz) # Lz operator
    Sx = one2many(ms=sigma_x) # Sx operator
    Sy = one2many(ms=sigma_y) # Sy operator
    Sz = one2many(ms=sigma_z) # Sz operator

    Lx2 = one2many(ml=lx@lx) # Lx2 operator
    Ly2 = one2many(ml=ly@ly) # Ly2 operator
    Lz2 = one2many(ml=lz@lz) # Lz2 operator

    S2 = Sz*Sz + Sx*Sx + Sy*Sy     # total spin (many-body)
    L2 = Lz*Lz + Lx*Lx + Ly*Ly     # total L (many-body)

    # Add interaction terms to Hamiltonian
    h -= U * S2 + J * L2
    
    # Add the external magnetic field
    h = h + B[0]*(2*Sx+Lx)
    h = h + B[1]*(2*Sy+Ly)
    h = h + B[2]*(2*Sz+Lz)

    # Add the exchange field to the spin channel
    h = h + Js[0]*Sx
    h = h + Js[1]*Sy
    h = h + Js[2]*Sz

    # save the operators
    fc.STx = Sx
    fc.STy = Sy
    fc.STz = Sz
    fc.LTx = Lx
    fc.LTy = Ly
    fc.LTz = Lz
    fc.LTx2 = Lx2
    fc.LTy2 = Ly2
    fc.LTz2 = Lz2
    fc.LT2 = L2
    fc.ST2 = S2
    # uncomment if you want to check the commutations
#    from commutation import test_commutations
#    test_commutations(fc,[Lx,Ly,Lz],[Sx,Sy,Sz])
    fc.set_hamiltonian(h) # set the Hamiltonian
    return fc









