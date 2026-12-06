from __future__ import print_function
import numpy as np
from scipy.sparse import csc_matrix

def generate_basis(spins):
   """Generate the basis for a spin chain"""
   basis = [] # list with the basis
   ns = len(spins) # number of spins
   v = np.array([0 for s in spins]) # initialize
   ms = [int(2*s+1) for s in spins] # number of projections
   while True: # infinite loop
     for i in range(ns-1): # do the special modulus
       if v[i]==(ms[i]): # if reached the maximum
         v[i+1] += 1 # increase the next one
         v[i] = 0 # put in zero
     if v[ns-1]==ms[ns-1]: # if maximum has been reached
       return basis # return the basis
     basis.append(v.copy()) # append this vector
     v[0] += 1 # increase the first value



def get_dictionary(basis):
   """Get the dictionary relating each vector with the site"""
   d = dict() # create dictionary
   i = 0 # initialize
   for b in basis:
     d[tuple(b)] = i # add entry to the dictionary
     i += 1 # increase
   return d


def get_szi(spins,basis,ispin):
  """Get the Sz operator"""
  ii = np.zeros(len(basis),dtype=np.int_) # i index
  jj = np.zeros(len(basis),dtype=np.int_) # j index
  vals = np.zeros(len(basis),dtype=np.complex128) # value
  l = spins[ispin]  # total spin in this site
  for ib in range(len(basis)): # loop over basis vectors
    ii[ib] = ib # store index
    jj[ib] = ib # store index
    vals[ib] = basis[ib][ispin] - l # value of the entry
  sz = csc_matrix((vals,(ii,jj)),shape=(len(basis),len(basis))) # get Sz
  return sz



def get_spi(spins,basis,ispin,bdict=None):
  """Get the Sz operators operator"""
  ii = np.zeros(len(basis),dtype=np.int_) # i index
  jj = np.zeros(len(basis),dtype=np.int_) # j index
  vals = np.zeros(len(basis),dtype=np.complex128) # value
  l = spins[ispin]  # total spin in this site
  if bdict is None: bdict = get_dictionary(basis) # generate the dictionary
  for ib in range(len(basis)): # loop over basis vectors
    ii[ib] = ib # store index
    m = basis[ib][ispin] - l# value of z component
    if basis[ib][ispin] == 2*spins[ispin]: # if reached maximum value
      jj[ib] = ib # put as zero a diagonal element, stupid but harmless
      vals[ib] = 0. # put to zero
      continue # next iteration, this ladder does not go anywhere
    else:  # zero value if you cannot go up
      value = np.sqrt(l*(l+1) - m*(m+1)) # prefactor
      vout = basis[ib].copy() # copy the initial vector
      vout[ispin] += 1 # increase the counter
      jj[ib] =  bdict[tuple(vout)] # get the output vector
      vals[ib] = value # value of the entry
  sp = csc_matrix((vals,(jj,ii)),shape=(len(basis),len(basis))) # get Sz
  return sp


def get_smi(spins,basis,ispin,bdict=None):
  """Get the Sz operators operator"""
  ii = np.zeros(len(basis),dtype=np.int_) # i index
  jj = np.zeros(len(basis),dtype=np.int_) # j index
  vals = np.zeros(len(basis),dtype=np.complex128) # value
  l = spins[ispin]  # total spin in this site
  if bdict is None: bdict = get_dictionary(basis) # generate the dictionary
  for ib in range(len(basis)): # loop over basis vectors
    ii[ib] = ib # store index
    m = (basis[ib][ispin] - l)# value of z component
    if basis[ib][ispin] == 0: # if reached minimum value
      jj[ib] = ib # put as zero a diagonal element, stupid but harmless
      vals[ib] = 0. # put to zero
      continue # next iteration, this ladder does not go anywhere
    else:  # zero value if you cannot go up
      value = np.sqrt(l*(l+1) - m*(m-1)) # prefactor
      vout = basis[ib].copy() # copy the initial vector
      vout[ispin] -= 1 # decrease the counter
      jj[ib] =  bdict[tuple(vout)] # get the output vector
      vals[ib] = value # value of the entry
  sp = csc_matrix((vals,(jj,ii)),shape=(len(basis),len(basis))) # get Sz
  return sp


def generate_chain(spins):
  """Generate the terms for a certain Hamiltonian from a certain basis.

  The basis is the mixed-radix numbering of generate_basis (the first spin
  runs fastest), so the projection of spin i in basis state ib is
  (ib//stride_i)%(2s_i+1), and raising it by one moves to ib+stride_i.
  This builds the same matrices as the loops over the basis states
  (get_szi, get_spi, get_smi), array for array, including the explicit
  zero on the diagonal at the end of each ladder, without a dictionary
  lookup per state."""
  ms = np.array([int(2*s+1) for s in spins],dtype=np.int_) # projections
  strides = np.ones(len(spins),dtype=np.int_)
  strides[1:] = np.cumprod(ms)[:-1] # first spin runs fastest
  dim = int(np.prod(ms)) # dimension of the Hilbert space
  ib = np.arange(dim,dtype=np.int_) # index of each basis state
  basis = (ib[:,None]//strides[None,:])%ms[None,:] # projections
  sxs,sys,szs = [],[],[]
  for ispin in range(len(spins)): # loop over different spins
    l = spins[ispin] # total spin in this site
    v = basis[:,ispin] # projection counter of this site
    m = v - l # value of the z component
    szi = csc_matrix(((v - l).astype(np.complex128),(ib,ib)),
            shape=(dim,dim)) # get Sz
    top = v==2*spins[ispin] # the ladder does not go up from here
    vals = np.zeros(dim,dtype=np.complex128)
    vals[~top] = np.sqrt(l*(l+1) - m[~top]*(m[~top]+1)) # prefactor
    jj = np.where(top,ib,ib+strides[ispin]) # zero on the diagonal at top
    spi = csc_matrix((vals,(jj,ib)),shape=(dim,dim)) # get S+
    bottom = v==0 # the ladder does not go down from here
    vals = np.zeros(dim,dtype=np.complex128)
    vals[~bottom] = np.sqrt(l*(l+1) - m[~bottom]*(m[~bottom]-1))
    jj = np.where(bottom,ib,ib-strides[ispin])
    smi = csc_matrix((vals,(jj,ib)),shape=(dim,dim)) # get S-
    sxi = (spi + smi)/2. # sxi
    syi = (spi - smi)/2j # syi
    sxs.append(sxi)
    sys.append(syi)
    szs.append(szi)
  return basis,sxs,sys,szs


def get_chain(spins):
  """ Return all the spin operators for a spin chain"""
  (basis,sxi,syi,szi) = generate_chain(spins) # return the chain
  class Sclass: pass
  sc = Sclass() # empty class
  # now save in the class
  sc.basis = np.array(basis).astype(int)
  sc.sxi = sxi
  sc.syi = syi
  sc.szi = szi
  # and calculate total spins
  sc.sx = sum(sxi)
  sc.sy = sum(syi)
  sc.sz = sum(szi)
  return sc # return spin class



if __name__=="__main__":
  chain = generate_chain([4,3]) # return the basis
  print(chain)
