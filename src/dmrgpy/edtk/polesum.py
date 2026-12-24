"""Sum of many Lorentzians on a frequency grid,

    s(w) = sum_k M_k/((w-x_k)^2+delta^2),

for the thermal Lehmann sum, which has one pole per pair of eigenstates:
2.7 million on 12 spins, each evaluated at every frequency when the sum is
done term by term.

The poles are sorted into bins of half width a = r*delta. Around the
centre c of a bin, with x = c+a*t and |t| <= 1,

    1/(w-x+i*delta) = sum_p t^p a^p/(w-c+i*delta)^(p+1),

and 1/((w-x)^2+delta^2) is minus its imaginary part over delta. The terms
fall at least as r^p, whatever w is, so the series cut where r^p is below
the rounding of a double is the sum to rounding and not an approximation
with a tolerance. A pole then costs one pass over the powers of t instead
of one division per frequency. Nothing here is compiled, so the first call
of a process costs the same as the next ones."""
import numpy as np

# terms evaluated at once in the direct sum
CHUNK = 1<<18
# a = 2^-k*delta, and the terms p < ceil(56/k)+1 are kept: r^p < 2^-56
_LEVELS = (2,3,4,5,6,7,8)


def _terms(k): return int(np.ceil(56./k))+1


class PoleSum():
    """Collects poles with add(x,M) and returns s(w) with result().

    npoles is the number of poles that will come and (lo,hi) an interval
    that holds them, which choose the direct sum or the bins, and the size
    of these."""
    def __init__(self,ws,delta,npoles,lo,hi):
        self.ws = np.asarray(ws,dtype=float)
        self.delta = abs(float(delta))
        self.out = np.zeros(len(self.ws),dtype=np.complex128)
        nw = len(self.ws)
        # relative cost of a term: of the direct sum, of a power of a pole,
        # and of a power of a bin at one frequency
        best,self.k = 2.*npoles*nw,None
        for k in _LEVELS:
            nb = (hi-lo)/(2.*self.delta*2.**-k)+1.
            if nb*_terms(k)>4e6: continue # memory of the moments
            cost = _terms(k)*(3.*npoles+6.*nb*nw+2e4)
            if cost<best: best,self.k = cost,k
        if self.k is None: return
        self.a = self.delta*2.**-self.k
        self.lo = lo
        self.nb = int((hi-lo)/(2.*self.a))+1
        self.m = np.zeros((_terms(self.k),self.nb),dtype=np.complex128)
    def add(self,x,M):
        """Add the poles x with the weights M, two arrays of one shape"""
        x,M = np.asarray(x).reshape(-1),np.asarray(M).reshape(-1)
        for i in range(0,len(x),CHUNK):
            self._add(x[i:i+CHUNK],M[i:i+CHUNK])
    def _add(self,x,M):
        real = not np.iscomplexobj(M)
        if self.k is None:
            d2 = self.delta**2
            for iw,w in enumerate(self.ws):
                y = w-x
                y *= y
                y += d2
                np.divide(1.,y,out=y)
                self.out[iw] += np.dot(y,M)
            return
        t = (x-self.lo)/(2.*self.a)
        b = np.clip(t.astype(np.int64),0,self.nb-1)
        t = 2.*(t-b)-1. # position in the bin, -1 to 1
        parts = [(1.,np.array(M,dtype=float))] if real else \
                [(1.,np.array(M.real)),(1j,np.array(M.imag))]
        for c,v in parts:
            for p in range(len(self.m)):
                self.m[p] += c*np.bincount(b,weights=v,minlength=self.nb)
                v *= t
    def result(self):
        """The sum of the poles added so far, at every frequency"""
        if self.k is None: return self.out
        keep = np.flatnonzero(np.any(self.m!=0,axis=0))
        c = self.lo+self.a*(2*keep+1)
        out = np.zeros(len(self.ws),dtype=np.complex128)
        step = max(1,CHUNK//max(1,len(self.ws)))
        for i in range(0,len(keep),step):
            z = 1./(self.ws[:,None]-c[None,i:i+step]+1j*self.delta)
            m = self.m[:,keep[i:i+step]]
            f = z.copy()
            z *= self.a
            for p in range(len(m)):
                out += f.imag@m[p]
                f *= z
        return -out/self.delta
