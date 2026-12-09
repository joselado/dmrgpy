"""One leading-log flow of the table of README section 7:
run_ll.py <src> <T> <device|cpu> <e_cut or none> <out>.

It reads trimer.npz from the current folder: the energies e (from 0), the
tip spin matrices Sx, Sy, Sz in the eigenbasis and kB of a KondoSpectrum,
and the bias grid eV (41 points over +-50 meV). The references ran with
<device> on the RTX A2000 of d22, the cuts with <cpu> on two threads."""
import sys, time, json, warnings
import numpy as np
sys.path.insert(0, sys.argv[1])
T, where, cut, out = float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
from dmrgpy.kondospectrumtk.leadinglog import leading_log_dIdV
if where == "device":
    from dmrgpy.pyitensor import backend
    backend.set_backend("jax")

class Spectrum:
    """The arrays of a KondoSpectrum, with its populations."""
    def __init__(self, d, T):
        self.e, self.kB, self.T, self.chain = d["e"], float(d["kB"]), T, None
        self.Sx, self.Sy, self.Sz = d["Sx"], d["Sy"], d["Sz"]
        self.dim = len(self.e)
        if T == 0.:
            gs = (self.e <= 1e-9*self.e[-1]).astype(float)
            self.p = gs/gs.sum()
        else:
            p = np.exp(-self.e/(self.kB*T)); self.p = p/p.sum()

d = np.load("trimer.npz")
ks = Spectrum(d, T)
kw = {} if cut == "none" else {"e_cut": float(cut)}
t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    g, info = leading_log_dIdV(ks, d["eV"], -0.15, omega0=0.5, Gamma0=1e-3,
                               return_info=True, **kw)
sec = time.time() - t0
info = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in info.items()}
np.savez(out, eV=d["eV"], dIdV=g, seconds=sec, info=json.dumps(info),
         warnings=json.dumps([str(x.message) for x in w]))
print(out, "%.0f s" % sec, "dIdV(0) =", g[len(g)//2], [str(x.message)[:120] for x in w])
