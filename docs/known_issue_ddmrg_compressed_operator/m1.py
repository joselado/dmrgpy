"""Step 1: three operators for M = (H-c)^2 + eta^2 in the variational
correction vector, on "python", with the library sweep (ddmrg.py):
  lib   compressed MPO of M (the old route)
  sq    compressed MPO of H^2, with -2c H and c^2+eta^2 kept outside
  lay   two layers of the uncompressed H, -2c H, c^2+eta^2 outside
For each: error of <GS|M|GS> in units of eta^2 (and in absolute units for
H^2), the error on the swept x against the two-layer value, local solves
with negative curvature, the smallest curvature / eta^2, the weight, and
the seconds per matrix-vector product.

python m1.py NW CVM_MAXM NSWEEPS COMP_CUTOFF COMP_MAXDIM [omegas] [eta]
"""
import sys
import time
import numpy as np
from dmrgpy import ysr
from dmrgpy.pyitensor import ddmrg
from dmrgpy.pyitensor.mposet import OperatorSet, from_mpo
from dmrgpy.pyitensor.mpsalgebra import inner, applyMPO, nmultMPO
from dmrgpy.pyitensor.mpsalgebra import sum as mps_sum
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.mpobuilder import to_mpo
from dmrgpy.pyitensor.chain import _BUILD_CUTOFF

T0 = time.time()


def P(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


nw, cm, nsw = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
ccut, cmax = float(sys.argv[4]), int(sys.argv[5])
omegas = [float(w) for w in (sys.argv[6] if len(sys.argv) > 6 else "0,0.3").split(",")]
ETA = float(sys.argv[7]) if len(sys.argv) > 7 else 0.02
LAMBDA = 2.0
JK = 2*0.15*ysr.lambda_factor(LAMBDA)
fc = ysr.spin_chain_on_metal(2, nw, site=[0, 1], Js=0.3, JK=JK, Lambda=LAMBDA,
                             order="sides", itensor_version="python")
fc.maxm, fc.nsweeps, fc.cutoff = 64, 10, 1e-10
e0 = float(np.real(fc.gs_energy()))
s = fc._session
H, wf = s.H, s.wf0
n0 = inner(wf, wf).real
hw = applyMPO(H, wf, cutoff=0.0, maxdim=10**9, method="exact")
hw.noPrime("Site")
hh, ee = inner(hw, hw).real/n0, inner(wf, hw).real/n0
Dh = max(ind.dim for i in range(1, H.length()+1) for ind in H.A(i).inds
         if ind.hastags("Link"))
P("ns=%d E0=%.10f D(H)=%d compress cutoff=%g maxdim=%d cvm_maxm=%d eta=%g"
  % (fc.ns, e0, Dh, ccut, cmax, cm, ETA))


def mult(A, B):
    out = nmultMPO(A, B.copy().prime(), cutoff=ccut, maxdim=cmax)
    out.mapPrime(2, 1)
    return out


def idmpo(z):
    a = AutoMPO(s.sites)
    a.add(z, "Id", 1)
    return to_mpo(a, cutoff=_BUILD_CUTOFF, maxdim=cmax)


t = time.time()
H2c = mult(H, H)
P("H^2 compressed in %.1fs, max link %d" % (time.time()-t, max(
    ind.dim for i in range(1, H.length()+1) for ind in H2c.A(i).inds
    if ind.hastags("Link"))))
E2 = from_mpo(H2c).expect(wf).real/n0 - hh
P("H^2 compressed on GS: error %.3g absolute, %.3g eta^2 (eta=%g), "
  "%.3g eta^2 (eta=%g)" % (E2, E2/ETA**2, ETA, E2/(ETA/4)**2, ETA/4))
lay_base = OperatorSet([(1.0, [H, H]), (1.0, [H])])
sq_base = OperatorSet([(1.0, [H2c]), (1.0, [H])])

X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
S2 = s._mpo(X.to_terms())
b = applyMPO(S2, wf, cutoff=0.0, maxdim=10**9, method="exact")
b.noPrime("Site")
b = b*(-ETA)

for w in omegas:
    c = e0 + w
    exact = hh - 2*c*ee + c*c + ETA**2
    Mc = mps_sum(mult(mps_sum(H, idmpo(-c), cutoff=ccut, maxdim=cmax),
                      mps_sum(H, idmpo(-c), cutoff=ccut, maxdim=cmax)),
                 idmpo(ETA**2), cutoff=ccut, maxdim=cmax)
    routes = dict(lib=from_mpo(Mc),
                  sq=sq_base.with_coefficients([1.0, -2*c], c*c+ETA**2),
                  lay=lay_base.with_coefficients([1.0, -2*c], c*c+ETA**2))
    for name, op in routes.items():
        g = (op.expect(wf).real/n0 - exact)/ETA**2
        if nsw == 0:
            P("w=%g %-3s GS err %.3g eta^2" % (w, name, g))
            continue
        t = time.time()
        x, W, sw = ddmrg.correction_vector(op, b, cm, nsw, fc.cutoff)
        dt = time.time() - t
        xx = inner(x, x).real
        xerr = (op.expect(x).real - routes["lay"].expect(x).real)/xx/ETA**2
        Wt = routes["lay"].expect(x).real - 2*inner(b, x).real
        mv = sum(r["matvecs"] for r in sw)
        mid = x.length()//2
        Le = op.left_environments(x)[mid-1]
        Re = op.right_environments(x)[mid+2]
        f, _, _, v = op.two_site_matvec(Le, Re, x, mid)
        f(v)
        t1 = time.time()
        for _ in range(20):
            f(v)
        tmv = (time.time()-t1)/20
        P("w=%g %-3s GS err %.3g eta^2 | x err %.3g eta^2 | neg %d of %d "
          "solves | min curv %.3g eta^2 | cap(last) %d | weight(true W) "
          "%.8g (own W %.8g) | mid matvec %.3g ms | %.3g ms/matvec in sweep, %d matvecs, %.1fs"
          % (w, name, g, xerr, sum(r["negative"] for r in sw),
             sum(r["solves"] for r in sw),
             min(r["min_curvature"] for r in sw)/ETA**2, sw[-1]["at_cap"],
             -Wt/(np.pi*ETA), -W/(np.pi*ETA), 1e3*tmv, 1e3*dt/mv, mv, dt))
