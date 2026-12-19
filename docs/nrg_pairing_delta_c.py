"""Delta_c/T_K of a Kondo spin 1/2 on a BCS band by Route A of the exact
NRG (docs/nrg_pairing_plan.md, section 7): the gap at which the ground
state changes parity, against Wilson's Kondo temperature of the same
chain without the gap (nrgthermo.kondo_temperature, the slope of
T chi_imp). The DMRG value of ysr.py is a ratio of four-twist means of
3.94 on the mean mesh and 3.938 on zp at rho J = 0.1, with Delta_c =
4.262e-5 on zp (docs/development.md, "Delta_c and T_K on the new mesh").

For every twist z, Delta_c is a bisection in ln Delta of the sign of
E_odd - E_even of the last shell, on one chain for the whole bracket,
long enough to reach the lower end of the bracket over stop (50 by
default), then a linear interpolation in ln Delta. Only the energies are
computed (no operator is carried). T_K comes from kondo_nrg on the same
mesh, z and chain coupling.

    python docs/nrg_pairing_delta_c.py                 # the full run
    python docs/nrg_pairing_delta_c.py --nz 1 --keep 400 --steps 10

Measured on D22 (2026-12-19, one core, about one minute): on zp the
four-twist means are Delta_c = 4.2621e-5 and T_K(W) = 1.0818e-5, a
ratio of 3.9397 against the DMRG 3.938, with Delta_c per twist within
5e-6 of the DMRG table at z = 0 (4.575056e-5 against 4.575062e-5); keep
1600 for both gives the same means to seven digits. On the mean mesh
(J A_Lambda on the chain) Delta_c = 5.5236e-5 and the ratio is 3.9493,
against the DMRG 5.521e-5 and 3.947.
"""

import argparse
import time

import numpy as np

from dmrgpy import nrgpairing, nrgspectral, nrgthermo, wilsonchain
from dmrgpy.ysr import lambda_factor
from dmrgpy.ysrtk.zaverage import twists


def parity_split(Delta, J, z, n, keep, Lambda, mesh):
    """E_odd - E_even of the last shell of the chain of n sites."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, z=z, mesh=mesh)
    ec, t, _, _ = nrgpairing.rotated_chain(eps, t, Delta)
    start = nrgpairing.pairing_shell(Delta, JK=J, omega=np.sqrt(Lambda)*t[0],
                                     operators="ldos")
    start.ops, start.shift, start.anti = {}, {}, {}
    shells = nrgspectral.iterate(start, ec[1:], t, keep=keep, flip=True)
    return nrgpairing._parity_split(shells[-1].e)


def chain_length(Delta_lo, stop, Lambda, mesh, z):
    """The fewest sites whose last hopping is below Delta_lo/stop."""
    eps, t = wilsonchain.wilson_chain(120, Lambda=Lambda, z=z, mesh=mesh)
    return int(np.argmax(np.abs(t) < Delta_lo/stop)) + 2


def delta_c(J, z, T_K, keep, Lambda, mesh, stop, steps):
    lo, hi = 2.0*T_K, 8.0*T_K
    n = chain_length(lo, stop, Lambda, mesh, z)
    f = {x: parity_split(x, J, z, n, keep, Lambda, mesh) for x in (lo, hi)}
    while f[lo]*f[hi] > 0: # widen the bracket, on a longer chain
        lo, hi = lo/2.0, hi*2.0
        n = chain_length(lo, stop, Lambda, mesh, z)
        f = {x: parity_split(x, J, z, n, keep, Lambda, mesh) for x in (lo, hi)}
    for _ in range(steps):
        mid = np.sqrt(lo*hi)
        fm = parity_split(mid, J, z, n, keep, Lambda, mesh)
        if fm*f[lo] > 0:
            lo = mid
        else:
            hi = mid
        f[mid] = fm
    # linear in ln Delta between the last two points of opposite sign
    a, b = np.log(lo), np.log(hi)
    return float(np.exp(a - f[lo]*(b - a)/(f[hi] - f[lo]))), n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rhoJ", type=float, default=0.1)
    p.add_argument("--Lambda", type=float, default=4.0)
    p.add_argument("--mesh", default="zp")
    p.add_argument("--nz", type=int, default=4)
    p.add_argument("--keep", type=int, default=800)
    p.add_argument("--keep_tk", type=int, default=800)
    p.add_argument("--n_tk", type=int, default=50)
    p.add_argument("--stop", type=float, default=50.0)
    p.add_argument("--steps", type=int, default=16)
    a = p.parse_args()
    J = 2.0*a.rhoJ # the chain coupling, rho = 1/(2D) with D = 1
    if a.mesh == "mean":
        J = J*lambda_factor(a.Lambda)
    rows = []
    for z in twists(a.nz):
        t0 = time.time()
        res = nrgthermo.kondo_nrg(a.n_tk, J=J, Lambda=a.Lambda, z=z,
                                  mesh=a.mesh, keep=a.keep_tk)
        T_K = nrgthermo.kondo_temperature(res)["T_K"]
        t1 = time.time()
        Dc, n = delta_c(J, z, T_K, a.keep, a.Lambda, a.mesh, a.stop, a.steps)
        rows.append((z, T_K, Dc))
        print("z %.3f  T_K(W) %.6e (%.0f s)  Delta_c %.6e on %d sites "
              "(%.0f s)  ratio %.4f" % (z, T_K, t1 - t0, Dc, n,
                                        time.time() - t1, Dc/T_K), flush=True)
    T_K = np.mean([r[1] for r in rows])
    Dc = np.mean([r[2] for r in rows])
    print("mean over %d twists: T_K(W) %.6e  Delta_c %.6e  ratio of the "
          "means %.4f (DMRG of ysr.py: 3.938 on zp, 3.94 on mean)"
          % (len(rows), T_K, Dc, Dc/T_K))


if __name__ == "__main__":
    main()
