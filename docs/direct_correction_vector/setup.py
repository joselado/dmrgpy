"""Shared setup of the conv scripts: the model, the sector ED ground state
as an MPS, the exact B|GS> and the exact correction vectors."""
import numpy as np
import tk
from tk import P


class Case:
    pass


def setup(nw, gs_cutoff=1e-14, gs_chi=None, lib_gs=True, k_levels=4, gs_tol=1e-12):
    from dmrgpy import ysr
    S = Case()
    fc = tk.model(nw, "python")
    S.fc, S.nw, S.ns = fc, nw, fc.ns
    s = fc._session
    S.sites = s.sites
    if lib_gs:
        S.e0_lib = float(np.real(fc.gs_energy()))
        S.gs_lib = s.mps_site_arrays(s.wf0)
    fc.get_hamiltonian() if hasattr(fc, "get_hamiltonian") else None
    if s.H is None:
        s.set_hamiltonian(fc.hamiltonian.to_terms())
    S.Ws = tk.realify(tk.mpo_arrays(s.H))
    S.rH = tk.resolved(S.sites, fc.hamiltonian)
    S.spins = list(fc.spin_sites)
    nh = S.ns//2
    S.nh = nh
    S.sec0 = tk.Sector(S.ns, nh, nh, 0, S.spins)
    if S.sec0.dim > 3e6:        # a large build: wait for the memory
        import time
        for k in range(90):
            av = [int(l.split()[1]) for l in open("/proc/meminfo")
                  if l.startswith("MemAvailable")][0]/1e6
            if av > 14:
                break
            if k % 10 == 0:
                P("waiting for memory: %.1f GB available, sector dim %d"
                  % (av, S.sec0.dim))
            time.sleep(60)
        else:
            raise SystemExit("not enough memory for the sector of %d states"
                             % S.sec0.dim)
    S.H0 = tk.sparse_op(S.rH, S.sec0, S.sec0)
    w, v = tk.lanczos_ground(S.H0, k=k_levels, tol=gs_tol)
    S.levels = w
    P("ED ground state: residual |H g - E g| = %.1e, gap to the next level "
      "of the sector %.3e" % (np.linalg.norm(S.H0 @ v[:, 0] - w[0]*v[:, 0]),
                              w[1] - w[0]))
    S.E0 = float(w[0])
    S.g = v[:, 0]
    S.gmps, disc, sv = tk.sector_to_mps(S.g, S.sec0, chi=gs_chi,
                                        cutoff=gs_cutoff)
    S.gs_schmidt = sv
    if max(disc) > 1e-13:
        # one ground state for both sides: the truncated one
        g2 = tk.mps_to_sector(S.gmps, S.sec0)
        nrm = np.linalg.norm(g2)
        S.gmps = tk.scale(S.gmps, 1.0/nrm)
        S.g = np.real(g2/nrm)
        P("ground state truncated: overlap with the exact one %.12f, "
          "energy above E0 %.2e" % (abs(np.dot(S.g, v[:, 0])),
                                    np.dot(S.g, S.H0 @ S.g) - S.E0))
    P("ns=%d sector dim %d nnz %d  levels %s  gs bonds %s (discarded %.1e)"
      % (S.ns, S.sec0.dim, S.H0.nnz, np.array2string(w, precision=10),
         [a.shape[2] for a in S.gmps[:-1]], max(disc)))
    if lib_gs:
        gd = tk.mps_to_sector(S.gs_lib, S.sec0)
        P("library gs: E0 %.12f (ED %.12f, diff %.2e), weight in sector "
          "%.12f, overlap with ED gs %.12f"
          % (S.e0_lib, S.E0, S.e0_lib - S.E0, np.linalg.norm(gd)**2,
             abs(np.vdot(S.g, gd))))
    Xs = ysr.tunneling_operators(fc, imp=fc.impurities[0])
    S.X = Xs[0]
    S.Xd = Xs[0].get_dagger()
    S.chan = {}
    for name, B, dN, dS in (("e", S.X, +1, +1), ("h", S.Xd, -1, -1)):
        C = Case()
        C.B = B
        C.A = S.Xd if name == "e" else S.X
        C.rB = tk.resolved(S.sites, B)
        C.sec = tk.Sector(S.ns, nh + dN, nh, dS, S.spins)
        C.Bm = tk.sparse_op(C.rB, S.sec0, C.sec)
        C.v0 = C.Bm @ S.g
        C.H = tk.sparse_op(S.rH, C.sec, C.sec)
        C.Bmpo = tk.realify(tk.mpo_arrays(s._mpo(B.to_terms())))
        bm = tk.apply_mpo(C.Bmpo, S.gmps)
        C.Bgs, _ = tk.compress(bm, None, 1e-15)
        chk = np.linalg.norm(tk.mps_to_sector(C.Bgs, C.sec) - C.v0)
        P("channel %s: target sector dim %d nnz %d, ||B gs||^2 = %.12g, "
          "MPS against sparse %.1e, chi(B gs) = %d"
          % (name, C.sec.dim, C.H.nnz, np.dot(C.v0, C.v0), chk,
             tk.maxbond(C.Bgs)))
        S.chan[name] = C
    return S


def exact_x(S, name, args, eta=tk.ETA, label=""):
    """For each excitation energy of args: (weight, x = M^-1 b as a
    sector vector, y the complex correction vector), b = -eta B|gs>."""
    C = S.chan[name]
    zs = [S.E0 + a + 1j*eta for a in args]
    ys, tri, res = tk.lanczos_resolvent(C.H, C.v0, zs, label=label)
    out = []
    for y in ys:
        out.append((float(-np.vdot(C.v0, y).imag/np.pi), np.imag(y).copy(), y))
    return out, tri


def poles(tri, v0norm2, E0):
    """Ritz poles and weights of the Lanczos tridiagonal."""
    al, be = tri
    import scipy.linalg as sla
    w, v = sla.eigh_tridiagonal(al, be)
    return w - E0, v0norm2*v[0]**2
