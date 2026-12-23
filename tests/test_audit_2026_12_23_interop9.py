"""Objects that move between chains and processes, and two small chains: an
MPO set as the Hamiltonian of a copy of its chain, a pickled "python" chain,
the spin-boson model by ED, and the dimension of every kind of chain."""
import os
import subprocess
import sys

import numpy as np
import pytest

from dmrgpy import (bosonchain, cppext, degeneracy, fermionchain, mixedchain,
                    parafermionchain, spinchain)

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "src")
v3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))


def run(script, *args):
    """The lines name|value of a script in its own interpreter"""
    p = subprocess.run([sys.executable, "-c", script, SRC] + list(args),
                       capture_output=True, text=True, timeout=300)
    assert p.returncode == 0, (p.returncode, p.stdout[-2000:],
                               p.stderr[-2000:])
    return dict(line.split("|") for line in p.stdout.splitlines()
                if "|" in line)


def kron(*ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out


SX = np.array([[0., 1.], [1., 0.]])/2.
SY = np.array([[0., -1j], [1j, 0.]])/2.
SZ = np.diag([1., -1.])/2.


# ------------------------------------------------- an MPO and other sessions

MPO_SCRIPT = """
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
from dmrgpy import spinchain
def chain(n=4):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
    sc.maxm = 20; sc.nsweeps = 10
    return sc
def terms(sc):
    return sum(sc.SS(i, i+1) for i in range(sc.ns-1)) + 0.3*sum(sc.Sz)
def out(name, x): print("%s|%.12f" % (name, np.real(x)), flush=True)
sc = chain(); h = terms(sc); H = sc.toMPO(h)
sc.set_hamiltonian(H)
out("copy e0", sc.copy().gs_energy())
out("lowest e0", sc.lowest_eigenvalue(H))
out("bandwidth bw", sc.bandwidth(H))
X = sc.toMPO(sum(sc.Sx))
sc.set_hamiltonian(H - 0.3*X*X)
out("algebra ex", sc.copy().gs_energy())
S = sc.toMPO(sum(sc.SS(i, i+1) for i in range(3))) + sc.toMPO(0.3*sum(sc.Sz))
sc.set_hamiltonian(S)
c = sc.copy(); c.maxm = 2; c.gs_energy() # the sum keeps its bond of 5
c.maxm = 20; c.restart()
out("after a small maxm e0", c.gs_energy())
sc.set_hamiltonian(H)
sc.set_conserved_sector(Sz=-2)
out("sector es", sc.gs_energy())
sc.set_conserved_sector()
out("dense again e0", sc.gs_energy())
sc.setup_cpp(version=3)
out("new session e0", sc.gs_energy())
try: chain(5).lowest_eigenvalue(H)
except ValueError: print("other sites|refused", flush=True)
"""


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not compiled")
def test_an_mpo_hamiltonian_follows_the_site_indices():
    """In its own process, since ITensor aborts on foreign site indices"""
    n = 4
    ops = [[kron(np.eye(2**i), s, np.eye(2**(n-i-1))) for i in range(n)]
           for s in (SX, SY, SZ)]
    H = sum(s[i] @ s[i+1] for s in ops for i in range(n-1)) + 0.3*sum(ops[2])
    X = sum(ops[0])
    e = np.linalg.eigvalsh(H)
    sector = np.isclose(np.diag(sum(ops[2])), -1.) # Sz=-2 in units of 1/2
    ref = {"e0": e[0], "bw": e[-1]-e[0],
           "ex": np.linalg.eigvalsh(H - 0.3*X @ X)[0],
           "es": np.linalg.eigvalsh(H[sector][:, sector])[0]}
    out = run(MPO_SCRIPT)
    assert out.pop("other sites") == "refused"
    assert len(out) == 8
    for name, val in out.items():
        assert float(val) == pytest.approx(ref[name.split()[-1]], abs=1e-6), name


@pytest.mark.parametrize("version", [v3, "python"])
def test_product_and_sum_of_operators_of_two_chains(version):
    """Traces of A*B and A+B, with A and B built on two chains"""
    a, b = (spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=version)
            for _ in range(2))
    A = a.toMPO(a.Sx[0]*a.Sy[1] + 0.5)
    B = b.toMPO(2.0*b.Sy[1]*b.Sx[0] + 0.25)
    # Tr(Sx Sx) Tr(Sy Sy) = 1/4 on two spins, times 2 for the third one
    assert (A*B).trace() == pytest.approx(2.0*0.25*2 + 0.125*8, abs=1e-6)
    assert (A + B).trace() == pytest.approx(0.75*8, abs=1e-6)


# ---------------------------------------------------- a chain in a pickle

PICKLE_SCRIPT = """
import sys, pickle
sys.path.insert(0, sys.argv[1])
import numpy as np
from dmrgpy import spinchain
if sys.argv[3] == "write":
    sc = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version="python")
    sc.maxm = 20; sc.nsweeps = 8
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(7)) + 0.3*sc.Sz[0])
    sc.gs_energy()
    with open(sys.argv[2], "wb") as f: pickle.dump(sc, f)
else: # the first indices this process makes meet those of the file
    with open(sys.argv[2], "rb") as f: sc = pickle.load(f)
    for i in range(8):
        print("%d|%.12f" % (i, sc.vev(sc.Sz[i], wf=sc.wf0).real))
"""


def test_a_python_chain_loaded_in_another_process(tmp_path):
    name = str(tmp_path/"sc.pkl")
    run(PICKLE_SCRIPT, name, "write")
    out = run(PICKLE_SCRIPT, name, "read")
    sc = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(7)) + 0.3*sc.Sz[0])
    for i in range(8):
        ref = sc.vev(sc.Sz[i], mode="ED").real
        assert float(out[str(i)]) == pytest.approx(ref, abs=1e-6)


# ------------------------------------------------------- spins and bosons

def boson(d):
    """a, N, X and P of a mode of d levels"""
    a = np.diag(np.sqrt(np.arange(1, d)), 1)
    return a, a.T @ a, a + a.T, 1j*(a.T - a)


@pytest.mark.parametrize("version", [v3, "python"])
def test_one_spin_and_one_mode(version):
    """An anisotropic Rabi model against its dense matrix. The sign of the
    P term counts: Sx X + Sy P and Sx X - Sy P have other levels."""
    d, w, dz, gx, gy = 6, 1.0, 0.7, 0.4, 0.25
    _, N, X, P = boson(d)
    H = (w*kron(np.eye(2), N) + dz*kron(SZ, np.eye(d))
         + gx*kron(SX, X) + gy*kron(SY, P))
    es, vs = np.linalg.eigh(H)
    sb = bosonchain.SpinBoson_Chain(["S=1/2", "B%d" % d],
                                    itensor_version=version)
    sb.set_hamiltonian(w*sb.N[1] + dz*sb.Sz[0] + gx*sb.Sx[0]*sb.X[1]
                       + gy*sb.Sy[0]*sb.P[1])
    assert sb.gs_energy() == pytest.approx(es[0], abs=1e-6)
    v = vs[:, 0]
    assert sb.vev(sb.N[1]).real == pytest.approx(
        np.vdot(v, kron(np.eye(2), N) @ v).real, abs=1e-5)
    assert np.allclose(np.sort(sb.get_excited(n=4, mode="ED").real), es[:4],
                       atol=1e-8)


def test_ed_of_a_spin_boson_chain_against_the_mps():
    """A spin 1, a mode and a spin 1/2: the dense matrix, the ED object and
    the "python" backend"""
    a, N, X, P = boson(3)
    s = 1/np.sqrt(2)
    S1X = np.array([[0, s, 0], [s, 0, s], [0, s, 0]])
    S1Y = 1j*np.array([[0, -s, 0], [s, 0, -s], [0, s, 0]])
    S1Z = np.diag([1., 0., -1.])
    I3, I2 = np.eye(3), np.eye(2)
    H = (kron(I3, N, I2) + 0.5*kron(S1Z, I3, I2) + 0.3*kron(S1X, X, I2)
         + 0.2*kron(I3, P, SY) + 0.4*kron(S1Y, I3, SY)
         + 0.15*kron(S1Z @ S1Z, I3, SZ))
    sb = bosonchain.SpinBoson_Chain(["S=1", "B3", "S=1/2"],
                                    itensor_version="python")
    sb.maxm = 20
    sb.set_hamiltonian(sb.N[1] + 0.5*sb.Sz[0] + 0.3*sb.Sx[0]*sb.X[1]
                       + 0.2*sb.P[1]*sb.Sy[2] + 0.4*sb.Sy[0]*sb.Sy[2]
                       + 0.15*sb.Sz[0]*sb.Sz[0]*sb.Sz[2])
    es = np.linalg.eigvalsh(H)
    M = np.asarray(sb.toMPO(sb.hamiltonian, mode="ED").SO.todense())
    assert np.allclose(np.linalg.eigvalsh(M), es, atol=1e-10)
    assert sb.gs_energy() == pytest.approx(es[0], abs=1e-6)


# ------------------------------------------------- the size of the space

def _bosons():
    c = bosonchain.Bosonic_Chain(3, maxnb=[3]*3)
    return c, sum(c.N), 1., 3 # one boson on three sites


def _spin_boson():
    c = bosonchain.SpinBoson_Chain(["S=1/2", "B3", "S=1"])
    return c, c.N[1], 2., 6 # the spins are free


def _native():
    c = fermionchain.Spinful_Fermionic_Chain_Native(3)
    return c, sum(c.Ntot), 1., 6 # one electron, three sites, two spins


def _parafermions(Z):
    c = parafermionchain.Parafermionic_Chain(3, Z=Z)
    h = sum(c.Tau)
    return c, h + h.get_dagger(), 6., 1 # every site at the eigenvalue 1


def _mixed():
    c = mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "F", "1/2"])
    return c, c.Ntot[1], 1., 8 # an electron and two free spins


@pytest.mark.parametrize("build", [_bosons, _spin_boson, _native,
                                   lambda: _parafermions(3),
                                   lambda: _parafermions(4), _mixed],
                         ids=["boson", "spin-boson", "native", "Z3", "Z4",
                              "mixed"])
def test_pole_count_on_every_kind_of_chain(build):
    """The number of levels in a circle is the average trace of the
    resolvent times the dimension of the space, here counted by hand"""
    c, h, e, exact = build()
    c.set_hamiltonian(h)
    got = degeneracy.pole_eigenvalue_degeneracy(c, h, e, delta=0.2)
    assert got == pytest.approx(exact, abs=1e-6)
    dim = c.toMPO(h, mode="ED").SO.shape[0]
    assert np.exp(c.get_logdimension()) == pytest.approx(dim, rel=1e-12)


def test_pole_count_in_a_conserved_sector():
    """Of the six states of four spins 1/2 with Sz=0, two (uudd and dduu)
    have the Ising energy 1/4; the full space has more of them"""
    sc = spinchain.Spin_Chain(["S=1/2"]*4)
    h = sum(sc.Sz[i]*sc.Sz[i+1] for i in range(3))
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    got = degeneracy.pole_eigenvalue_degeneracy(sc, h, 0.25, delta=0.2)
    assert got == pytest.approx(2., abs=1e-6)
