"""Regressions of the LOW findings of the 2026-12-10 hole hunt.

A state on another site set. On itensor_version=3 a state whose site
indices are not those of the chain (another sector, the same sector set
again, a deepcopy, another chain) aborted the whole process (SIGABRT) in
vev(wf=), Operator*MPS, evolve_and_measure(wf=) and the biorthogonal
evolution; "python" raised, but across chains with an unclear
"scalar() called on a rank-24 ITensor". Since 2026-12-19 such a state is
converted exactly to the chain's site set (mpsinterop.py,
docs/mps_interop_plan.md): the same sector set again, a deepcopy and
another chain give the numbers of the chain the state came from, and a
state of another sector raises a ValueError naming its weight outside
the sector. The v3 cases run in a fresh interpreter, so that a
regression to the abort fails the test instead of killing pytest.
"""
import os
import subprocess
import sys

import pytest

from dmrgpy import cppext

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "src")

FOREIGN_SCRIPT = r"""
import sys
sys.path.insert(0, sys.argv[1])
import copy, warnings
warnings.simplefilter("ignore")
from dmrgpy import fermionchain, timedependent
V = eval(sys.argv[2])
n = 6
def chain():
    fc = fermionchain.Fermionic_Chain(n, itensor_version=V); fc.maxm = 32
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1]+fc.Cdag[i+1]*fc.C[i]
                           for i in range(n-1))
                       + sum(0.3*(-1)**i*fc.N[i] for i in range(n)))
    return fc
def moved():
    fc = chain(); fc.set_conserved_sector(Nf=2); wf = fc.get_gs()
    ref = fc.vev(fc.N[2]).real
    fc.set_conserved_sector(Nf=4); return fc, wf, ref
def same_again():
    fc = chain(); fc.set_conserved_sector(Nf=3); wf = fc.get_gs()
    ref = fc.vev(fc.N[2]).real
    fc.set_conserved_sector(Nf=3); return fc, wf, ref
def copied():
    fc = chain(); wf = fc.get_gs(); ref = fc.vev(fc.N[2]).real
    return copy.deepcopy(fc), wf, ref
def other():
    fc = chain(); wf = fc.get_gs(); ref = fc.vev(fc.N[2]).real
    return chain(), wf, ref
CASES = [
 ("vev", moved, lambda fc, wf: fc.vev(fc.N[2], wf=wf)),
 ("operator", moved, lambda fc, wf: fc.vev(fc.N[2], wf=fc.N[2]*wf)),
 ("mpo", moved, lambda fc, wf: fc.toMPO(fc.N[2])*wf),
 ("evolve", moved, lambda fc, wf: timedependent.evolve_and_measure(
      fc, operator=fc.N[2], nt=3, dt=0.1, wf=wf)),
 ("biorthogonal", moved, lambda fc, wf:
      fc.evolve_and_measure_biorthogonal(fc.N[2], wf, nt=3, dt=0.1)),
 ("same sector again", same_again, lambda fc, wf: fc.vev(fc.N[2], wf=wf)),
 ("set_gs", same_again, lambda fc, wf: (fc.set_gs(wf), fc.vev(fc.N[2]))[1]),
 ("deepcopy", copied, lambda fc, wf: fc.vev(fc.N[2], wf=wf)),
 ("other chain", other, lambda fc, wf: fc.vev(fc.N[2], wf=wf)),
]
for name, make, call in CASES:
    fc, wf, ref = make()
    try:
        out = call(fc, wf)
        val = complex(out).real if not isinstance(out, (tuple, list)) else 0.
        print("%s|returned|%r|%r" % (name, val, ref), flush=True)
    except ValueError as e:
        print("%s|ValueError|%r" % (name, float(getattr(e, "weight", -1.0))),
              flush=True)
# the overlap of a state of another chain, and a promoted state after the
# sector is cleared
fc, wf, ref = other()
print("dot|%r|" % abs(fc.get_gs().dot(wf)), flush=True)
# a state of a sector against a dense one of another chain: innerC
# crashed the process on v3 (2026-12-19); the overlap and the norm of the
# sum, with the dense state of the same charge
fs = chain(); fs.set_conserved_sector(Nf=3); ws = fs.get_gs()
fd = chain(); wd = fd.get_gs()
print("sector dot|%.15g|%.15g" % (abs(ws.dot(wd)), abs(wd.dot(ws))),
      flush=True)
print("sector sum|%.15g|%.15g" % ((ws + wd).norm()**2,
                                  2.0 + 2.0*ws.dot(wd).real), flush=True)
fc = chain(); fc.set_conserved_sector(Nf=2); fc.gs_energy()
fc.promote_to_dense(); wf = fc.wf0; fc.set_conserved_sector()
print("promoted|%r|" % fc.vev(sum(fc.N[i] for i in range(n)), wf=wf).real,
      flush=True)
"""


def _run_foreign(version):
    p = subprocess.run([sys.executable, "-c", FOREIGN_SCRIPT, SRC,
                        repr(version)], capture_output=True, text=True,
                       timeout=900)
    assert p.returncode == 0, (p.returncode, p.stdout[-2000:],
                               p.stderr[-2000:])
    return {line.split("|")[0]: line.split("|")[1:]
            for line in p.stdout.splitlines() if "|" in line}


@pytest.mark.parametrize("version", [
    pytest.param(3, marks=pytest.mark.skipif(not cppext.available(3),
                                             reason="v3 extension not built")),
    "python"])
def test_a_state_of_another_site_set_is_converted_or_refused(version):
    out = _run_foreign(version)
    # a state of the sector Nf=2 on the chain now at Nf=4 has all of its
    # weight outside the sector: refused by a ValueError naming it
    for name in ("vev", "operator", "mpo", "evolve", "biorthogonal"):
        kind, weight = out[name][:2]
        assert kind == "ValueError", (name, kind)
        assert float(weight) == pytest.approx(1.0, abs=1e-8), name
    # the same sector again, a copy and another chain: converted exactly,
    # the number of the chain the state came from
    for name in ("same sector again", "set_gs", "deepcopy", "other chain"):
        kind, val, ref = out[name][:3]
        assert kind == "returned", (name, kind, val)
        assert float(val) == pytest.approx(float(ref), abs=1e-8), name
    assert float(out["dot"][0]) == pytest.approx(1.0, abs=1e-8)
    # the dense ground state is at half filling, the sector's state
    a, b = (float(x) for x in out["sector dot"][:2])
    assert a == pytest.approx(1.0, abs=1e-8) and b == pytest.approx(1.0, abs=1e-8)
    a, b = (float(x) for x in out["sector sum"][:2])
    assert a == pytest.approx(b, abs=1e-8)
    # the promoted state of the Nf=2 sector, read after the sector is
    # cleared, still holds two fermions
    assert float(out["promoted"][0]) == pytest.approx(2.0, abs=1e-8)


# The device Lanczos stop near zero. Its stop was relative to the level's
# own |theta| (ARPACK's at tol=0), which the rounding of the residual never
# reaches for a level at zero: the AKLT chain (E0=0, 4-fold) ran the whole
# restart budget, about 200 s, before it fell back to ARPACK. The floor is
# now eps times the spectral extent of the projected matrix.

def _aklt_matrix(n):
    from dmrgpy import spinchain
    sc = spinchain.Spin_Chain(["S=1"]*n)
    h = 0
    for i in range(n-1):
        ss = sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.5*ss + (1./6.)*ss*ss + 1./3.
    sc.set_hamiltonian(h)
    return sc.get_ED_obj().get_hamiltonian()


def test_device_lanczos_converges_on_a_level_at_zero(monkeypatch):
    pytest.importorskip("jax")
    import warnings
    import numpy as np
    from dmrgpy.algebra import algebra
    from dmrgpy.edtk import device
    H = _aklt_matrix(8) # dim 6561, above device.MIN_DIM
    assert H.shape[0] >= device.MIN_DIM
    # 200 restarts is ten times what the fixed stop needs here; the old
    # one ran all of them and warned
    monkeypatch.setattr(device, "LANCZOS_MAX_RESTARTS", 200)
    device.set_backend("jax")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            es, vs = algebra.lowest_states(H, n=4)
    finally:
        device.set_backend("numpy")
    # the four AKLT ground states of an open chain sit exactly at zero
    assert np.max(np.abs(es)) < 1e-12


# A constant in H and the v3 variance. <H H> - 2E<H> + E^2 has a roundoff
# of order eps E^2, so at C/S of about 470 converged states read 1e-10 S^2
# and warned "not converged; raise maxm". The variance does not depend on
# C: Var(H+C) = Var(H) on the same states.

def _heisenberg(version, L=8, C=0.0):
    from dmrgpy import spinchain
    sc = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)
    h = 0
    for i in range(L-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    h = h + 0.3*sc.Sz[0] # lifts the degeneracy of the levels
    sc.set_hamiltonian(h + C if C else h)
    sc.maxm = 64
    sc.nsweeps = 15
    return sc, h


@pytest.mark.skipif(not cppext.available(3), reason="v3 extension not built")
def test_v3_variance_does_not_see_a_constant_in_h():
    import warnings
    import numpy as np
    from dmrgpy import vev
    from dmrgpy.groundstate import energy_scale
    C = 1e4
    sc, h = _heisenberg(3, C=C)
    S = energy_scale(sc)
    assert C/S > 400
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        es, wfs = sc.get_excited_states(n=3, purify=False)
    assert not [x for x in w if "fluctuation" in str(x.message)]
    ed = np.sort(np.real(_heisenberg(3)[0].get_excited(n=3, mode="ED")))
    assert np.allclose(np.array(es) - C, ed, atol=1e-8*S)
    # the same states measured on H without the constant, nothing truncated
    exact = np.array([abs(vev.energy_variance(sc, h, wf=x)) for x in wfs])
    var = np.array(sc.excited_variances)
    assert np.all(var < 1e-14*S**2)
    assert np.allclose(var, exact, rtol=0.0, atol=1e-14*S**2)


# A constant in H and the "python" Davidson stop. The stop was relative to
# max(|theta|, max|diag|), both of which carry the constant, so at C/S of
# about 4700 the penalized excited states stopped 2e-8 to 3e-8 of S off ED
# whatever maxm and nsweeps. The scale is now that of H without C.

def test_python_excited_levels_do_not_move_with_a_constant():
    import numpy as np
    from dmrgpy.groundstate import energy_scale
    sc0, _ = _heisenberg("python")
    S = energy_scale(sc0)
    ed = np.sort(np.real(sc0.get_excited(n=3, mode="ED")))
    for C in (1e5,):
        sc, _ = _heisenberg("python", C=C)
        assert C/S < 1 or C/S > 4000
        es, _ = sc.get_excited_states(n=3)
        assert np.allclose(np.array(es) - C, ed, rtol=0.0, atol=2e-10*S), C
        e0 = sc.gs_energy()
        assert abs(e0 - C - ed[0]) < 2e-10*S, C


@pytest.mark.parametrize("version", [3])
def test_a_sum_of_states_of_two_site_sets_is_their_sum(version):
    """wf_a + wf_b of two chains aborted the process on v3 (ITensor's
    operator+=); it raised ValueError from audit_2026_12_13, and since
    2026-12-19 the state of the other chain is converted exactly to the
    first one's sites (mpsinterop.py), so the sum is the sum."""
    from dmrgpy import spinchain, cppext
    if version == 3 and not cppext.available(3):
        pytest.skip("no v3 extension")
    def one():
        sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
        sc.set_hamiltonian(sum(sc.Sz[i]*sc.Sz[i+1] for i in range(3)))
        return sc.get_gs()
    wa, wb = one(), one()
    s = wa + wb
    assert abs(s.dot(s) - (2.0 + 2.0*wa.dot(wb).real)) < 1e-8
    assert abs((wa + wa).dot(wa) - 2.0) < 1e-8
