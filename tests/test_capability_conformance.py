"""Every cell of the capability table that has a probe is run.

A probe is one small public calculation of a capability. On a backend
whose status is "yes" or "partial" its result agrees with the reference
of the probe; where the status is "no" the call raises
capabilities.REFUSAL. The reference is the same probe on a chain pinned
to ED, or an exact number when ED has no route for the call.

A cell that disagrees is not fixed by an edit of the table. It goes into
KNOWN_DISAGREEMENTS with its reason, as a strict xfail, until the code or
the author settles it. A cell that fails in a fraction of the runs goes
into KNOWN_UNSTABLE with the measured rate. A row without a probe is in NO_PROBE: its cells
are written in the table and checked by nothing here.
"""
import functools
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import bosonchain, capabilities as cap, cppext, fermionchain
from dmrgpy import infinitechain, mixedchain, mode, spinchain, timedependent

from _helpers import julia_live_param, setup_backend

ED = "ED"
N = 6  # sites of the probe chains: ED is instant, and DMRG has to sweep


def _on(chain, backend):
    """Put the chain on the backend, with a pinned sweep schedule."""
    if backend == ED:
        chain.mode = "ED"
    else:
        setup_backend(chain, backend)
        # a silent fallback to ED would make the cell pass by itself
        assert mode.resolve_mode(chain) == "DMRG"
    chain.maxm = 40
    chain.nsweeps = 12
    return chain


def _spin(backend, n=N):
    """XXZ chain in a field that grows along the chain: no degeneracy."""
    sc = _on(spinchain.Spin_Chain([2] * n), backend)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
        h = h + 0.7 * sc.Sz[i] * sc.Sz[i + 1]
    for i in range(n):
        h = h + 0.3 * (1 + 0.1 * i) * sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def _non_hermitian_spin(backend):
    sc = _spin(backend)
    sc.set_hamiltonian(sc.hamiltonian + 0.3j * sc.Sz[0] + 0.2 * sc.Sx[2])
    return sc


def _fermion(backend, n=N):
    """Interacting spinless fermions with a potential that grows."""
    fc = _on(fermionchain.Fermionic_Chain(n), backend)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + 0.5 * fc.N[i] * fc.N[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h - 0.2 * (1 + 0.1 * i) * fc.N[i]
    fc.set_hamiltonian(h)
    return fc


# ---------------------------------------------------------------- probes

def p_gs_energy(b):
    return _spin(b).gs_energy()


def p_gs_cbe(b):
    sc = _spin(b)
    sc.dmrg_method = "CBE"
    return sc.gs_energy()


def p_excited(b):
    return np.array(_spin(b).get_excited(n=3))


def p_sector(b):
    sc = _spin(b)
    sc.set_conserved_sector(Sz=2)
    sztot = sum(sc.Sz[i] for i in range(N))
    return np.array([sc.gs_energy(), sc.vev(sztot)])


def p_sector_modular(b):
    fc = _fermion(b)
    pair = sum((fc.C[i]*fc.C[i+1] for i in range(N-1)), 0)
    fc.set_hamiltonian(fc.hamiltonian + 0.4*(pair + pair.get_dagger()))
    out = []
    for parity in (0, 1):
        fc.set_conserved_sector(Pf=parity)
        out += [fc.gs_energy(), fc.vev(fc.N[0]*fc.N[1])]
    return np.array(out)


def p_charge_gap(b):
    fc = _fermion(b)
    out = [fc.get_charge_gap()]
    fc.set_conserved_sector(Nf=3)
    return np.array(out + [fc.get_charge_gap()])


def p_thermal_vev(b):
    sc = _spin(b)
    return sc.vev(sc.Sz[0]*sc.Sz[1], T=0.7)


def p_thermal_dynamical(b):
    sc = _spin(b)
    return sc.get_dynamical_correlator(
        name=(sc.Sz[0], sc.Sz[1]), T=0.7, delta=0.4, es=np.array([-0.8, 1.1]),
        submode="ED" if sc.mode == "ED" else "CVM_explicit")[1]


def p_bond_ramp(b):
    sc = _spin(b)
    sc.bond_ramp = True
    return sc.gs_energy()


def p_applyinverse(b):
    sc = _spin(b)
    wf = sc.get_gs()
    return wf.dot(sc.applyinverse(sc.hamiltonian + 10., wf))


def p_exponential(b):
    sc = _spin(b)
    wf = sc.get_gs()
    return wf.dot(sc.exponential(-0.1 * sc.hamiltonian, wf))


def p_copy(b):
    return _spin(b).clone().gs_energy()


def p_vev(b):
    sc = _spin(b)
    return np.array([sc.vev(sc.Sz[0] * sc.Sz[i]) for i in range(N)])


def p_fluctuation(b):
    return _spin(b).gs_energy_fluctuation()


def p_mps_algebra(b):
    sc = _spin(b)
    wf = sc.get_gs()
    A = sc.Sx[0] * sc.Sx[2]
    w2 = sc.applyoperator(A, wf)
    s = sc.summps(wf, w2)
    return np.array([sc.overlap(wf, w2), sc.aMb(wf, A, wf),
                     sc.overlap(s, s)])


def p_mps_sum(b):
    sc = _spin(b)
    gs = sc.get_gs()
    A = sc.Sx[0] * sc.Sx[2]
    x = sc.mps_sum([gs, sc.applyoperator(A, gs)], [1., 0.5j])
    y = x.contract()
    return np.array([x.norm2(), x.expectation(sc.hamiltonian),
                     x.overlap(gs), x.matrix_element(sc.Sz[1], gs),
                     sc.overlap(y, gs)])


def _mpo_operator(sc):
    return sc.Sz[0] * sc.Sz[1] + 0.5 * sc.Sx[2]


def p_mpo_algebra(b):
    sc = _spin(b)
    wf = sc.get_gs()
    M = sc.toMPO(_mpo_operator(sc))
    return np.array([(M * M).trace(), wf.dot(M * wf),
                     wf.dot((M * M) * wf)])


def r_mpo_algebra():
    sc = _spin(ED)
    A = _mpo_operator(sc)
    # tr(A^2) = 2^N (1/16 + 1/16), the cross term is traceless
    return np.array([2 ** N / 8., sc.vev(A), sc.vev(A * A)])


def p_correlation_matrix(b):
    return np.array(_fermion(b).get_correlation_matrix())


def p_two_particle_dm(b):
    return np.array(_fermion(b, n=5).get_two_particle_density_matrix())


def p_many_body_dos(b):
    """The band edges and the zeroth moment, the normalization of rho,
    which every random state gives exactly; the stochastic curve itself is
    checked against ED in tests/test_many_body_dos.py."""
    sc = _spin(b)
    es, rho, rep = sc.get_dos(info=True)
    return np.array([rep["moments"][0], rep["band"][0], rep["band"][1]])


def p_state_on_disk(b):
    sc = _spin(b)
    wf = sc.get_gs()
    sc.save_state(wf, "probe_state")
    return sc.overlap(wf, sc.load_state("probe_state"))


def p_state_interop(b):
    """The ground state of the backend b used on a chain of another
    backend (v3 for "python" when it is built, "python" otherwise), and
    imported into the sector of its total Sz on a chain of b"""
    sc = _spin(b)
    wf = sc.get_gs()
    other = 3 if (b != 3 and cppext.available(3)) else "python"
    oc = _spin(other)
    sz2 = int(round(2*sum(sc.vev(z).real for z in sc.Sz)))
    sec = _spin(b)
    sec.set_conserved_sector(Sz=sz2)
    return np.array([oc.vev(oc.hamiltonian, wf=wf),
                     abs(oc.get_gs().dot(wf)),
                     sec.vev(sec.hamiltonian, wf=wf)])


def r_state_interop():
    e = _spin(ED).gs_energy()
    return np.array([e, 1.0, e])


def p_bond_entropy(b):
    sc = _spin(b)
    wf = sc.get_gs()
    rho = np.array(sc.get_rdm(i=0))
    return np.array([sc.get_bond_entropy(wf, 0, 1), rho[0, 0].real,
                     rho[1, 1].real])


def r_bond_entropy():
    # the bond between site 0 and the rest cuts off one spin, so its
    # entropy is that of the density matrix of site 0, which three
    # expectation values give
    sc = _spin(ED)
    x, y, z = (sc.vev(o[0]).real for o in (sc.Sx, sc.Sy, sc.Sz))
    r = np.sqrt(x * x + y * y + z * z)
    p = np.array([0.5 + r, 0.5 - r])
    s = -np.sum(p * np.log(p))
    return np.array([s, 0.5 + z, 0.5 - z])


def p_elementwise(b):
    sc = _spin(b)
    return sc.get_participation_entropy(sc.get_gs())


def _evolution(b, method=None):
    sc = _spin(b)
    if method is not None and b != ED:
        sc.tevol_method = method
    wf = sc.applyoperator(sc.Sx[1], sc.get_gs())
    out = timedependent.evolve_and_measure(
        sc, mode="ED" if b == ED else "DMRG", operator=sc.Sz[0], nt=20,
        dt=0.05, wf=wf)
    return np.array(out[1])[[1, 5, 10, 19]]


def p_tdvp(b):
    return _evolution(b, "TDVP")


def p_biorthogonal(b):
    """<L(t)|Sz_0|R(t)>/<L|R> after a quench to the non-Hermitian chain."""
    sc = _spin(b)
    wf = sc.applyoperator(sc.Sx[1], sc.get_gs())
    sc.set_hamiltonian(sc.hamiltonian + 0.3j * sc.Sz[0] + 0.2 * sc.Sx[2])
    out = sc.evolve_and_measure_biorthogonal(sc.Sz[0], wf, nt=20, dt=0.05)
    return np.array(out[1])[[1, 5, 10, 19]]


def p_tdvp_gse(b):
    return _evolution(b, "TDVP_GSE")


def p_tdvp_cbe(b):
    return _evolution(b, "TDVP_CBE")


def p_tebd(b):
    return _evolution(b, "TEBD")


def p_mpo_taylor(b):
    return _evolution(b, "MPO")


def _correlator(b, submode, chain=_spin, nes=11, keywords=None, **settings):
    """<Sz_0 Sz_0> at nes energies; settings are attributes of the chain
    on the MPS backends, keywords go to the call on every backend."""
    sc = chain(b)
    if b != ED:
        for name, value in settings.items():
            setattr(sc, name, value)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        warnings.simplefilter("always", cap.ExperimentalWarning)
        out = sc.get_dynamical_correlator(
            name=(sc.Sz[0], sc.Sz[0]), submode=submode,
            es=np.linspace(0., 3., nes), delta=0.2, **(keywords or {}))
    return np.array(out[1])


def _dc(submode, **settings):
    return lambda b: _correlator(b, submode, **settings)


def r_lorentzian():
    """The spectrum at a Lorentzian broadening, exact on ED."""
    return _correlator(ED, "CVM")


@functools.lru_cache(maxsize=None)
def _tdz(b):
    """The TDZ spectrum, computed once per backend: evolution.complex_time
    and dynamical.tdz are the same probe."""
    return _correlator(b, "TDZ")


def p_kpm_non_hermitian(b):
    # E_max bounds the spectral radius, which this route asks for; n=50
    # moments reach the ED reference too, so both sides run the same
    # recursion
    return _correlator(b, "KPM", chain=_non_hermitian_spin, nes=6,
                       keywords=dict(E_max=6., n=50))


def p_nh_dmrg(b):
    sc = _non_hermitian_spin(b)
    if b == ED:
        return sc.gs_energy()
    return sc.nhdmrg()[0]


def p_nh_levels(b):
    sc = _non_hermitian_spin(b)
    if b == ED:
        return sc.gs_energy()
    return sc.get_nh_levels()[0][0]


def p_nh_filter(b):
    sc = _non_hermitian_spin(b)
    if b == ED:
        return sc.gs_energy()
    sc.nh_gs_method = "filter"
    return sc.gs_energy()


def _metric(sc):
    return 1. + 0.4 * sc.Sz[0]


def p_generalized(b):
    sc = _spin(b)
    return sc.gs_energy_generalized(_metric(sc))


def r_generalized():
    # the lowest lambda of H x = lambda A x, from the dense matrices
    sc = _spin(ED)
    ed = sc.get_ED_obj()
    H = ed.get_operator(sc.hamiltonian).todense()
    A = ed.get_operator(_metric(sc)).todense()
    return sla.eigh(H, A, eigvals_only=True)[0]


def p_imaginary_time(b):
    sc = _spin(b)
    wf = sc.applyoperator(sc.Sx[1], sc.get_gs())
    # the error of the implicit steps falls as 1/nsteps^2
    w = sc.evolve_imaginary_time(wf, 0.5, nsteps=16)
    return sc.aMb(w, sc.hamiltonian, w) / sc.overlap(w, w)


def p_spinful_native(b):
    n = 4
    fc = _on(fermionchain.Spinful_Fermionic_Chain_Native(n), b)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 2. * fc.Nup[i] * fc.Ndn[i] - 0.9 * (fc.Nup[i] + fc.Ndn[i])
        h = h + 0.1 * i * fc.Nup[i]
    fc.set_hamiltonian(h)
    return fc.gs_energy()


def p_four_point_full(b):
    """ctmode="full" on native spinful sites, where "python" once had no
    route; ED has only "explicit"."""
    n = 3
    fc = _on(fermionchain.Spinful_Fermionic_Chain_Native(n), b)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 1.5 * fc.Nup[i] * fc.Ndn[i] - 0.6 * (fc.Nup[i] + fc.Ndn[i])
        h = h + 0.1 * i * fc.Nup[i]
    fc.set_hamiltonian(h)
    return fc.get_gs().get_four_correlation_tensor(
        ctmode="explicit" if b == ED else "full")


def p_higher_sites(b):
    n = 5  # a spin-1 chain
    sc = _on(spinchain.Spin_Chain([3] * n), b)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
        h = h + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h + 0.2 * sc.Sz[0])
    n = 4  # a Bose-Hubbard chain
    bc = _on(bosonchain.Bosonic_Chain(n), b)
    h = 0
    for i in range(n - 1):
        h = h + bc.Adag[i] * bc.A[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 0.5 * bc.N[i] * bc.N[i] - 1.2 * bc.N[i]
    bc.set_hamiltonian(h)
    return np.array([sc.gs_energy(), bc.gs_energy()])


def p_mixed_chain(b):
    # a spin, a fermion location, a spin, a fermion location
    mc = _on(mixedchain.Mixed_Spin_Fermion_Chain(["1/2", "F", "1/2", "F"]),
             b)
    hop = mc.Cdagup[1] * mc.Cup[3] + mc.Cdagdn[1] * mc.Cdn[3]
    h = hop + hop.get_dagger()
    for i in (0, 2):
        h = h + 0.8 * (mc.Sx[i] * mc.Sx[i + 1] + mc.Sy[i] * mc.Sy[i + 1]
                       + mc.Sz[i] * mc.Sz[i + 1])
    h = h + 0.3 * mc.Sz[0] - 0.4 * mc.Nup[1] + 0.2 * mc.Ndn[3]
    mc.set_hamiltonian(h)
    return mc.gs_energy()


def p_parity_odd(b):
    fc = _fermion(b)
    w = fc.applyoperator(fc.Cdag[2], fc.get_gs())
    return fc.overlap(w, w)


def _cluster_head_probe():
    """The cluster head of the NRG on the dimer of
    tests/test_impurity_cluster_nrg.py on 3 Wilson sites, with an exact
    head (maxm 64): the tail from the whole block (the hand-over basis
    spanning the block) and TASK on the head, each as the resolvent of
    the tip at eight complex frequencies."""
    from test_impurity_cluster_nrg import CLUSTERS, resolvent
    from test_nrgclustermps import TD, exact_route, hcluster, whole_block, wilson
    return CLUSTERS["dimer"], resolvent, TD, exact_route, hcluster, \
        whole_block, wilson


def p_nrg_cluster_mps(b):
    from dmrgpy import nrgclustermps
    model, resolvent, TD, _, hcluster, whole_block, wilson = \
        _cluster_head_probe()
    eps, t = wilson(3)
    fc = nrgclustermps.cluster_head_chain(hcluster(model), [1.0, 0.0], TD,
                                          eps, t, mu=0.12,
                                          itensor_version=b, maxm=64)
    c, _ = nrgclustermps.sector_state(fc, 5)
    r = nrgclustermps.tail_poles(c, 0, {"o0": 0}, keep=None, basis="plain",
                                 export=whole_block(c, 0), states=None,
                                 bins_per_decade=None)
    p = nrgclustermps.tip_task_poles(c, 0, nkry=60)
    return np.concatenate([resolvent(*r.by_operator["o0_up"]),
                           resolvent(p["omega"], p["weight"])])


def r_nrg_cluster_mps():
    """The exact-shell route of the same chain, twice: the tail and TASK
    both give the exact poles on this exact head."""
    model, resolvent, TD, exact_route, _, _, wilson = _cluster_head_probe()
    eps, t = wilson(3)
    rr = exact_route(model, [1.0, 0.0], {"o0": 0}, eps, t, 0.12, 0.0,
                     bins_per_decade=None)
    x = resolvent(*rr.by_operator["o0_up"])
    return np.concatenate([x, x])


def p_nrg_pairing(b):
    """The STM spectrum of a Kondo spin on a superconductor by Route A of
    the exact NRG, through get_stm_spectrum. Its cells are "na" (pure
    NumPy, no MPS backend), so only its mark is checked here; its gate is
    the dense ED of tests/test_nrg_pairing*.py."""
    from dmrgpy import ysr
    fc = ysr.kondo_chain(3, J=0.3, Delta=0.05, Lambda=4.0,
                         itensor_version=b)
    return ysr.get_stm_spectrum(fc, np.array([0.0, 0.2]), submode="NRG",
                                nz=1, keep=60)[1]


def p_nrg_junction(b):
    """The Josephson current of a level between two superconducting leads
    by the exact NRG, nrgpairing.josephson_current. Its cells are "na"
    (pure NumPy, no MPS backend), so only its mark is checked here; its
    gate is the dense ED and the BdG of tests/test_nrg_junction.py."""
    from dmrgpy import nrgpairing, nrgspectral
    a, z = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0])
    cu, cd = np.kron(a, np.eye(2)), np.kron(z, a)
    H = 0.5*(cu.T @ cu) @ (cd.T @ cd) - 0.25*(cu.T @ cu + cd.T @ cd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0, v2=0,
                                                 tips={"d": 0})
    st = nrgspectral.fermion_impurity_shell(E, F, ops, parity=True)
    return nrgpairing.josephson_current(st, (0.1, 0.1), (0.02, 0.02),
                                        [1.0], nz=1, keep=60,
                                        keep_check=False)[1]


def p_nrg_spin(b):
    """The spectral function of a Kondo spin by the exact NRG,
    nrgspectral.spin_spectrum. Its cells are "na" (pure NumPy, no MPS
    backend), so only its mark is checked here; its gate is the dense ED
    of tests/test_nrg_spin_spectrum.py."""
    from dmrgpy import nrgspectral
    return nrgspectral.spin_spectrum(np.array([0.01, 0.1]), ns=1, n=6, nz=1,
                                     keep=60)[1]["zz"]


def p_nrg_charge(b):
    """The spectral function of the charge pseudospin of an attractive
    Anderson level by the exact NRG, nrgspectral.impurity_charge_spectrum.
    Its cells are "na" (pure NumPy, no MPS backend), so only its mark is
    checked here; its gate is in tests/test_nrg_charge_spectrum.py."""
    from dmrgpy import nrgspectral
    a, ad = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0])
    cu, cd = np.kron(a, np.eye(2)), np.kron(ad, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    E, F, ops = nrgspectral.dense_cluster_blocks(
        0.1*(nu + nd) - 0.2*nu @ nd, [cu], [cd], v=0, charges={"d": 0})
    st = nrgspectral.fermion_impurity_shell(E, F, charges=ops)
    return nrgspectral.impurity_charge_spectrum(
        np.array([0.01, 0.1]), st, 0.05, 0.0, n=6, nz=1, keep=60)[1]["d"]["zz"]


def p_nrg_orbital(b):
    """The spectral function of the orbital pseudospin of a Hubbard dimer
    by the exact NRG, nrgspectral.impurity_orbital_spectrum. Its cells
    are "na" (pure NumPy, no MPS backend), so only its mark is checked
    here; its gate is in tests/test_nrg_orbital_spectrum.py."""
    from dmrgpy import nrgspectral
    a, z = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0])
    one = np.eye(2)
    c = [np.kron(np.kron(np.kron(m0, m1), m2), m3) for m0, m1, m2, m3 in
         ((a, one, one, one), (z, a, one, one), (z, z, a, one),
          (z, z, z, a))]
    cu, cd = [c[0], c[2]], [c[1], c[3]]
    h = cu[0].T @ cu[1] + cd[0].T @ cd[1]
    n = [u.T @ u + d.T @ d for u, d in zip(cu, cd)]
    H = 0.3*(h + h.T) + sum((u.T @ u) @ (d.T @ d) for u, d in zip(cu, cd)) \
        - 0.5*(n[0] + n[1])
    E, F, ops = nrgspectral.dense_cluster_blocks(H, cu, cd, v=0,
                                                 orbitals={"t": (0, 1)})
    st = nrgspectral.fermion_impurity_shell(E, F, orbitals=ops)
    return nrgspectral.impurity_orbital_spectrum(
        np.array([0.01, 0.1]), st, 0.05, 0.0, n=6, nz=1, keep=60)[1]["t"]["zz"]


class Probe:
    """A probe, its reference (ED by default) and its tolerance."""

    def __init__(self, run, reference=None, tol=1e-6):
        self.run = run
        self.reference = reference or (lambda: run(ED))
        self.tol = tol


def p_infinite_entanglement(backend):
    """The AKLT chain: weights, entropy, correlation length, moment."""
    ic = infinitechain.Infinite_Spin_Chain(["1"], itensor_version=backend)
    bond = [(ic.get_operator(a, 0), ic.get_operator(a, 0, group=1))
            for a in ("Sx", "Sy", "Sz")]
    h = sum((a * b for a, b in bond), 0)
    for a, b in bond:
        for a2, b2 in bond:
            h = h + (a * a2) * (b * b2) / 3.0
    ic.set_hamiltonian(h)
    ic.maxm = 2
    return np.concatenate([
        ic.get_entanglement_spectrum(),
        [ic.get_bond_entropy(), ic.get_correlation_length()],
        ic.get_magnetization()[:, 0]])


def r_infinite_entanglement():
    return np.array([0.5, 0.5, np.log(2), 1 / np.log(3), 0, 0, 0])


def _infinite_ising(backend, g):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=backend)
    ic.maxm = 30

    def h(g):
        return -4 * ic.SxC[0] * ic.SxR[0] - 2 * g * ic.SzC[0]
    ic.set_hamiltonian(h(g))
    return ic, h


def _ising_modes(g):
    k = np.pi * (np.arange(1000) + 0.5) / 1000
    return (2 * np.sqrt(1 + g * g - 2 * g * np.cos(k)),
            np.arctan2(np.sin(k), g - np.cos(k)))


def p_infinite_thermal(backend):
    """Energy and transverse magnetization of the Ising chain at T = 0.5."""
    ic, _ = _infinite_ising(backend, 1.5)
    return [ic.vev(ic.hamiltonian, T=0.5), 2 * ic.vev("Sz", 0, T=0.5)]


def r_infinite_thermal():
    e, a = _ising_modes(1.5)
    return [-np.mean(e * np.tanh(e)) / 2, np.mean(np.cos(a) * np.tanh(e))]


def _infinite_diatomic(backend, maxm):
    """Spinless fermions with hopping -1 and levels +1 and -1 in turn"""
    ic = infinitechain.Infinite_Many_Body_Chain([0, 0],
                                                itensor_version=backend)
    ic.maxm = maxm
    h = ic.get_operator("N", 0) - ic.get_operator("N", 1)
    for a, b in (((0, 0), (1, 0)), ((1, 0), (0, 1))):
        hop = (ic.get_operator("Cdag", a[0], group=a[1])
               * ic.get_operator("C", b[0], group=b[1]))
        h = h - hop - hop.get_dagger()
    ic.set_hamiltonian(h)
    return ic


_QS = np.array([0.3, 1.2, 2.6])


def p_infinite_structure_factor(backend):
    """The occupation of a momentum and of a site."""
    ic = _infinite_diatomic(backend, 12)
    return np.append(ic.get_structure_factor("C", _QS),
                     ic.get_rdm(0, 1)[1, 1])


def r_infinite_structure_factor():
    k = 2 * np.pi * (np.arange(1000) + 0.5) / 1000
    e = np.sqrt(1 + 4 * np.cos(np.append(_QS, k))**2)
    return np.append((1 + 2 * np.cos(_QS) / e[:3]) / 2,
                     np.mean(1 - 1 / e[3:]) / 2)


def p_infinite_pair_entropy(backend):
    """The string order of the AKLT chain, and the mutual information of two
    neighbors, which have the total spin 0 or 1 and never 2."""
    ic = infinitechain.Infinite_Spin_Chain(["1"], itensor_version=backend)
    ic.maxm = 2
    bond = sum(a[0] * b[0] for a, b in ((ic.SxC, ic.SxR), (ic.SyC, ic.SyR),
                                        (ic.SzC, ic.SzR)))
    ic.set_hamiltonian(bond + (1 / 3.) * bond * bond)
    return [ic.get_string_correlator("Sz", 0, "Sz", 6).real,
            ic.get_mutual_information(0, 1)]


def r_infinite_pair_entropy():
    # the weights are 1/3 and 2/3
    return [-4 / 9., 2 * np.log(3) - np.log(3) / 3
            - 2 / 3. * np.log(9 / 2.)]


def p_infinite_spectral_function(backend):
    """A(k,w) of the two bands with a wide line."""
    ic = _infinite_diatomic(backend, 12)
    return ic.get_spectral_function(ks=_QS, es=[-1.5, 0.5, 2.0], delta=4.0)[2]


def r_infinite_spectral_function():
    e = np.sqrt(1 + 4 * np.cos(_QS)**2)
    weight = (1 + 2 * np.cos(_QS) / e) / 2           # of the lower band
    line = [[4 / np.pi / ((w - x)**2 + 16) for w in (-1.5, 0.5, 2.0)]
            for x in np.append(-e, e)]
    return weight[:, None] * line[:3] + (1 - weight)[:, None] * line[3:]


def p_infinite_filling(backend):
    """The chemical potential for 0.3 particles per site at T = 1."""
    ic = _infinite_diatomic(backend, 20)
    return [ic.set_filling(0.3, T=1.0, tol=1e-5)]


def r_infinite_filling():
    from scipy.optimize import brentq
    k = 2 * np.pi * (np.arange(1000) + 0.5) / 1000
    e = np.sqrt(1 + 4 * np.cos(k)**2)
    e = np.concatenate([e, -e])
    return [brentq(lambda mu: np.mean(1 / (1 + np.exp(e - mu))) - 0.3, -5, 5)]


def p_infinite_non_hermitian(backend):
    """The energy of the Ising chain in a complex field."""
    ic, _ = _infinite_ising(backend, 1.6 + 0.7j)
    ic.maxm = 12
    return [ic.gs_energy()]


def r_infinite_non_hermitian():
    g, k = 1.6 + 0.7j, np.pi * (np.arange(1000) + 0.5) / 1000
    return [-np.mean(np.sqrt(1 + g * g - 2 * g * np.cos(k)))]


def p_infinite_cat_state(backend):
    """The order of sqrt(1/4)|up> + sqrt(3/4)|down>, over that of |up>."""
    states = []
    for field in (0.02, -0.02):
        ic, h = _infinite_ising(backend, 0.5)
        ic.maxm = 6
        ic.set_hamiltonian(h(0.5) - field * ic.SxC[0])
        states.append(ic)
    cat = states[0].summps(states[1], weights=(1, 3))
    return [cat.vev("Sx", 0) / states[0].vev("Sx", 0)]


def r_infinite_cat_state():
    return [-0.5]


def p_infinite_quench(backend):
    """The magnetization after a quench of the field from 2.5 to 0.5."""
    ic, h = _infinite_ising(backend, 2.5)
    return ic.evolve_and_measure(2 * ic.SzC[0], h=h(0.5), nt=4, dt=0.3)[1]


def r_infinite_quench():
    a, (e, b) = _ising_modes(2.5)[1], _ising_modes(0.5)
    phase = np.cos(2 * np.outer(0.3 * np.arange(4), e))
    return np.mean(np.cos(a - b) * np.cos(b)
                   - np.sin(a - b) * np.sin(b) * phase, axis=1)


def p_lindblad_evolution(backend):
    """A spin chain pumped at one end, from its ground state."""
    from dmrgpy.lindblad import Lindblad_Chain
    sc = _spin(backend, n=4)
    lc = Lindblad_Chain(sc, [0.7 * (sc.Sx[0] + 1j * sc.Sy[0]),
                             0.4 * sc.Sz[2]])
    return lc.evolve_and_measure([sc.Sz[0], sc.Sz[3]], nt=4, dt=0.5,
                                 mode="ED" if backend == ED else "DMRG")[1]


def p_lindblad_correlator(backend):
    """<S-(t) S+(0)> in the spin chain of p_lindblad_evolution."""
    from dmrgpy.lindblad import Lindblad_Chain
    sc = _spin(backend, n=4)
    Sp = sc.Sx[0] + 1j * sc.Sy[0]
    lc = Lindblad_Chain(sc, [0.7 * Sp, 0.4 * sc.Sz[2]])
    return lc.two_time_correlator((Sp.get_dagger(), Sp), nt=4, dt=0.5,
                                  wf=sc.get_gs(mode="ED" if backend == ED
                                               else "DMRG"),
                                  mode="ED" if backend == ED else "DMRG")[1]


PROBES = {
    "infinite.thermal": Probe(p_infinite_thermal, r_infinite_thermal,
                              tol=1e-5),
    "infinite.structure_factor": Probe(p_infinite_structure_factor,
                                       r_infinite_structure_factor, tol=1e-4),
    "infinite.pair_entropy": Probe(p_infinite_pair_entropy,
                                   r_infinite_pair_entropy, tol=1e-6),
    "infinite.spectral_function": Probe(p_infinite_spectral_function,
                                        r_infinite_spectral_function,
                                        tol=2e-3),
    "infinite.cat_state": Probe(p_infinite_cat_state, r_infinite_cat_state,
                                tol=1e-6),
    "infinite.filling": Probe(p_infinite_filling, r_infinite_filling,
                              tol=1e-3),
    "infinite.non_hermitian": Probe(p_infinite_non_hermitian,
                                    r_infinite_non_hermitian, tol=1e-6),
    "evolution.infinite": Probe(p_infinite_quench, r_infinite_quench,
                                tol=1e-5),
    "evolution.lindblad": Probe(p_lindblad_evolution, tol=1e-4),
    "evolution.lindblad_correlator": Probe(p_lindblad_correlator, tol=1e-4),
    "infinite.entanglement": Probe(p_infinite_entanglement,
                                   r_infinite_entanglement, tol=1e-5),
    "gs.energy": Probe(p_gs_energy),
    "gs.cbe": Probe(p_gs_cbe),
    "excited.penalty": Probe(p_excited, tol=1e-5),
    "sector": Probe(p_sector),
    "sector.modular": Probe(p_sector_modular),
    "gap.charge": Probe(p_charge_gap),
    "gs.bond_ramp": Probe(p_bond_ramp),
    "algebra.applyinverse": Probe(p_applyinverse, tol=1e-5),
    "algebra.exponential": Probe(p_exponential, tol=1e-5),
    "chain.copy": Probe(p_copy),
    "vev": Probe(p_vev),
    "thermal.dynamical": Probe(p_thermal_dynamical, tol=1e-4),
    "thermal.vev": Probe(p_thermal_vev, tol=1e-5),
    "gs.fluctuation": Probe(p_fluctuation, tol=1e-5),
    "algebra.mps": Probe(p_mps_algebra),
    "algebra.mps_sum": Probe(p_mps_sum),
    "algebra.mpo": Probe(p_mpo_algebra, r_mpo_algebra),
    "correlator.matrix": Probe(p_correlation_matrix),
    "correlator.two_particle_dm": Probe(p_two_particle_dm, tol=1e-5),
    "spectrum.many_body_dos": Probe(p_many_body_dos, tol=1e-6),
    "state.disk": Probe(p_state_on_disk),
    "state.interop": Probe(p_state_interop, r_state_interop),
    "entropy.bond": Probe(p_bond_entropy, r_bond_entropy),
    "algebra.elementwise": Probe(p_elementwise),
    "evolution.tdvp": Probe(p_tdvp, tol=1e-5),
    "evolution.biorthogonal": Probe(p_biorthogonal, tol=1e-5),
    "evolution.tdvp_gse": Probe(p_tdvp_gse, tol=1e-5),
    "evolution.tdvp_cbe": Probe(p_tdvp_cbe, tol=1e-5),
    "evolution.tebd": Probe(p_tebd, tol=1e-5),
    # second-order Taylor steps: the error of the method at dt=0.05
    "evolution.mpo_taylor": Probe(p_mpo_taylor, tol=2e-4),
    "evolution.complex_time": Probe(_tdz, r_lorentzian, tol=2e-3),
    "dynamical.kpm": Probe(_dc("KPM"), tol=1e-3),
    "dynamical.kpm_energy_truncate": Probe(
        _dc("KPM", kpm_energy_truncate=True), lambda: _correlator(ED, "KPM"),
        tol=2e-3),
    "dynamical.kpm_non_hermitian": Probe(p_kpm_non_hermitian, tol=2e-5),
    "dynamical.cvm": Probe(_dc("CVM"), tol=1e-5),
    "dynamical.cvm_variational": Probe(
        _dc("CVM", cvm_solver="variational"), r_lorentzian, tol=1e-4),
    "dynamical.cvm_explicit": Probe(_dc("CVM_explicit"), r_lorentzian,
                                    tol=1e-5),
    "dynamical.tdz": Probe(_tdz, r_lorentzian, tol=2e-3),
    "dynamical.td": Probe(_dc("TD"), tol=1e-4),
    # on 4 sites: about 10 s per energy on "python" at 6 sites
    "dynamical.rootn": Probe(_dc("ROOTN", nes=3, chain=lambda b: _spin(b, n=4)),
                             tol=1e-5),
    "dynamical.sector": Probe(_dc("SECTOR"), r_lorentzian, tol=1e-5),
    "dynamical.task": Probe(_dc("TASK"), r_lorentzian, tol=1e-5),
    "dynamical.ex": Probe(_dc("EX"), tol=1e-5),
    "nh.dmrg": Probe(p_nh_dmrg, tol=1e-5),
    "nh.levels": Probe(p_nh_levels, tol=1e-5),
    "nh.filter": Probe(p_nh_filter, tol=1e-5),
    "generalized.hermitian": Probe(p_generalized, r_generalized, tol=1e-5),
    "imaginary_time.implicit": Probe(p_imaginary_time, tol=1e-4),
    "sites.spinful_native": Probe(p_spinful_native),
    "sites.higher": Probe(p_higher_sites),
    "sites.mixed": Probe(p_mixed_chain),
    "sites.parity_odd": Probe(p_parity_odd),
    "correlator.four_point.full": Probe(p_four_point_full, tol=1e-5),
    # the exact route of the same chain; measured 5e-11 (TASK, v3) and
    # 1.7e-11 (whole block) in tests/test_nrgclustermps.py
    "stm.nrg_cluster_mps": Probe(p_nrg_cluster_mps, r_nrg_cluster_mps,
                                 tol=1e-8),
    "stm.nrg_pairing": Probe(p_nrg_pairing),
    "stm.nrg_spin": Probe(p_nrg_spin),
    "stm.nrg_charge": Probe(p_nrg_charge),
    "stm.nrg_orbital": Probe(p_nrg_orbital),
    "stm.nrg_junction": Probe(p_nrg_junction),
}

# Rows with no probe yet, each with the reason. Their cells are not
# checked here. The set can only shrink: a new row gets a probe.
NO_PROBE = {
    "excited.non_hermitian": "to write",
    "krylov.spectrum": "random starts: the unconverged levels differ "
                       "between backends",
    "generalized.non_hermitian": "to write",
    "gs.keywords": "four keywords, one probe each: to write",
    "gaussian.state": "to write, against the exact Slater determinant",
    "gaussian.basis": "to write",
    "infinite.idmrg": "infinite chain: to write, against exact energies",
    "infinite.vev": "infinite chain: to write",
    "infinite.excitations": "infinite chain: to write",
    "infinite.spectral_weights": "infinite chain: to write",
    "infinite.local_gap": "infinite chain: to write",
    "infinite.dynamical_correlator": "infinite chain: to write",
    "infinite.window_dynamics": "infinite chain: to write",
    "infinite.imps_sum": "infinite chain: to write",
    "infinite.apply_mpo": "infinite chain: to write",
    "correlator.two_point": "get_correlator is deprecated for vev, "
                            "which has its probe",
    "correlator.four_point.explicit": "to write",
    "correlator.four_point.sweep": "to write",
    "topology": "to write",
    "dynamical.maxent": "its kernel is not a Lorentzian, and ED has no "
                        "route for it",
    "kondo.third_order": "to write, against mode=\"ED\"",
    "stm.nrg": "to write",
    "stm.nrg_cluster": "pure NumPy, no MPS backend: checked against dense ED "
                       "in tests/test_impurity_cluster_nrg.py",
    "esr.spectrum": "to write, against mode=\"ED\"",
    "thermal.purification": "to write, against the ED Boltzmann sum",
    "thermal.ed_sum": "ED only",
    "thermal.metts_vev": "a stochastic average",
    "thermal.metts_dynamical": "a stochastic average",
}
MAX_NO_PROBE = 28

# Cells whose probe disagrees with the table, as (key, backend): reason.
# Each is a strict xfail: it must be settled in the code or by the
# author, and it is never settled by an edit of the table alone.
KNOWN_DISAGREEMENTS = {
    ("dynamical.kpm_energy_truncate", 3):
        "2.8e-2 off ED (12% of the peak) at the default kpm_scale; v3 and "
        "\"python\" agree with each other. The open "
        "docs/known_issue_kpm_energy_truncation_window.md",
    ("dynamical.kpm_energy_truncate", "python"):
        "2.8e-2 off ED (12% of the peak) at the default kpm_scale; v3 and "
        "\"python\" agree with each other. The open "
        "docs/known_issue_kpm_energy_truncation_window.md",
    ("dynamical.kpm_energy_truncate", "julia_live"):
        "the copy on \"python\", see there",
}
# ("correlator.four_point.full", "julia_live") was here with 2.5e-3 on
# entries that are zero in ED: the ground state itself had not converged,
# with 3 Krylov vectors per pair of sites. With the 5 of 2026-12-26 12 runs
# of 12 are below 2e-9.

# Cells whose probe fails in a small fraction of the runs, as
# (key, backend): reason with the measured rate. Random starts stay
# random, so such a cell is an xfail that is not strict. It is a defect
# to fix, and the entry goes when it is fixed.
#
# ("dynamical.cvm_explicit", 3) was here with 3 failures in 59 runs of
# 2026-12-01, when the cell went through BiCGSTAB. Since 2026-12-02 it
# is the direct solve of the resolvent, and on 2026-12-10 it passed 2000
# runs in one process on the workstation, 1000 on Triton and 60 separate
# pytest processes on Triton, always 1e-9 off ED; 60 more processes are
# in docs/direct_correction_vector/probe_v3_repeat.log.
#
# ("dynamical.cvm", "julia_live") was here with a random overall sign in 3
# runs of 6, and ("dynamical.sector", "julia_live") with 1.3e-4 in 1 of 4.
# On 2026-12-26 the first takes the direct solve of the resolvent, 13 runs
# below 3e-9, and the second has the converged excited states, 6 runs at
# 2e-12.
KNOWN_UNSTABLE = {}

# julia_live starts every DMRG solve from a random MPS, so its results
# carry solver noise run to run (CLAUDE.md, the session rules). Its cells
# are compared at this many times the tolerance of the probe.
JULIA_TOLERANCE_FACTOR = 10


def test_every_row_has_a_probe_or_a_reason():
    both = sorted(set(PROBES) & set(NO_PROBE))
    assert not both, both
    neither = sorted(set(cap.CAPABILITIES) - set(PROBES) - set(NO_PROBE))
    assert not neither, "rows with no probe and no reason: %s" % (neither,)
    stale = sorted((set(PROBES) | set(NO_PROBE)) - set(cap.CAPABILITIES))
    assert not stale, "probes of rows that are not in the table: %s" % (
        stale,)
    assert len(NO_PROBE) <= MAX_NO_PROBE


def _experimental_rows():
    return [c.key for c in cap.CAPABILITIES.values() if c.experimental]


@pytest.mark.parametrize("key", [k for k in _experimental_rows()
                                 if k in PROBES])
def test_the_probe_of_an_experimental_row_warns(key, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    if PROBES[key].run is _tdz:
        _tdz.cache_clear()  # a cached result would call nothing, and not warn
    cap.reset_experimental_warnings()
    with pytest.warns(cap.ExperimentalWarning, match=key):
        PROBES[key].run("python")
    cap.reset_experimental_warnings()


def test_the_nrg_route_warns_at_the_caller():
    """stm.nrg has no probe yet, so its mark is checked by one call."""
    if not cap.CAPABILITIES["stm.nrg"].experimental:
        pytest.skip("stm.nrg is stable")
    from dmrgpy import ysr
    fc = ysr.kondo_chain(12, J=0.4 * ysr.lambda_factor(4.0), Lambda=4.0,
                         itensor_version="python")
    cap.reset_experimental_warnings()
    with pytest.warns(cap.ExperimentalWarning, match="stm.nrg") as record:
        ysr.get_stm_spectrum(fc, np.array([0.0]), submode="NRG",
                             head="exact", nz=1)
    assert [w.filename for w in record
            if issubclass(w.category, cap.ExperimentalWarning)] == [__file__]
    cap.reset_experimental_warnings()


@functools.lru_cache(maxsize=None)
def _reference(key):
    return np.array(PROBES[key].reference(), dtype=complex)


def _cells():
    v3 = pytest.mark.skipif(not cppext.available(3),
                            reason="the v3 extension is not compiled")
    out = []
    for key in PROBES:
        for backend in (pytest.param(3, id="3", marks=v3), "python",
                        julia_live_param()):
            value = backend.values[0] if hasattr(backend, "values") else (
                backend)
            marks = list(getattr(backend, "marks", ()))
            if (key, value) in KNOWN_DISAGREEMENTS:
                marks.append(pytest.mark.xfail(
                    strict=True, reason=KNOWN_DISAGREEMENTS[(key, value)]))
            if (key, value) in KNOWN_UNSTABLE:
                marks.append(pytest.mark.xfail(
                    strict=False, reason=KNOWN_UNSTABLE[(key, value)]))
            out.append(pytest.param(key, value, marks=marks,
                                    id="%s-%s" % (key, value)))
    return out


@pytest.mark.parametrize("key,backend", _cells())
def test_cell(key, backend, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)  # a probe may write a state to disk
    status = cap.status(key, backend)
    probe = PROBES[key]
    if status in (cap.NA, cap.UNTESTED):
        pytest.skip("status %r: nothing to check" % (status,))
    if status == cap.NO:
        with pytest.raises(cap.REFUSAL):
            probe.run(backend)
        return
    value = np.array(probe.run(backend), dtype=complex)
    reference = _reference(key)
    assert value.shape == reference.shape
    tol = probe.tol
    if backend == "julia_live":
        tol = tol * JULIA_TOLERANCE_FACTOR
    assert np.max(np.abs(value - reference)) < tol, (value, reference)
