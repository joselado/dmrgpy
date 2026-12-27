"""The filling of the d-shell atom in any unit of energy, the correlation
entropy of a part of a superconductor, and three kernels against the dense
result they replace: the steady state of the driven rate equation, H_eff(k)
of the infinite excitation ansatz, and the energy filter of KPM."""
import numpy as np
import pytest

from dmrgpy import atom, entanglement, fermionchain, infinitechain, spinchain
from dmrgpy.esrtk import floquet, lineshape, spectrum
from dmrgpy.pyitensor import dmrg
from dmrgpy.pyitensor import idmrg_excitations as ie
from dmrgpy.pyitensor import kpm_energy_truncation as ket

H = 4.135667696e-6 # eV/GHz
KB = 8.617333262e-5 # eV/K
ORBS = ["dxy", "dyz", "dz2", "dxz", "dx2y2"]


# -- the filling of the atom ---------------------------------------------

@pytest.mark.parametrize("unit", [1., 1000.]) # eV, meV
@pytest.mark.parametrize("Ne,S,L", [(2, 1., 3.), (3, 1.5, 3.)])
def test_the_atom_has_its_electrons_and_the_hund_energy(unit, Ne, S, L):
    """With one level e for every orbital the ground state is the Hund term
    of Ne electrons, e Ne - U S(S+1) - J L(L+1), also for a level so deep
    that the atom without the constraint is full"""
    U, J, e = 4.*unit, 0.5*unit, -3.*unit
    at = atom.generate_atom(orbs=ORBS, tij=e*np.eye(5), U=U, J=J, Ne=Ne)
    exact = e*Ne - U*S*(S + 1.) - J*L*(L + 1.)
    assert at.gs_energy(mode="ED") == pytest.approx(exact, rel=1e-8)
    assert at.vev(sum(at.N), mode="ED").real == pytest.approx(Ne, abs=1e-8)


def test_the_crystal_field_of_the_atom_in_a_small_unit():
    """Three electrons without interaction fill the levels of tij from
    below, two spins each, whatever the size of tij"""
    unit = 1e-7
    A = np.random.default_rng(1).standard_normal((5, 5))
    A = A + A.T
    e = np.linalg.eigvalsh(A)
    at = atom.generate_atom(orbs=ORBS, tij=unit*A, U=0., J=0., Ne=3)
    assert at.gs_energy(mode="ED")/unit == pytest.approx(2*e[0] + e[1],
                                                         abs=1e-6)


# -- the correlation entropy of a block of a superconductor --------------

def _kitaev(n, t, mu, D):
    """(chain, e, v): -t c+_i c_i+1 + D c_i c_i+1 + h.c. - mu n_i on
    "python", and its BdG eigenpairs in the basis (c, c^dag)"""
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    fc.maxm, fc.nsweeps, fc.cutoff = 40, 12, 1e-14
    h = 0
    a, d = -mu*np.eye(n), np.zeros((n, n))
    for i in range(n - 1):
        h = h - t*(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
        h = h + D*(fc.C[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.Cdag[i])
        a[i, i+1] = a[i+1, i] = -t
        d[i+1, i], d[i, i+1] = D, -D
    for i in range(n): h = h - mu*fc.N[i]
    fc.set_hamiltonian(h)
    e, v = np.linalg.eigh(np.block([[a, d], [d.T, -a]]))
    return fc, e, v


def _gaussian_entropy(G):
    x = np.clip(np.linalg.eigvalsh(G), 1e-14, 1.)
    return -np.sum(x*np.log(x))


def test_nambu_entropy_of_a_block_of_a_kitaev_chain():
    """-Tr G ln G of the block of the exact BdG state, which is the
    entanglement entropy of the cut. The daggers may be given or not, and
    the density has one entry per site and the entropy as its sum."""
    n, m = 6, 3
    fc, e, v = _kitaev(n, 1.0, 2.4, 1.0)
    G = (v[:, e < 0] @ v[:, e < 0].conj().T).T
    idx = list(range(m)) + list(range(n, n + m))
    ref = _gaussian_entropy(G[np.ix_(idx, idx)])
    for wf in (fc.get_gs(mode="ED"), fc.get_gs()):
        for ops in (list(fc.C[:m]), list(fc.C[:m]) + list(fc.Cdag[:m])):
            s = fc.get_correlation_entropy(wf=wf, basis="Nambu",
                                           operators=ops)
            assert s == pytest.approx(ref, abs=1e-6)
        dens = entanglement.get_correlation_entropy_density(
            fc, wf=wf, basis="Nambu", operators=list(fc.C[:m]))
        assert len(dens) == m
        assert np.sum(dens) == pytest.approx(ref, abs=1e-6)
        # the whole chain is a pure state
        assert fc.get_correlation_entropy(
            wf=wf, basis="Nambu", operators=list(fc.C)) == pytest.approx(
                0., abs=1e-5)
        whole = entanglement.get_correlation_entropy_density(
            fc, wf=wf, basis="Nambu", operators=list(fc.C))
        assert whole == pytest.approx(np.zeros(n), abs=1e-5)


def test_nambu_entropy_of_a_block_at_finite_temperature():
    n, m, T = 5, 2, 0.7
    fc, e, v = _kitaev(n, 1.0, 1.3, 0.6)
    G = ((v/(np.exp(e/T) + 1.)) @ v.conj().T).T
    idx = list(range(m)) + list(range(n, n + m))
    G = G[np.ix_(idx, idx)]
    ops = list(fc.C[:m])
    assert np.asarray(fc.get_correlation_matrix(
        T=T, basis="Nambu", operators=ops)) == pytest.approx(G, abs=1e-8)
    assert fc.get_correlation_entropy(
        T=T, basis="Nambu", operators=ops) == pytest.approx(
            _gaussian_entropy(G), abs=1e-7)


# -- the steady state of the driven rate equation ------------------------

def _spins():
    n = 5
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 2.*sc.Sz[0] + 0.5*sc.Sx[0]
    for i in range(n - 1):
        h = h + (15. + 1.3*i)*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                               + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        h = h + (20. + 0.37*i)*sc.Sz[i]
    sc.set_hamiltonian(H*h)
    return sc


def _electrons():
    """Every charge sector is a block of the relaxation"""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = fc.Cdagup[0]*fc.Cup[1] + fc.Cdagdn[0]*fc.Cdn[1]
    h = 20.*(h + h.get_dagger())
    for i in range(2):
        h = h + 60.*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
        h = h + 7.*(fc.Nup[i] + fc.Ndn[i]) + (20. + i)*fc.Sz[i]
    fc.set_hamiltonian(H*(h + 2.*fc.Sz[0] + 0.5*fc.Sx[0]))
    return fc


def _dense_signal(lines, f, vrf, phase):
    """(dc, homodyne) of the null vector of the dense R + W(w), the weight
    of every block that of p0"""
    n = len(lines.p0)
    dc, hom = [], []
    for w in 2.*np.pi*f:
        wp = lines.driven_rates(w)
        W = np.zeros((n, n))
        for q in range(lines.npairs):
            a = np.zeros(n)
            a[lines.u[q]], a[lines.l[q]] = 1., -1.
            W -= wp[q]*np.outer(a, a)
        B = np.array([lines.labels == b for b in np.unique(lines.labels)],
                     float)
        p = np.linalg.lstsq(np.vstack([lines.R + W, B]),
                            np.concatenate([np.zeros(n), B @ lines.p0]),
                            rcond=None)[0]
        dc.append(np.sum((p - lines.p0)*lines.Ddiag))
        det = w - lines.w_p
        rho = -0.5*lines.Omega*lines.Vul*(p[lines.u] - p[lines.l])/(
            det + 1j*lines.gam)
        rho = rho*lineshape.homodyne_taper(det, lines.T2, lines.hom_unit)
        hom.append(vrf*np.real(np.exp(1j*phase)*np.sum(rho*lines.Dlu)))
    return np.array(dc), np.array(hom)


@pytest.mark.parametrize("model", [_spins, _electrons])
@pytest.mark.parametrize("rabi", [1e-3, 1.])
def test_the_iterated_steady_state_is_the_dense_null_vector(
        model, rabi, monkeypatch):
    """Both signals from the iteration at weak drive, and from the dense
    solve it falls back to when most pairs saturate"""
    chain = model()
    V = 0.6*chain.Sx[0] + 0.8*chain.Sz[0]
    spec = spectrum.ed_spectrum(chain, V, V, 1.) # every state
    f = np.array([10., 17., 20.3, 21.9, 30.])
    lines = lineshape.Lines(spec, f, H, KB*1.2, 100., 50., rabi, 1e-6, 20.)
    strong = np.argsort(-np.abs(lines.v2*lines.y0))[:3]
    f = np.append(f, lines.f_p[strong]) # pairs saturate there
    ref = _dense_signal(lines, f, 0.3, 0.4)
    monkeypatch.setattr(lineshape, "PAIR_COST", 1e30) # the state form
    monkeypatch.setattr(lineshape, "ITER_FROM", 1)
    if rabi < 1.: # few states here, so let every near pair in
        monkeypatch.setattr(lineshape, "ITER_PAIRS", np.inf)
    if rabi < 1.: # at every f, also where signal() takes the pair form
        for w in 2.*np.pi*f:
            y, dense = lines.iterate_states(w)[0], lines.solve_states(w)[0]
            assert np.max(np.abs(y - dense)) < 1e-10
    else: # without the near pairs apart the iteration does not contract
        with monkeypatch.context() as m:
            m.setattr(lineshape, "ITER_NEAR", np.inf)
            assert lines.iterate_states(2.*np.pi*f[-3]) is None
    if rabi < 1.: # the signal, with the lines that the relaxation couples:
        # the rate equation alone is 6e-3 off on the electrons
        full = floquet.signal(lines, f)[0]
        assert np.max(np.abs(lines.signal(f)[0] - full)) \
            < 1e-3*np.max(np.abs(full))
    # the rate equation, which signal() solves when no lines are coupled
    monkeypatch.setattr(lines.coupled, "trivial", True)
    tol = 1e-8 if rabi < 1. else 1e-6
    for got, exact in zip(lines.signal(f, vrf_over_vdc=0.3, phase=0.4), ref):
        assert np.max(np.abs(got - exact)) < tol*np.max(np.abs(exact))


# -- H_eff(k) of the excitation ansatz -----------------------------------

@pytest.mark.parametrize("mu", [3.0, 0.5])
def test_the_stacked_effective_hamiltonian_is_the_one_by_columns(
        mu, monkeypatch):
    """H_eff(k) of a Kitaev chain with a complex hopping, in the space of
    each fermion parity (mu = 3) and in both full spaces of the topological
    phase, at the momenta where a resolvent is regularized and at two
    others"""
    ic = infinitechain.Infinite_Many_Body_Chain([0],
                                                itensor_version="python")
    g = ic.get_operator
    c0, d0 = g("C", 0), g("Cdag", 0)
    c1, d1 = g("C", 0, "R"), g("Cdag", 0, "R")
    z = complex(np.exp(0.3j))
    ic.set_hamiltonian(-(z*d0*c1 + z.conjugate()*d1*c0) + (c0*c1 + d1*d0)
                       - mu*g("N", 0))
    ic.maxm, ic.maxiter = 4, 300
    ic.gs_energy()
    env = ic._get_excitation_environment()
    sectors = ie._sectors(env, None)
    assert len(sectors) == 2
    for sec in [env] + sectors:
        # stacks of three columns, so that the last one is a shorter one
        monkeypatch.setattr(ie, "_DENSE_BUILD_BYTES",
                            3*320*sec.D**2*sec.d_g)
        for k in (0., 0.7, -2.1, np.pi):
            ref = np.array([sec.apply(k, x)
                            for x in np.eye(sec.dim, dtype=complex)]).T
            got = ie._build_H_eff_dense(k, sec)
            assert np.max(np.abs(got - ref)) < 1e-10*np.max(np.abs(ref))


# -- the energy filter of a Chebyshev vector -----------------------------

@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("dK", [10, 30])
def test_the_filter_is_the_projector_of_the_krylov_space(real, dK):
    """The components of |energy| >= threshold of H projected on
    span(x, Hx, ...), against that space from QR factorizations"""
    rng = np.random.default_rng(3)
    dim = 60
    A = rng.standard_normal((dim, dim))
    x = rng.standard_normal(dim)
    if not real:
        A = A + 1j*rng.standard_normal((dim, dim))
        x = x + 1j*rng.standard_normal(dim)
    A = (A + A.conj().T)/np.sqrt(2*dim*(1 if real else 2)) # up to about 2
    Q = (x/np.linalg.norm(x))[:, None]
    for _ in range(dK - 1):
        Q = np.linalg.qr(np.column_stack([Q, A @ Q[:, -1]]))[0]
    T = Q.conj().T @ A @ Q
    e, u = np.linalg.eigh((T + T.conj().T)/2)
    keep = (Q @ u)[:, np.abs(e) < 1.]
    ref = keep @ (keep.conj().T @ x)
    removed = np.linalg.norm(x)**2 - np.linalg.norm(ref)**2
    assert removed > 0.1*np.linalg.norm(x)**2
    got, w = ket._local_krylov_projection(lambda v: A @ v, x, dK, 1.)
    assert np.max(np.abs(got - ref)) < 1e-9
    assert w == pytest.approx(removed, rel=1e-9)


def test_the_filter_sweeps_with_the_environments_of_the_pass_before():
    """Three passes that hand their environments over give the vector of
    three passes with environments built from the tensors each time"""
    np.random.seed(0)
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(5)))
    sc.get_gs()
    session = sc._session
    h = session._scaled_hamiltonian(kpm_scale=0.3)[0] # leaves [-1, 1]
    psi = session._default_mps()
    ref = psi.copy()
    before = ket.inner(psi, psi).real
    avg = ket.energy_truncate(psi, h, dK=10, n_sweeps=3, threshold=1.)[0]
    ref.position(1)
    for direction in ("right", "left", "right"):
        build = (dmrg._all_right_environments if direction == "right"
                 else dmrg._all_left_environments)
        avg_ref = ket._truncate_half_sweep(ref, h, 10, 1., direction,
                                           build(h, ref))[0]
    norm = ket.inner(ref, ref).real
    assert norm < 0.99*before # the filter removes something
    assert ket.inner(psi, psi).real == pytest.approx(norm, rel=1e-9)
    assert ket.inner(ref, psi) == pytest.approx(norm, rel=1e-9)
    assert avg == pytest.approx(avg_ref, abs=1e-9)
