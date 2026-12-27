"""The 2026-12-27 hole hunt, finding 21 (docs/audit_2026_12_27_hole_hunt.md):
get_esr_spectrum broadened the line of the tip spin by the relaxation of
spins that are not coupled to it.

What is pinned: the line of a free spin is the Bloch line whatever other
spins, or electrons, sit next to it, on ED, on the DMRG eigenstates and on
both Krylov routes; from no exchange to one well above the line width, "rates"
and "floquet" are the steady state of a dense Redfield equation built here; so
are the two lines of a free spin 1, which are at one frequency; and the
relaxation
keeps the density matrix positive and the Gibbs state stationary."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.esrtk import rates, spectrum

KB = 20.8366 # GHz/K, so that every energy here is in GHz
TH, F0, T1, T2 = 0.7, 20., 100., 50.
TIP = [np.sin(TH), 0., np.cos(TH)]
FIELDS = [20., 23., 26.5, 31., 36.2]
KW = dict(tip=TIP, T=1.2, T1=T1, T2=T2, f_ref=F0, h=1., kB=KB,
          vrf_over_vdc=0.3, phase=0.4, return_parts=True)
F = np.linspace(19.98, 20.02, 21)
BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def bloch(f, rabi, T=1.2):
    """(dc, homodyne) of one spin 1/2, tip moment at TH from the field"""
    x, y0 = 2*np.pi*(f - F0), -np.tanh(F0/(2*KB*T))
    s = (2*np.pi*rabi*np.sin(TH))**2*T1*T2
    y = y0*(1 + (x*T2)**2)/(1 + (x*T2)**2 + s)
    rho = -np.pi*rabi*np.sin(TH)*y/(x + 1j/T2)
    return (np.cos(TH)*(y - y0)/2,
            0.3*np.real(np.exp(0.4j)*rho*np.sin(TH)/2))


def close(parts, ref, tol):
    for a, b in zip((parts["dc"], parts["homodyne"]), ref):
        assert np.max(np.abs(a - b)) < tol*np.max(np.abs(b))


@pytest.mark.parametrize("n,rabi", [(2, 1e-3), (5, 1e-3), (3, 0.03)])
def test_free_neighbours_leave_the_bloch_line(n, rabi):
    """0.844 and 0.596 of the Bloch peak with one and four free spins"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    sc.set_hamiltonian(sum(FIELDS[i]*sc.Sz[i] for i in range(n)))
    _, _, p, poles = sc.get_esr_spectrum(F, rabi=rabi, return_poles=True, **KW)
    close(p, bloch(F, rabi), 1e-9)
    assert poles["width"] == pytest.approx(1/(np.pi*T2), rel=1e-9)
    if n < 5:
        _, _, p = sc.get_esr_spectrum(F, rabi=rabi, method="floquet", **KW)
        close(p, bloch(F, rabi), 5e-3) # the counter-rotating part


@pytest.mark.parametrize("iv", BACKENDS)
@pytest.mark.parametrize("submode", [None, "KRYLOV"])
def test_free_neighbours_on_the_other_routes(iv, submode):
    """Three spins next to the tip spin, on ED KRYLOV and on DMRG"""
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=iv)
    sc.set_hamiltonian(sum(FIELDS[i]*sc.Sz[i] for i in range(3)))
    sc.maxm, sc.nsweeps = 16, 12
    kw = dict(KW, submode=submode, rabi=1e-3)
    close(sc.get_esr_spectrum(F, **kw)[2], bloch(F, 1e-3), 1e-6)
    _, _, p = sc.get_esr_spectrum(F, mode="DMRG", nstates=8, **kw)
    close(p, bloch(F, 1e-3), 1e-4)


def test_an_electron_next_to_the_tip_spin():
    """Two Hubbard sites without hopping: the electron number of the other
    site changes nothing, and neither does its spin"""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    U = 2000. # the empty and the doubly occupied level are 1000 GHz up
    fc.set_hamiltonian(sum(U*fc.Nup[i]*fc.Ndn[i]
                           - 0.5*U*(fc.Nup[i] + fc.Ndn[i])
                           + FIELDS[i]*fc.Sz[i] for i in range(2)))
    _, _, p = fc.get_esr_spectrum(F, rabi=1e-3, **KW)
    close(p, bloch(F, 1e-3), 1e-9)


# the dense equation ---------------------------------------------------------
def spin_matrices(S):
    m = S - np.arange(int(2*S + 1))
    p = np.diag(np.sqrt(S*(S + 1) - m[1:]*(m[1:] + 1)), 1)
    return [(p + p.T)/2, (p - p.T)/2j, np.diag(m)]


def phi(x, kT):
    x = np.where(np.abs(x) < 1e-6, 1e-6, x) # GHz, far below any rate here
    return x/(1 - np.exp(-x/kT))


def dense_floquet(H, S, V, f, rabi, T=1.2, nharm=2, T2=T2):
    """The DC part of the driven steady state, from a dense superoperator in
    the eigenbasis of H: the full Redfield equation of the Korringa kernel,
    zero frequency included, which dephases a free spin at g kT/2, and what T2
    has above it as slow S^z noise on every spin, which moves only between
    levels closer than the width"""
    e, U = np.linalg.eigh(H)
    d, I, kT = len(e), np.eye(len(e)), KB*T
    g = 2/(T1*F0/np.tanh(F0/(2*kT)))
    slow = 1/T2 - 0.5/T1 - g*kT/2
    x = e[None, :] - e[:, None]
    L = np.diag((-2j*np.pi*(e[:, None] - e[None, :])).ravel())
    for site in S:
        for M in site:
            B = U.conj().T @ M @ U
            A = g*phi(x, kT)*B
            L += 0.5*(np.kron(A, B.T) + np.kron(B, A.conj())
                      - np.kron(B @ A, I) - np.kron(I, (A.conj().T @ B).T))
        B = B*np.exp(-0.25*(np.pi*T2*x)**2) # the last one, S^z
        L += slow*(2*np.kron(B, B.T) - np.kron(B @ B, I) - np.kron(I, (B @ B).T))
    V = U.conj().T @ V @ U
    p0 = np.exp(-(e - e[0])/kT)
    rho = np.diag(p0/np.sum(p0))
    L1 = -2j*np.pi*rabi*(np.kron(V, I) - np.kron(I, V.T))
    nk, D = 2*nharm + 1, d*d
    out = []
    for fi in f:
        M = np.kron(np.eye(nk), L).astype(complex)
        M += np.kron(np.diag(2j*np.pi*fi*np.arange(-nharm, nharm + 1)),
                     np.eye(D))
        M += np.kron(np.eye(nk, k=1) + np.eye(nk, k=-1), L1)
        b = np.zeros(nk*D, dtype=complex)
        r = nharm*D # the trace in place of the first row of the harmonic 0
        M[r], b[r] = 0., 1.
        M[r, r:r + D] = I.ravel()
        x0 = np.linalg.solve(M, b)[r:r + D].reshape(d, d)
        out.append(np.trace(V @ (x0 - rho)).real)
    return np.array(out)


@pytest.mark.parametrize("w", [0., 0.3, 1., 3., 30., 300.])
def test_from_no_exchange_to_one_above_the_width(w):
    """Two spins at 20 and 23 GHz with an exchange and a Dzyaloshinskii-Moriya
    term (a complex H) of 0 to 300 line widths. With one jump per pair of
    eigenstates the line was off by 16% at w = 0, 12% at w = 1, 3% at w = 3
    and 0.3% at w = 30"""
    J = w/(np.pi*T2)
    m = spin_matrices(0.5)
    S = [[np.kron(a, np.eye(2)) for a in m], [np.kron(np.eye(2), a) for a in m]]
    H = 20.*S[0][2] + 23.*S[1][2] + J*sum(a @ b for a, b in zip(*S)) \
        + 0.4*J*(S[0][0] @ S[1][1] - S[0][1] @ S[1][0])
    sc = spinchain.Spin_Chain(["S=1/2"]*2)
    X, Y, Z = sc.Sx, sc.Sy, sc.Sz
    sc.set_hamiltonian(20.*Z[0] + 23.*Z[1]
                       + J*(X[0]*X[1] + Y[0]*Y[1] + Z[0]*Z[1])
                       + 0.4*J*(X[0]*Y[1] - Y[0]*X[1]))
    e = np.linalg.eigvalsh(H)
    f = np.concatenate([x + np.array([-0.5, 0., 0.2])/(np.pi*T2)
                        for x in (e[1] - e[0], e[3] - e[2])])
    ref = dense_floquet(H, S, TIP[0]*S[0][0] + TIP[2]*S[0][2], f, 1e-3)
    pk = np.max(np.abs(ref))
    kw = dict(KW, rabi=1e-3)
    assert np.max(np.abs(sc.get_esr_spectrum(
        f, method="floquet", **kw)[2]["dc"] - ref)) < 1e-3*pk
    # and the counter-rotating terms that "rates" leaves out
    assert np.max(np.abs(sc.get_esr_spectrum(f, **kw)[2]["dc"] - ref)) < 1e-3*pk


@pytest.mark.parametrize("t2", [50., 102.57])
@pytest.mark.parametrize("w", [0.1, 1., 16., 200.])
def test_equal_fields_with_an_exchange(w, t2):
    """Two spins in the same field with an exchange of w widths. 1/T2 is that
    of the Korringa bath alone at 102.57 ns, and with the same dephasing on
    every coherence the peak was 0.81 of this one from w = 16 on"""
    J = w/(np.pi*t2)
    m = spin_matrices(0.5)
    S = [[np.kron(a, np.eye(2)) for a in m], [np.kron(np.eye(2), a) for a in m]]
    H = F0*(S[0][2] + S[1][2]) + J*sum(a @ b for a, b in zip(*S))
    f = F0 + np.array([-0.5, 0., 0.2])/(np.pi*t2)
    ref = dense_floquet(H, S, TIP[0]*S[0][0] + TIP[2]*S[0][2], f, 1e-3, T2=t2)
    sc = spinchain.Spin_Chain(["S=1/2"]*2)
    sc.set_hamiltonian(F0*(sc.Sz[0] + sc.Sz[1]) + J*sc.SS(0, 1))
    for method in ("rates", "floquet"):
        _, _, p = sc.get_esr_spectrum(f, rabi=1e-3, method=method,
                                      **dict(KW, T2=t2))
        assert np.max(np.abs(p["dc"] - ref)) < 1e-3*np.max(np.abs(ref))


@pytest.mark.parametrize("rabi", [1e-4, 1e-2])
def test_spin_one_with_two_lines_at_one_frequency(rabi):
    """A free spin 1: the two lines of its ladder are at the same frequency,
    and the relaxation moves the coherence of one to the other"""
    S = [spin_matrices(1.)]
    sc = spinchain.Spin_Chain(["S=1"])
    sc.set_hamiltonian(F0*sc.Sz[0])
    ref = dense_floquet(F0*S[0][2], S, TIP[0]*S[0][0] + TIP[2]*S[0][2], F[::4],
                        rabi)
    pk = np.max(np.abs(ref))
    for method in ("rates", "floquet"):
        _, _, p = sc.get_esr_spectrum(F[::4], rabi=rabi, method=method, **KW)
        assert np.max(np.abs(p["dc"] - ref)) < 1e-3*pk


@pytest.mark.parametrize("J", [1e-6, 0.004, 2.])
def test_equal_spins_and_the_relaxation_superoperator(J):
    """Two spins in the same field: with a vanishing exchange the eigenstates
    are S and T0, and the line is still that of one free spin. The
    relaxation is trace preserving and completely positive (its Choi matrix,
    without the decay, is not negative) and keeps the Gibbs state"""
    sc = spinchain.Spin_Chain(["S=1/2"]*2)
    X, Y, Z = sc.Sx, sc.Sy, sc.Sz
    sc.set_hamiltonian(F0*(Z[0] + Z[1])
                       + J*(X[0]*X[1] + Y[0]*Y[1] + Z[0]*Z[1]))
    _, _, p = sc.get_esr_spectrum(F, rabi=1e-3, **KW)
    _, _, q = sc.get_esr_spectrum(F, rabi=1e-3, method="floquet", **KW)
    close(p, (q["dc"], q["homodyne"]), 1e-3)
    if J < 1e-3:
        close(p, bloch(F, 1e-3), 1e-4)
    spec = spectrum.ed_spectrum(sc, Z[0], Z[0], 1e3)
    kT, w0 = KB*1.2, 1/(np.pi*T2)
    g = rates.korringa_scale(T1, F0, kT)
    rel = rates.Relaxation(spec, g, 0.015, kT, w0)
    d = spec.dim
    Ls, E = list(rel.jumps()), rel.decay()
    def relax(r):
        return (sum(L @ r @ L.conj().T for L in Ls) - E @ r
                - r @ E.conj().T)
    p0 = rates.stationary(spec.e, kT)
    top = np.max(rel.out)
    assert np.max(np.abs(relax(np.diag(p0)))) < 1e-13*top
    choi = np.zeros((d*d, d*d), dtype=complex)
    for a in range(d):
        for b in range(d):
            r = np.zeros((d, d))
            r[a, b] = 1.
            x = relax(r)
            assert abs(np.trace(x)) < 1e-13*top
            choi += np.kron(r, x)
    # positive on the complement of the maximally entangled state: the
    # condition for exp(t L) to be completely positive
    P = np.eye(d*d) - np.outer(np.eye(d).ravel(), np.eye(d).ravel())/d
    assert np.min(np.linalg.eigvalsh(P @ choi @ P)) > -1e-13*top


@pytest.mark.parametrize("t1,t2,db,j,w", [(100., 5., 2., 1., None),
                                          (1000., 10., 2., 0.3, [0.5, 3.])])
def test_levels_split_by_about_a_width(t1, t2, db, j, w):
    """The coherence between two such levels, which the dephasing feeds, was
    left out of "rates": 1.8e-2 and 0.16 of the peak"""
    w0 = 1/(np.pi*t2)
    sc = spinchain.Spin_Chain(["S=1/2"]*2)
    sc.set_hamiltonian(F0*sc.Sz[0] + (F0 + db*w0)*sc.Sz[1] + j*w0*sc.SS(0, 1))
    f = F0 + w0*np.linspace(-1., 3., 9)
    kw = dict(KW, T1=t1, T2=t2, rabi=0.05/t2, site_weights=w)
    a, b = [sc.get_esr_spectrum(f, method=m, **kw)[2]["dc"]
            for m in ("rates", "floquet")]
    assert np.max(np.abs(a - b)) < 1.5e-3*np.max(np.abs(b))


@pytest.mark.parametrize("n", [2, 3])
def test_equal_spins_at_zero_temperature(n):
    """A vanishing exchange leaves the line of one spin also at T = 0, where
    the noise between S and T0 went one way only (0.82 and 0.65)"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(F0*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h + sum(1e-6*sc.SS(i, i + 1) for i in range(n - 1)))
    f = F0 + np.array([-0.5, 0., 0.5])/(np.pi*T2)
    x, s = 2*np.pi*(f - F0)*T2, (2*np.pi*1e-3*np.sin(TH))**2*T1*T2
    ref = np.cos(TH)*0.5*s/(1 + x**2 + s)
    for method in ("rates", "floquet"):
        _, _, p = sc.get_esr_spectrum(f, method=method,
                                      **dict(KW, T=0., rabi=1e-3))
        assert np.max(np.abs(p["dc"] - ref)) < 1e-3*np.max(ref)


def test_the_band_holds_the_wide_line_of_a_large_spin():
    """The +2 to -2 line of a spin 2 is 15 times wider than that of a spin
    1/2 with the same noise. It was missing in a window 37 widths below it"""
    sc = spinchain.Spin_Chain(["S=2"])
    Sx, Sy, Sz = sc.Sx[0], sc.Sy[0], sc.Sz[0]
    sc.set_hamiltonian(-300.*Sz*Sz + 20.*(Sx*Sx - Sy*Sy) + 5.*Sz)
    w0 = 1/(np.pi*50.)
    kw = dict(KW, tip=[0., 0., 1.], T=0., T1=1000., T2=50., rabi=1e-4,
              return_poles=True)
    line = sc.get_esr_spectrum([1., 40.], **kw)[3]["frequency"][0]
    far = line - w0*np.array([80., 37.])
    _, _, a, _ = sc.get_esr_spectrum(np.append(far, line), **kw)
    _, _, b, poles = sc.get_esr_spectrum(far, **kw)
    assert len(poles["frequency"]) == 1
    assert b["dc"] == pytest.approx(a["dc"][:2], rel=1e-3)
    assert a["dc"][1] > 1e-2*a["dc"][2]


@pytest.mark.parametrize("gap", [0.1, 2., 30.])
@pytest.mark.parametrize("T", [0., 1e-4, 1e-3])
def test_a_level_next_to_the_ground_state(gap, T):
    """The thermal state stays stationary when a level is gap widths above
    the lowest one, also at a temperature below the width"""
    sc = spinchain.Spin_Chain(["S=1/2"]*2)
    w0 = 1/(np.pi*T2)
    sc.set_hamiltonian(20.*sc.Sz[0] + gap*w0*sc.Sz[1] + 0.3*w0*sc.SS(0, 1))
    spec = spectrum.ed_spectrum(sc, sc.Sz[0], sc.Sz[0], 1e3)
    rel = rates.Relaxation(spec, rates.korringa_scale(T1, F0, KB*T), 0.015,
                           KB*T, w0)
    E, r = rel.decay(), np.diag(rates.stationary(spec.e, KB*T))
    x = sum(L @ r @ L.conj().T for L in rel.jumps()) - E @ r - r @ E.conj().T
    assert np.max(np.abs(x)) < 1e-12*np.max(rel.S)**2
