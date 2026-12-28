"""Non-Hermitian Kernel Polynomial Method (NH-KPM) dynamical correlator.

Port of the biorthogonal Chebyshev-moment algorithm from NHKPM.jl
(https://github.com/GUANGZECHEN/NHKPM.jl, itself implementing the method of
Phys. Rev. Lett. 130, 100401) to dmrgpy's ED and mpscpp3 (ITensor v3)
backends, and to "python" and julia_live. Unlike the ordinary
(Hermitian) KPM dynamical correlator (kpmdmrg.py), the ground state here
is a biorthogonal right/left pair (psi_R,psi_L) from the non-Hermitian
solver (nhdmrg()/ED), and the Chebyshev moments are recomputed from scratch at every requested frequency
(the expansion operator (z*Id-H)/E_max itself depends on z) rather than
amortized once over the whole spectrum as in the Hermitian case - this
mirrors the reference algorithm's own cost profile.

What is returned is the density <psi_L|A delta^2(z-H) B|psi_R> in the
complex plane, smoothed by the KPM kernel: its integral over the plane is
<psi_L|A B|psi_R>, and E_max sets the resolution only, about pi*E_max/(2n).
It is a density per area of the plane, so it is not the density per unit of
frequency of the resolvent submodes.
"""
import warnings

import numpy as np
from ..algebra import kpm
from ..algebra import algebra


# The largest 1-|<conj(a)|b>|^2 of the unit vectors a = B|psi_R> and
# b = A^dagger|psi_L> at which b is read as conj(a). A pair from a solve at
# the residual 1e-5 has 1e-10.
SYMMETRIC_TOL = 1e-9


def check_moments(mu_n,na,nb,E_max,z):
    """Refuse the Chebyshev moments of (z-H)/E_max when they show that
    E_max is below the norm of z-H. The moments are derivatives of the odd
    Chebyshev polynomials (spec_from_moments_nh): with a norm of at most 1
    they grow as the order squared times na*nb, the norms of the two
    states, and above it they grow exponentially (1e121 on 8 sites with an
    E_max above the largest |E|, 2026-12-25 audit)."""
    big = np.max(np.abs(mu_n))
    if not big<=10.*(2*len(mu_n))**2*na*nb+1e-300: # "not <=", for a NaN too
        raise ValueError("the non-Hermitian KPM diverges at z=%s: E_max=%s "
                "is below the norm of z-H. Give a larger E_max, about the "
                "full width of the spectrum" % (z,E_max))


NO_LEFT = ("the non-Hermitian KPM correlator needs the left eigenvector that "
    "pairs with the ground state, and a state given with set_gs() or "
    "gs_energy(wf0=...) has none; restart() and solve it with gs_energy()")


# The part added to the bound of the norm of z-H, for the error of its edges
E_MAX_MARGIN = 1e-2


def norm_bound(band,zs):
    """A bound of the norm of z-H for every z of zs. band is (W, c) of
    mpsalgebra.general_band or band_of_matrix, with ||H-c|| <= W/2"""
    return (1.+E_MAX_MARGIN)*(0.5*band[0]+float(np.max(np.abs(np.asarray(zs)-band[1]))))


def band_of_matrix(h):
    """mpsalgebra.general_band of a matrix"""
    hd = algebra.dagger(h)
    width,mid = 0.,0.
    for f,part in ((1.,0.5*(h+hd)),(1j,-0.5j*(h-hd))):
        lo = np.min(np.real(algebra.lowest_eigenvalues(part,n=1)))
        hi = -np.min(np.real(algebra.lowest_eigenvalues(-part,n=1)))
        width,mid = width+hi-lo,mid+f*0.5*(lo+hi)
    return width,mid


def _bounded(E_max,band,zs,n,delta):
    """E_max, or the bound of norm_bound when it is None, with a warning when
    n moments at that bound are coarser than delta. band is a function, since
    its edges are solves"""
    if E_max is not None: return E_max
    E_max = norm_bound(band(),zs)
    width = 0.5*np.pi*E_max/n
    if width>delta:
        warnings.warn("the non-Hermitian KPM with n=%d moments resolves %.2g in "
                "the complex plane at its bound E_max=%.3g of the norm of z-H, "
                "above delta=%.2g; raise n"%(n,width,E_max,delta),
                RuntimeWarning,stacklevel=4)
    return E_max


def dynamical_correlator_nhkpm(self,name=None,delta=1e-1,
        es=np.linspace(0.,5.0,300),E_max=None,n=200,kernel="jackson"):
    """NH-KPM dynamical correlator for the DMRG backends (itensor_version
    3, "python" and "julia_live"). name=(A,B) computes the density in the
    complex plane <psi_L|A delta^2(z-H) B|psi_R> (see the module docstring) at
    z=e0+es+1j*delta, with (psi_L,psi_R) the biorthogonal ground state
    pair from nhdmrg(). E_max is a real upper bound for the norm of z-H at
    every z of the curve, by default the one of the edges of the Hermitian
    and the anti-Hermitian part of H (norm_bound). It sets the resolution,
    about pi*E_max/(2n). One that is too small makes the moments
    diverge and raises (check_moments). A state set by
    hand has no left partner, so after set_gs()/set_initial_wf()/
    gs_energy(wf0=...) this raises rather than pairing it with the left
    state of an earlier solve."""
    if name is None: raise ValueError("name=(A,B) must be provided")
    if self.itensor_version not in (3,"python","julia_live"):
        raise NotImplementedError("NH-KPM dynamical correlator is only "
                "implemented for itensor_version 3, \"python\" or "
                "\"julia_live\" so far, got "+str(self.itensor_version))
    # routes to NH-DMRG and sets self.wf0/self.nh_left_wf, or returns the
    # stored pair
    e0 = self.gs_energy()
    psir = self.wf0
    psil = getattr(self,"nh_left_wf",None)
    if psil is None or getattr(self,"_nh_left_for",None) is not psir:
        # A right state with no left state of its own: set_gs(),
        # set_initial_wf() and gs_energy(wf0=x, reconverge=False) give only
        # the right one, and a right state that is not an eigenstate has no
        # biorthogonal partner at all. This used to pair x with the
        # nh_left_wf of the last NH-DMRG solve, the left eigenvector of a
        # different state, and renormalize by <psil|x> (0.93 on a 4-site
        # chain), or raise AttributeError when there had been no solve.
        raise RuntimeError("the non-Hermitian KPM correlator needs the "
                "left eigenvector that pairs with the chain's right state, "
                "and this chain has none: its state was set with set_gs(), "
                "set_initial_wf() or gs_energy(wf0=...), which give a right "
                "state only. Solve the biorthogonal pair with NH-DMRG "
                "instead, restart() and then gs_energy()")
    # gs_energy_nhdmrg() renormalizes wf0=psir.normalize() to unit norm but
    # leaves nh_left_wf at nhdmrg()'s own <psil|psir>=1 scale, so the two
    # no longer satisfy <psil|psir>=1 together - restore that biorthogonal
    # convention here rather than assuming it still holds.
    norm = psil.dot(psir)
    psil = (1.0/np.conjugate(norm))*psil
    from ..mpsalgebra import general_band
    E_max = _bounded(E_max,lambda: general_band(self,self.hamiltonian),
                     e0+np.asarray(es)+1j*delta,n,delta)
    return es,nhkpm_curve(self,e0,psil,psir,name,delta,es,E_max,n,kernel)


def nhkpm_curve(self,e0,psil,psir,name,delta,es,E_max,n,kernel):
    """<psi_L|A delta^2(z-H) B|psi_R> at z = e0+es+1j*delta, for the
    Hamiltonian of the chain and two states of it"""
    from .. import multioperator
    mi = name[1] # applied to the right ground state
    mj = name[0].get_dagger() # applied to the left ground state
    wfa = mi*psir
    wfb = mj*psil
    from ..multioperatortk.staticoperator import symbolic
    from ..multioperatortk import canonical
    ident = multioperator.identity()
    h = symbolic(self.hamiltonian) # its terms, also when set as an MPO
    out = np.zeros(len(es),dtype=np.complex128)
    # H^T = H and A^T = B: the left vector is the conjugate of the right one,
    # and half of the recursion gives all moments
    kwargs = {}
    if self.itensor_version in (3,"python") and canonical.is_complex_symmetric(h):
        s = self._session
        wfc = s.conjugate(wfa.cpp_handle)
        ov = abs(s.overlap(wfc,wfb.cpp_handle))**2
        if ov>(1.-SYMMETRIC_TOL)*wfa.dot(wfa).real*wfb.dot(wfb).real>0.:
            kwargs = {"symmetric":True}
    from ..kpmdmrg import kpm_bond_dimension
    if self.itensor_version=="julia_live":
        # once per call: nhkpm.jl has no GPU route
        from ..mpsjulialive.device import warn_not_ported
        warn_not_ported("the non-Hermitian KPM recursion")
    else:
        from ..mpsalgebra import push_compress_method
        push_compress_method(self)
    na,nb = [np.sqrt(abs(w.dot(w))) for w in (wfa,wfb)]
    for i in range(len(es)):
        z = e0+es[i]+1j*delta
        hs = (z*ident-h)*(1./E_max)
        hs_dag = hs.get_dagger()
        if self.itensor_version=="julia_live":
            # mpsjulialive/nhkpm.jl, the same recursion on the Julia MPOs
            # of hs and of its dagger, built at the MultiOperator level
            from ..mpsjulialive.mpo import get_MPO
            from ..mpsjulialive.juliasession import Main
            mu_n = Main.nhkpm_moments(get_MPO(hs,self),get_MPO(hs_dag,self),
                    wfa.jlmps,wfb.jlmps,int(n),
                    kpm_bond_dimension(self),float(self.kpmcutoff))
            mu_n = [complex(x) for x in mu_n]
        else:
            mu_n = self._session.nhkpm_moments(hs.to_terms(),
                    hs_dag.to_terms(),wfa.cpp_handle,wfb.cpp_handle,int(n),
                    kpm_bond_dimension(self),float(self.kpmcutoff),**kwargs)
        check_moments(mu_n,na,nb,E_max,z)
        out[i] = kpm.spec_from_moments_nh(np.array(mu_n),E_max,
                                          kernel=kernel)
    return out


def charged_correlator(self,mode,name,delta=1e-1,es=np.linspace(0.,5.0,300),
        E_max=None,n=200,kernel="jackson"):
    """The NH-KPM density in a conserved sector for a pair that changes the
    charge: the pair of left and right states of the sector, with H and the
    two operators on the space without it (sectorpair.py)."""
    es = np.asarray(es)
    if mode=="ED":
        ed = self._ed_reader()
        if getattr(ed,"_injected_state",False): raise RuntimeError(NO_LEFT)
        out = self.clone()
        out.set_conserved_sector()
        full = out._ed_reader()
        e0,vr,vl = algebra.biorthogonal_ground_state(ed.get_hamiltonian())
        pair = np.zeros((full.sector_dimension(),2),dtype=np.complex128)
        for k,v in enumerate((vr,vl)):
            pair[ed._sector_cols,k] = np.asarray(v).reshape(-1)
        return dynamical_correlator_nhkpm_ed(full,name=name,delta=delta,es=es,
                E_max=E_max,n=n,kernel=kernel,state=(e0,pair[:,0],pair[:,1]))
    e0 = self.gs_energy()
    psir,psil = self.wf0,getattr(self,"nh_left_wf",None)
    if psil is None or getattr(self,"_nh_left_for",None) is not psir:
        from ..groundstate import state_supplied
        if state_supplied(self) or not self.is_hermitian(self.hamiltonian):
            raise RuntimeError(NO_LEFT)
        psil = psir # H is Hermitian inside the sector, not where the pair leads
    from ..mpsalgebra import push_sweep_params
    from ..sectorpair import without_sector
    out = without_sector(self,"DMRG")
    psir,psil = out.import_mps(psir),out.import_mps(psil)
    psil = (1.0/np.conjugate(psil.dot(psir)))*psil
    from ..mpsalgebra import general_band
    E_max = _bounded(E_max,lambda: general_band(out,out.hamiltonian),
                     e0+es+1j*delta,n,delta)
    push_sweep_params(out)
    return es,nhkpm_curve(out,e0,psil,psir,name,delta,es,E_max,n,kernel)


def dynamical_correlator_nhkpm_ed(self,name=None,delta=1e-1,
        es=np.linspace(0.,5.0,300),E_max=None,n=200,kernel="jackson",
        state=None):
    """NH-KPM dynamical correlator for the ED backend. self is an EDchain
    (as passed in by edtk/dynamics.py). Computes the same density as
    dynamical_correlator_nhkpm with (psi_L,psi_R) the biorthogonal ED ground
    state (algebra.biorthogonal_ground_state), and like it takes no state set
    by hand (refused in edtk/dynamics.py). state is (E0,psi_R,psi_L) when the
    pair is that of a sector (charged_correlator)."""
    if name is None: raise ValueError("name=(A,B) must be provided")
    from ..edtk.edchain import EDOperator
    A = EDOperator(name[0],self).SO
    B = EDOperator(name[1],self).SO
    h = self.get_hamiltonian()
    e0,vr,vl = state or algebra.biorthogonal_ground_state(h)
    wfa = B@vr
    wfb = algebra.dagger(A)@vl
    out = np.zeros(len(es),dtype=np.complex128)
    E_max = _bounded(E_max,lambda: band_of_matrix(h),
                     e0+np.asarray(es)+1j*delta,n,delta)
    for i in range(len(es)):
        z = e0+es[i]+1j*delta
        out[i] = kpm.get_spec_kpm_nh(h,z,wfa,wfb,E_max,n=n,kernel=kernel,
                                     check=check_moments)
    return es,out
