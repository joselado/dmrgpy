import weakref
import numpy as np
from scipy.sparse import issparse, csr_matrix
from ..algebra import algebra
from ..edtk import eigenblocks

# Full-spectrum ED building blocks for the third-order Kondo/STM
# perturbation theory (Ternes, arXiv:1505.04430). Unlike the ground-state
# ED already used elsewhere in dmrgpy (EDchain.get_gs_array()), the third
# order Kondo term sums over *every* eigenstate as a virtual intermediate
# state, so this always needs the full spectrum, not just the low-energy
# states DMRG or a Lanczos-type ED would normally target.
#
# A Hamiltonian whose matrix is real (no field along y, no complex
# hopping) is diagonalized in real arithmetic, and the spin operators are
# transformed in real arithmetic too: Sx and Sz come out real and Sy as i
# times a real matrix, which conductance.py reads off the arrays to build its
# Levi-Civita coefficients in real arithmetic. Inside a degenerate level the
# real eigh picks another basis than the complex one; every sum of
# conductance.py is a trace over each level, so it does not depend on it. The
# real eigenpairs are kept per ED object (_REAL_EIGH), since the complex ones
# are kept by the ED object itself and a scan at fixed H must not diagonalize
# again; the ED object's own get_diagonalized_hamiltonian is left untouched.
#
# A Hamiltonian whose graph splits into blocks (Sz, Nf, a parity) is
# diagonalized block by block (edtk/eigenblocks.py), and the spin operators
# are formed in the eigenbasis block pair by block pair, with exact zeros
# between the blocks they do not connect. The dense diagonalization costs
# D^3 and is capped at algebra.maxsize; this one costs the sum of d_b^3 and
# only the largest block is capped. Inside a level degenerate across blocks
# the eigenvectors are pure block states, which no sum of conductance.py
# sees, for the reason above. level_block says the block of every level,
# which conductance.py reads to restrict its sums to the levels the spin
# operators connect.
_REAL_EIGH = weakref.WeakKeyDictionary()


def _values(m):
    """The stored values of a sparse matrix, or the entries of a dense one.
    Read through a COO copy: m.imag and m.real of a sparse matrix share
    their data with m, and a method like count_nonzero() on them sums
    duplicates in place, which reorders the imaginary part of m itself when
    m is not in canonical form (it made the Hamiltonian of a mixed S=1 and
    S=1/2 chain non-Hermitian)."""
    if issparse(m): return np.asarray(m.tocoo().data)
    return np.asarray(m)


def _imag_is_zero(m):
    """Whether a dense or sparse matrix has no imaginary part at all (a
    stored value with a nonzero imaginary part says no, even if duplicates
    would cancel it)."""
    v = _values(m)
    return not np.iscomplexobj(v) or not np.any(v.imag)


def _real_part_is_zero(m):
    """Whether a dense or sparse matrix is purely imaginary."""
    return not np.any(np.real(_values(m)))


def eigenpairs(edobj):
    """All eigenpairs of the ED Hamiltonian: in real arithmetic when its
    matrix is real, kept per ED object and H matrix; otherwise the complex
    ones of edobj.get_diagonalized_hamiltonian(), kept by the ED object."""
    H = edobj.get_hamiltonian()
    if not _imag_is_zero(H):
        return edobj.get_diagonalized_hamiltonian()
    try: cached = _REAL_EIGH.get(edobj)
    except TypeError: cached = None # an ED object that cannot be weakly referenced
    if cached is not None and cached[0] is H:
        return cached[1], cached[2]
    Hd = np.real(np.asarray(algebra.todense(H)))
    emu, vs = algebra.eigh(np.ascontiguousarray(Hd))
    try: _REAL_EIGH[edobj] = (H, emu, vs)
    except TypeError: pass
    return emu, vs


class KondoSpectrum():
    """Holds everything derived once from a chain's full ED spectrum that
    the second- and third-order conductance terms need: eigenenergies
    (shifted so the ground state is at 0), Boltzmann occupations at
    temperature T, and the impurity spin operators Sx/Sy/Sz transformed
    into the Hamiltonian eigenbasis.

    inside, a mask over the basis states of the chain, confines the initial
    states to a sector that H conserves and the spin operators leave: the
    occupations are those of the sector alone, the energies are counted from
    its lowest level, and the other states are intermediate and final ones,
    which can lie below zero."""
    def __init__(self, chain, site, T, kB=8.617333262e-5, degeneracy_tol=1e-9,
                 inside=None):
        # kB in eV/K by default (so T is given in Kelvin, energies in eV,
        # matching how the rest of dmrgpy's examples quote energies); pass
        # kB=1 if you'd rather work in units where T is already an energy.
        # T=0 is a valid, exact limit (not an error): both the spin
        # system's Boltzmann occupation and the tunneling-electron thermal
        # smearing (Theta/F -> Theta0/F0) collapse to their T=0 closed
        # forms, see stepfunctions.py.
        if T < 0.: raise ValueError("KondoSpectrum requires T>=0")
        self.chain = chain
        self.site = site
        self.T = T
        self.kB = kB
        edobj = chain.get_ED_obj() # full-spectrum ED backend (pychain)
        be = eigenblocks.of_ed(edobj) # None when H is one block
        if be is None and inside is not None: # the sector and the rest
            H = csr_matrix(edobj.get_hamiltonian())
            be = eigenblocks.BlockEigen(H, [np.flatnonzero(inside),
                                            np.flatnonzero(~inside)],
                                        real=_imag_is_zero(H))
        if be is not None:
            # be.e is sorted already and be.levels points into it, so it is
            # not sorted again: an argsort could permute exact ties
            self._blocks = be
            self._vs = None
            self.e = np.array(be.e, dtype=float) - be.e[0]
            self.level_block = np.empty(len(self.e), dtype=np.int_)
            for b, lev in enumerate(be.levels): self.level_block[lev] = b
        else:
            emu, vs = eigenpairs(edobj) # all eigenpairs, real for a real H
            emu = np.array(emu, dtype=float)
            order = np.argsort(emu) # eigh output should already be sorted
            emu = emu[order]
            self._blocks = None
            self._vs = np.array(vs)[:, order]
            self.e = emu - emu[0] # ground state energy set to 0
            self.level_block = None
        self.dim = len(self.e)
        populated = np.ones(self.dim, dtype=bool)
        if inside is not None:
            for idx, lev in zip(be.blocks, be.levels): populated[lev] = inside[idx[0]]
            # one energy per level: the partners of a multiplet are in other
            # blocks, equal up to rounding, and at T=0 their steps are read at
            # Theta0(0) = 1/2, which no sum over the multiplet restores here
            near = np.diff(self.e) <= degeneracy_tol*max(self.e[-1], 1e-300)
            first = np.flatnonzero(np.concatenate([[True], ~near]))
            self.e = np.repeat(self.e[first], np.diff(np.append(first, self.dim)))
            self.e = self.e - np.min(self.e[populated])
        if T == 0.:
            # Equal weights over the (numerically) degenerate ground-state
            # manifold -- the T->0+ limit of the Boltzmann distribution.
            # A one-hot p on eigh's first eigenvector is the same thing for
            # a non-degenerate ground state, and for a multiplet whose
            # members are related by a symmetry the unpolarized sums do
            # not distinguish (an SU(2) irrep, a Kramers doublet), but for
            # an accidental degeneracy -- e.g. S=1 with D*Sz^2+g*muB*B*Sz
            # at the |0>/|-1> level crossing g*muB*B=D -- it silently
            # picks whatever basis eigh returned for that eigenspace, and
            # the spectrum then depends on it. degeneracy_tol is relative
            # to the spectral bandwidth.
            width = max(self.e[-1] - self.e[0], 1e-300)
            gs = (populated & (self.e <= degeneracy_tol*width)).astype(float)
            self.p = gs/np.sum(gs)
        else:
            kT = kB*T
            p = np.where(populated, np.exp(-np.where(populated, self.e, 0.)/kT), 0.)
            self.p = p/np.sum(p) # Boltzmann occupations, eq. "boltzmann"
        self.Sx = self._eigenbasis_spin_operator("Sx")
        self.Sy = self._eigenbasis_spin_operator("Sy")
        self.Sz = self._eigenbasis_spin_operator("Sz")
    @property
    def vs(self):
        """The eigenvectors as one dense (dim, dim) array, columns in level
        order, real for a real H. On the block route they are formed here,
        on the first read, and from then on every operator is transformed
        with this array: a caller that holds it may change it (a rotation
        inside a degenerate level), and the operators must follow."""
        if self._vs is None:
            be = self._blocks
            real = not any(np.iscomplexobj(u) for u in be.U)
            v = np.zeros((self.dim, self.dim), dtype=float if real else complex)
            for idx, lev, u in zip(be.blocks, be.levels, be.U):
                v[np.ix_(idx, lev)] = u
            self._vs = v
            self._blocks = None
        return self._vs
    @vs.setter
    def vs(self, v):
        self._vs = v
        self._blocks = None
    def _eigenbasis_spin_operator(self, name):
        # MultiOperator, this site
        return self.eigenbasis_operator(getattr(self.chain, name)[self.site])
    def eigenbasis_operator(self, op):
        """<a|op|b> in the eigenbasis, for a MultiOperator op of the chain
        (the spin matrices of the site, or S^z_tot for the S^z blocks of
        leadinglog), in the same arithmetic as the spin matrices."""
        edobj = self.chain.get_ED_obj()
        # get_operator restricts to the chain's conserved sector, if any,
        # and refuses an operator that leaves it: Nf=n on a Hubbard chain is
        # exact at T=0, since S_i conserves the electron number, while for
        # an Sz sector the chain is a wider copy (kondomethod._ed_space)
        mat = edobj.get_operator(op)
        if self._blocks is not None: return self._block_transform(mat)
        if not np.iscomplexobj(self.vs):
            # real eigenvectors: a real operator (Sx, Sz) stays real and an
            # imaginary one (Sy) is i times a real transform
            if _imag_is_zero(mat): return self._transform(mat, np.real)
            if _real_part_is_zero(mat): return 1j*self._transform(mat, np.imag)
        if issparse(mat): # O(dim^2) sparse product, one dense product left
            mat = csr_matrix(mat, dtype=complex)
            return np.conjugate(self.vs.T)@(mat@self.vs) # <a|S|b>
        mat = np.array(algebra.todense(mat), dtype=complex)
        return np.conjugate(self.vs.T)@mat@self.vs # Xi^alpha_{ab} = <a|S|b>
    def _transform(self, mat, part):
        """vs^T part(mat) vs in real arithmetic, for real eigenvectors."""
        if issparse(mat):
            c = mat.tocoo() # new arrays: mat is not touched
            m = csr_matrix((np.array(part(c.data), dtype=float), (c.row, c.col)),
                           shape=c.shape)
            return self.vs.T@(m@self.vs)
        m = np.array(part(np.asarray(algebra.todense(mat))), dtype=float)
        return self.vs.T@m@self.vs
    def _block_transform(self, mat):
        """<a|mat|b> in the eigenbasis of the blocks, formed block pair by
        block pair (exact zeros between the pairs mat does not connect), as
        a dense (dim, dim) array in level order. Real eigenvectors keep the
        real form of _transform: a real mat stays real and an imaginary one
        (Sy) is i times a real transform."""
        be = self._blocks
        if not any(np.iscomplexobj(u) for u in be.U):
            if _imag_is_zero(mat): return self._assemble(_real_part(mat, np.real), float)
            if _real_part_is_zero(mat):
                return 1j*self._assemble(_real_part(mat, np.imag), float)
        return self._assemble(csr_matrix(mat, dtype=complex), complex)
    def _assemble(self, mat, dtype):
        be = self._blocks
        out = np.zeros((self.dim, self.dim), dtype=dtype)
        for (b, c), m in be.operator_blocks(mat).items():
            out[np.ix_(be.levels[b], be.levels[c])] = m
        return out


def _real_part(mat, part):
    """part (np.real or np.imag) of a dense or sparse matrix, as a float
    CSR matrix built from new arrays, so mat is not touched (see _values)"""
    if issparse(mat):
        c = mat.tocoo()
        return csr_matrix((np.array(part(c.data), dtype=float), (c.row, c.col)),
                          shape=c.shape)
    return csr_matrix(np.array(part(np.asarray(algebra.todense(mat))), dtype=float))
