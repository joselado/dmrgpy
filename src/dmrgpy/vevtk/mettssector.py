"""METTS in a conserved sector: the canonical thermal average.

The collapse of metts_vev() measures one-site operators, and those that keep
the charge of every site leave the samples frozen, while the others leave the
sector. A sector takes the symmetric collapse of M. Binder and T. Barthel,
Phys. Rev. B 95, 195148 (2017), arXiv:1701.03872: the state is measured on
blocks of neighbouring sites, in a basis of states of definite block charge,
drawn at random (Haar) inside each charge at every collapse. The cuts between
the blocks move from one collapse to the next, so that charge goes along the
chain.

The average is that of the ensemble for any sequence of orthonormal bases
{|j>} of the sector: with |i> drawn with <i|e^{-H/T}|i>/Z, the collapse of
e^{-H/2T}|i> gives |j> with the probability <j|e^{-H/T}|j>/Z. What a basis has
to give is that no state is out of reach. Here the collapse alone does it,
whatever H is: with a random basis every state of a block goes to every other
one of the same charge with a finite probability, so the chain is ergodic when
the moves of the charge inside the blocks connect all the configurations of
the sector. block_length() gives the shortest block for which that holds, and
collapse_of() takes longer ones, of up to BLOCK states.

Charge moves by about a block per collapse, so two samples in a row are
correlated, the more the higher T is: with blocks of two sites the variance of
the mean of a density on 5 sites at T=2t was 9 times the one of independent
samples. errors_of() measures this on the samples.

The samples evolve on the session of the chain inside its sector: quantum
number blocks on v3, a projection after each step on "python". The collapse
and the measurement run on the site arrays, the same code for both. The two
states of a dynamical sample evolve in real time on a copy with no sector,
since A and B may leave it.

Fermions, bosons and clock sites have no Sz and Sx, and no one-site operator of
a fermion changes the parity. Outside of a sector their samples take the same
collapse with one charge, zero, for every state (own_collapse). The site arrays
are those of the Jordan-Wigner states, so a random basis of a block mixes all
of its states, the two parities too, and the average is the grand canonical
one.
"""

import multiprocessing

import numpy as np

# the largest dimension of a block, and of a window on which block_length()
# looks at every configuration
MAX_BLOCK = 256
# the states of a block when a shorter one is ergodic already: a collapsed
# state has bonds of up to the square root of it
BLOCK = 64
_WINDOW = 4096


# ------------------------------------------------------------- the blocks

def _components(tables, mod, length):
    """The number of sets of configurations that moves inside `length`
    neighbouring sites connect, and the number of different charges"""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    dims = [len(t) for t in tables]
    size = int(np.prod(dims))
    index = np.arange(size).reshape(dims)
    digits = np.unravel_index(index.reshape(-1), dims)
    q = [np.asarray(t)[d] for t, d in zip(tables, digits)]
    total = sum(q)
    if mod: total = total % mod
    rows, cols = [], []
    for i in range(max(len(dims) - length, 0) + 1):
        inside = range(i, min(i + length, len(dims)))
        charge = sum(q[k] for k in inside)
        if mod: charge = charge % mod
        rest = index.reshape(-1) - sum(
            d*int(np.prod(dims[k + 1:])) for k, d in enumerate(digits)
            if k in inside)
        # configurations with the same rest and the same block charge
        key = np.unique(np.stack([rest, charge]), axis=1,
                        return_inverse=True)[1].reshape(-1)
        order = np.argsort(key, kind="stable")
        same = key[order][1:] == key[order][:-1]
        rows.append(order[1:][same])
        cols.append(order[:-1][same])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(size, size))
    return (connected_components(graph, directed=False)[0],
            len(np.unique(total)))


def block_length(tables, mod, each):
    """The number of sites of a block, or None when no block below MAX_BLOCK
    states connects the configurations of a sector. tables holds the packed
    charge of every state of every site, mod its modulus, and each the same
    for one charge at a time.

    Two conditions: the sites that carry a charge are never further apart
    than a block, and on every window of the chain of up to _WINDOW states
    the moves inside the blocks connect the configurations of each charge."""
    n = len(tables)
    dims = [len(t) for t in tables]
    gap = 1
    for t in each:
        at = [k for k, x in enumerate(t) if np.ptp(x) > 0]
        gap = max([gap] + [b - a for a, b in zip(at, at[1:])])
    for length in range(min(max(2, gap + 1), n), n + 1):
        if max(np.prod(dims[i:i + length], dtype=float)
               for i in range(n - length + 1)) > MAX_BLOCK:
            return None
        seen, connected = set(), True
        for i in range(n - length + 1):
            j = i + length
            while j < n and np.prod(dims[i:j + 1], dtype=float) <= _WINDOW:
                j += 1
            key = tuple(tuple(int(x) for x in t) for t in tables[i:j])
            if key in seen: continue
            seen.add(key)
            sets, charges = _components(tables[i:j], mod, length)
            if sets != charges:
                connected = False
                break
        if connected: return length
    return None


# ----------------------------------------------------------- the collapse

def _haar(n, rng):
    """A random orthogonal matrix. A real one keeps the samples of a real H
    real, and gives a finite amplitude between any two states too"""
    q, r = np.linalg.qr(rng.normal(size=(n, n)))
    return q*np.where(np.diag(r) < 0., -1., 1.)


def _block_arrays(u, dims):
    """The site arrays (left, site, right) of the block state u"""
    out, left, rest = [], 1, u.reshape(1, -1)
    for d in dims[:-1]:
        x, s, y = np.linalg.svd(rest.reshape(left*d, -1), full_matrices=False)
        keep = max(1, int(np.sum(s > 1e-14*s[0])))
        out.append(x[:, :keep].reshape(left, d, keep))
        rest, left = s[:keep, None]*y[:keep], keep
    out.append(rest.reshape(left, dims[-1], 1))
    return out


class Collapse:
    """The measurement of a state of the sector on blocks of neighbouring
    sites in random bases of definite charge"""
    def __init__(self, tables, target, mod, length):
        self.tables, self.target, self.mod = tables, target, mod
        self.length = length
        self.dims = [len(t) for t in tables]

    def _wrap(self, q): return q % self.mod if self.mod else q

    def random_start(self, rng):
        """A random configuration of the sector, each with the same
        probability, as site arrays"""
        count = [{0: 1.0}] # of the configurations of the last sites
        for t in reversed(self.tables):
            new = {}
            for q in t:
                for p, c in count[-1].items():
                    k = int(self._wrap(p + int(q)))
                    new[k] = new.get(k, 0.) + c
            top = max(new.values())
            count.append({k: c/top for k, c in new.items()})
        left, out = int(self.target), []
        for t, rest in zip(self.tables, reversed(count[:-1])):
            w = np.array([rest.get(int(self._wrap(left - int(q))), 0.)
                          for q in t])
            if not np.sum(w) > 0.: raise ValueError(
                    "METTS: no state of this chain is in the sector")
            s = int(rng.choice(len(t), p=w/np.sum(w)))
            left = int(self._wrap(left - int(t[s])))
            out.append(np.eye(len(t))[:, s].reshape(1, -1, 1))
        return out

    def blocks(self, shift):
        """The blocks [(first, last+1)] of the collapse number `shift`"""
        n, half = len(self.dims), self.length//2
        # every offset once in 2*length collapses, two in a row half a block
        # apart
        first = (shift//2 + shift%2*half) % self.length
        if self.length >= n: first = 0
        edges = sorted({0, n, *range(first, n, self.length)})
        return list(zip(edges, edges[1:]))

    def __call__(self, arrays, shift, rng):
        """The site arrays of the collapsed state. arrays has its centre on
        the first site."""
        out, env, before = [], np.ones((1, 1)), 0
        for i, j in self.blocks(shift):
            x, q = env, np.zeros(1, dtype=np.int64)
            for a, t in zip(arrays[i:j], self.tables[i:j]):
                x = np.tensordot(x, a, axes=(x.ndim - 1, 0)
                                 ).reshape(-1, a.shape[2])
                q = (q[:, None] + np.asarray(t)[None, :]).reshape(-1)
            q = self._wrap(q)
            weight = np.sum(np.abs(x)**2, axis=1)
            if j == len(arrays): # what rounding left outside of the sector
                weight = np.where(self._wrap(before + q) == self.target,
                                  weight, 0.)
            charges = np.unique(q)
            p = np.array([np.sum(weight[q == c]) for c in charges])
            c = charges[rng.choice(len(charges), p=p/np.sum(p))]
            rows = np.nonzero(q == c)[0]
            basis = _haar(len(rows), rng)
            y = basis.T @ x[rows]
            p = np.sum(np.abs(y)**2, axis=1)
            k = int(rng.choice(len(rows), p=p/np.sum(p)))
            u = np.zeros(len(q))
            u[rows] = basis[:, k]
            out += _block_arrays(u, self.dims[i:j])
            env = y[k].reshape(1, -1)/np.sqrt(p[k])
            before = int(self._wrap(before + int(c)))
        return out


def collapse_of(MB, caller):
    """The Collapse of a chain in a sector, or why it has none"""
    from ..capabilities import REFUSAL
    from ..thermalmps import _site_charges
    if MB.conserved_sector:
        tables, target, mod = _site_charges(MB, doubled=False)
        each = [_site_charges(MB, doubled=False, sector={k: v})[0]
                for k, v in MB.conserved_sector.items()]
    else:
        from ..multioperatortk.charge import chain_sites
        sites = chain_sites(MB)
        tables = [np.zeros(sites.dim(i), dtype=np.int64)
                  for i in range(1, len(MB.sites) + 1)]
        target, mod = 0, 0
    # with no charge the random bases of one site reach every state already
    length = block_length(tables, mod, each) if MB.conserved_sector else 1
    if length is None:
        raise REFUSAL(
            "%s in the conserved sector %s: the collapse measures blocks of "
            "neighbouring sites, and no block of up to %d states connects "
            "all the states of the sector; use vev(T=) or mode=\"ED\""
            % (caller, MB.conserved_sector, MAX_BLOCK))
    dims = [len(t) for t in tables]
    while length < len(dims) and max(
            np.prod(dims[i:i + length + 1], dtype=float)
            for i in range(len(dims) - length)) <= BLOCK: length += 1
    return Collapse(tables, target, mod, length)


# ------------------------------------------------------- the Markov chain

def _evolver(MB, T, step, niter, plan):
    """The function that takes the site arrays of a collapsed state to those
    of the sample e^{-H/2T}|i>, normalized, with its centre on site 1"""
    from .. import mpsinterop
    from ..imaginarytime import session_plan_kwargs
    from ..multioperatortk.staticoperator import symbolic
    from ..thermalmps import _left_gauge
    from .mettsvev import expansion_order
    s = MB._session
    s.set_sweep_params(MB.maxm, MB.nsweeps, MB.cutoff, MB.noise)
    s.set_verbose(MB.verbose)
    s.set_mpomaxm(max(MB.maxm, MB.mpomaxm))
    s.set_hamiltonian(symbolic(MB.hamiltonian).to_terms())
    kwargs = dict(dbeta_half_step=step, niter=niter,
                  gse_order=expansion_order(MB), **session_plan_kwargs(MB, plan))

    def evolve(arrays):
        wf = mpsinterop.from_arrays(MB, arrays)
        wf.cpp_handle = s.metts_evolve(wf.cpp_handle, T, **kwargs)
        out = _left_gauge(mpsinterop.export_arrays(wf))
        out[0] = out[0]/np.linalg.norm(out[0])
        return out
    return evolve


def _chain_of_samples(MB, T, nsamples, nwarmup, step, niter, plan, seed,
                      measure):
    """[measure(arrays)] over the samples of one Markov chain"""
    rng = np.random.default_rng(seed)
    collapse = collapse_of(MB, "METTS")
    evolve = _evolver(MB, T, step, niter, plan)
    state, out = collapse.random_start(rng), []
    for it in range(nwarmup + nsamples):
        phi = evolve(state)
        if it >= nwarmup: out.append(measure(phi))
        state = collapse(phi, it, rng)
    return np.array(out)


def _static(MB, terms_ops):
    """The function that measures the operators on the arrays of a sample,
    on a session of the "python" backend for every backend"""
    from ..pyitensor.chain import Chain
    from ..pyitensor.metts import local_sweep
    from ..pyitensor.mpsalgebra import inner
    helper = Chain(list(MB.sites))
    sweep = local_sweep(helper.sites, terms_ops)
    served = sweep.served if sweep is not None else ()
    ops = [None if k in served else helper._mpo(t)
           for k, t in enumerate(terms_ops)]

    def measure(arrays):
        phi = helper.mps_from_site_arrays(arrays)
        local = sweep.measure(phi) if sweep is not None else None
        return [local[k] if A is None else complex(inner(phi, A, phi))
                for k, A in enumerate(ops)]
    return measure


def _dynamical(MB, terms_a, terms_b, nt, dt, cutoff, maxdim, niter):
    """The function that gives <phi|e^{iHt} A e^{-iHt} B|phi> on the times of
    a sample, from two states evolved on a copy with no sector"""
    from .. import mpsinterop, mps
    from ..multioperatortk.charge import chain_sites
    from ..multioperatortk.staticoperator import symbolic
    from ..pyitensor.metts import GSE_CUTOFF, GSE_STEPS
    from ..timedependent import bonds_below_full
    from .mettsvev import expansion_order
    free = MB.clone()
    free.set_conserved_sector()
    s = free._session
    maxm = int(MB.maxm if maxdim is None else maxdim)
    s.set_sweep_params(maxm, MB.nsweeps,
                       MB.cutoff if cutoff is None else float(cutoff), 0.)
    s.set_verbose(MB.verbose)
    s.set_mpomaxm(max(maxm, MB.mpomaxm))
    order = expansion_order(MB)
    H0 = symbolic(MB.hamiltonian)
    dims = [chain_sites(MB).dim(i) for i in range(1, len(MB.sites) + 1)]
    # a sample that B annihilates is zero up to the rounding of its terms
    zero = 1e-13*sum(abs(c) for c, _ in terms_b)

    def norm(h): return float(np.sqrt(abs(complex(s.overlap(h, h)))))

    def measure(arrays):
        phi = mpsinterop.from_arrays(free, arrays).cpp_handle
        # the energy of the sample is taken out of H, a phase that is the
        # same for both states
        e = complex(s.overlap_aMb(phi, H0.to_terms(), phi)).real
        H = s.build_operator((H0 - e).to_terms())
        v, w = s.apply_operator(terms_b, phi), phi
        size = norm(v)
        if not size > zero: return np.zeros(nt, dtype=complex)
        v = s.scale_mps(v, 1./size)
        out = []
        for k in range(nt):
            out.append(size*complex(s.overlap_aMb(w, terms_a, v)))
            if k == nt - 1: break
            new = []
            for x in (v, w):
                if k < GSE_STEPS and order > 1:
                    links = [a.shape[2] for a in mpsinterop.export_arrays(
                        mps.MPS(free, cpp_handle=x))[:-1]]
                    if bonds_below_full(dims, links, maxm):
                        x = s.global_subspace_expand(H, x, order, GSE_CUTOFF,
                                                     maxm)
                x = s.tdvp_step(H, x, dt, 2, niter)
                new.append(s.scale_mps(x, 1./norm(x)))
            v, w = new
        return np.array(out)
    return measure


def _run(task):
    """The samples of one Markov chain, [sample][entry]"""
    MB, what, args, chain_args, nsamples, seed = task
    measure = {"static": _static, "dynamical": _dynamical}[what](MB, *args)
    T, nwarmup, step, niter, plan = chain_args
    return _chain_of_samples(MB, T, nsamples, nwarmup, step, niter, plan,
                             seed, measure)


def sample(MB, what, args, T, nsamples, nwarmup, step, niter, plan, seed,
           njobs):
    """(means, stderrs) of the entries that a sample measures, over njobs
    Markov chains"""
    chain_args = (T, nwarmup, step, niter, plan)
    base, extra = divmod(nsamples, njobs)
    sizes = [base + (k < extra) for k in range(njobs) if base + (k < extra)]
    if len(sizes) == 1:
        chains = [_run((MB, what, args, chain_args, nsamples, seed))]
    else:
        bare = MB._same_attributes() # the state of the chain is not needed
        bare._reset_dmrg_state()
        seeds = np.random.SeedSequence(seed).generate_state(
            len(sizes), dtype=np.uint64)
        tasks = [(bare, what, args, chain_args, int(n), int(x >> np.uint64(1)))
                 for n, x in zip(sizes, seeds)]
        with multiprocessing.get_context("spawn").Pool(len(sizes)) as pool:
            chains = pool.map(_run, tasks)
    return np.mean(np.concatenate(chains), axis=0), errors_of(chains)


def errors_of(chains):
    """The standard error of the mean of each entry over the samples
    [sample][entry] of some Markov chains, with the correlation of samples in
    a row: std*sqrt(2 tau/N), and 2 tau = 1 + 2 sum_k rho(k) summed over pairs
    of lags as long as they are positive (Geyer's initial sequence), never
    below 1"""
    x = np.concatenate(chains)
    n = len(x)
    if n < 2: return np.zeros(x.shape[1])
    dev = [c - np.mean(x, axis=0) for c in chains]
    power = sum(np.sum(np.abs(d)**2, axis=0) for d in dev)

    def rho(k):
        pairs = sum(max(len(d) - k, 0) for d in dev)
        if not pairs: return np.zeros(x.shape[1])
        return sum(np.sum((np.conj(d[:-k])*d[k:]).real, axis=0) for d in dev
                   if len(d) > k)/np.where(power > 0., power, 1.)*n/pairs

    two_tau, on = -1.0, np.ones(x.shape[1], dtype=bool)
    for k in range(0, max(len(d) for d in dev)//2, 2):
        pair = (1. if k == 0 else rho(k)) + rho(k + 1)
        on = on & (pair > 0.)
        if not np.any(on): break
        two_tau = two_tau + 2*np.where(on, pair, 0.)
    return np.std(x, axis=0, ddof=1)*np.sqrt(np.maximum(two_tau, 1.)/n)


def own_collapse(MB, basis_ops):
    """Whether the samples of a chain with no sector take the collapse of this
    file: no basis_ops= is given and the sites have no Sz and Sx that would
    do, as fermions, bosons and clock sites"""
    from .mettsvev import _matrix, _site_types
    if basis_ops is not None or MB.itensor_version not in (3, "python") \
            or hasattr(MB, "_thermal_chain"): return False
    types = _site_types(MB)
    return types is not None and any(
        "Nf" in t.qn_names() or _matrix(t, "Sz") is None
        or _matrix(t, "Sx") is None for t in types)


def check(MB, basis_ops, caller):
    """Refuse what the collapse of a sector cannot take"""
    from ..groundstate import require_hamiltonian
    from ..capabilities import REFUSAL
    require_hamiltonian(MB)
    if MB.itensor_version not in (3, "python"):
        raise REFUSAL("%s in a conserved sector runs on itensor_version=3 and "
                      "\"python\" (got %r); use vev(T=)"
                      % (caller, MB.itensor_version))
    if hasattr(MB, "_thermal_chain"): # a Spinon_Chain
        raise REFUSAL("%s in a conserved sector samples the whole space of "
                      "the sector, and the thermal average of a Spinon_Chain "
                      "is on one particle per site; use vev(T=)" % caller)
    MB.get_mode(mode="DMRG") # a sector that the sites do not carry
    if basis_ops is not None:
        raise ValueError("%s: in a conserved sector the collapse draws its "
                         "own bases, on blocks of neighbouring sites; leave "
                         "basis_ops out" % caller)
    if not MB.is_hermitian(MB.hamiltonian):
        raise ValueError("%s: the Hamiltonian is not Hermitian, and METTS "
                         "samples the thermal state of a Hermitian "
                         "Hamiltonian only" % caller)
