"""Independent METTS Markov chains in parallel processes, for the C++ session
of itensor_version=3.

A session does not go to another process, but the chain that holds it does
(Many_Body_Chain.__getstate__), and builds a new one there. The statistics of
the chains are pooled as on "python" (pyitensor/metts.py)."""
import multiprocessing

import numpy as np

from ..multioperatortk.staticoperator import symbolic


def session_run(MB, method, nsamples, seed, args, kwargs):
    """(result, refused): MB._session.method(...) with the parameters of the
    chain, and the number of subspace expansions that its certificate
    refused. args holds the positional arguments, with None at the places of
    nsamples and of the seed, in this order."""
    s = MB._session
    s.set_sweep_params(MB.maxm, MB.nsweeps, MB.cutoff, MB.noise)
    s.set_verbose(MB.verbose)
    s.set_mpomaxm(max(MB.maxm, MB.mpomaxm))
    s.set_hamiltonian(symbolic(MB.hamiltonian).to_terms())
    fill = iter((nsamples, seed))
    args = [next(fill) if a is None else a for a in args]
    out = getattr(s, method)(*args, **kwargs)
    take = getattr(s, "take_gse_rejections", None)
    return out, 0 if take is None else take()


def _worker(task):
    return session_run(*task)


def run(MB, method, nsamples, seed, args, kwargs, njobs):
    """(means, stderrs) of nsamples samples over njobs Markov chains, each
    with its own warmup and its own seed."""
    from ..pyitensor.metts import (_pool_chain_results,
                                   _pool_chain_results_dynamical)
    base, extra = divmod(nsamples, njobs)
    sizes = [base + (k < extra) for k in range(njobs) if base + (k < extra)]
    if len(sizes) == 1:
        out, refused = session_run(MB, method, nsamples, seed, args, kwargs)
    else:
        bare = MB._same_attributes()   # the state of the chain is not needed
        bare._reset_dmrg_state()
        seeds = np.random.SeedSequence(seed).generate_state(
            len(sizes), dtype=np.uint64)
        tasks = [(bare, method, int(n), int(x >> np.uint64(1)), args, kwargs)
                 for n, x in zip(sizes, seeds)]
        # 'spawn' as on "python": a fork copies the threads of the BLAS
        with multiprocessing.get_context("spawn").Pool(len(sizes)) as pool:
            results = pool.map(_worker, tasks)
        refused = sum(r for _, r in results)
        triples = [(m, e, n) for ((m, e), _), n in zip(results, sizes)]
        out = (_pool_chain_results(triples, len(triples[0][0]))
               if method == "metts_vev" else
               _pool_chain_results_dynamical(triples, len(triples[0][0])))
    if refused:
        import warnings
        from ..pyitensor.gse import ExpansionWarning, expansion_message
        warnings.warn(expansion_message("METTS"), ExpansionWarning,
                      stacklevel=4)
    return out
