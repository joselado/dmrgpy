"""The keywords of get_dynamical_correlator that change what a submode is
asked for, tried on every submode at T=0 for a Hermitian chain of 4 spins:
what is taken, what raises, and from which function. Run as survey.py:

    python3 docs/method_resolver_plan/modifiers.py out.json ED|python|v3
"""
import inspect
import json
import sys
import warnings

import numpy as np

import survey


def cases(sc, mode):
    wf = sc.get_gs(mode=mode)
    return dict(wf0=dict(wf0=wf), manifold=dict(manifold=True),
                dex=dict(dex=1e-3), return_poles=dict(return_poles=True),
                kernel=dict(kernel="jackson"), nex=dict(nex=4),
                nkry=dict(nkry=6), misspelled=dict(detla=0.1))


def main(path, solver):
    mode, out = "ED" if solver == "ED" else "DMRG", []
    own = ("ED", "INV") if solver == "ED" else ()
    for submode in survey.dynamics.SUBMODES + own:
        sc = survey.chain(solver, True, False)
        base = dict(name=(sc.Sz[0], sc.Sz[0]), es=survey.ES[1:3], mode=mode,
                    submode=submode)
        if submode != "maxent":
            base["delta"] = survey.DELTA
        if submode in ("TD", "TDZ"):
            base["dt"] = 0.2
        if submode == "ROOTN":
            base.update(N=2, nkry=6)
        for key, extra in cases(sc, mode).items():
            rec = dict(solver=solver, submode=submode, key=key)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    y = sc.get_dynamical_correlator(**dict(base, **extra))
                    rec.update(status="ok", returned=len(y))
                except Exception as e:
                    tb = inspect.trace()[-1]
                    rec.update(status=type(e).__name__, message=str(e)[:200],
                               where=tb.filename.rsplit("/dmrgpy/", 1)[-1]
                               + ":" + tb.function)
            out.append(rec)
    with open(path, "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main(*sys.argv[1:3])
