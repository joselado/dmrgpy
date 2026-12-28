import numpy as np

def get_full_SS_correlator(sc,i=0,j=None,T=0.,**kwargs):
    """(es, 1/3 sum_a S^{aa}_ij(w)) for a = x, y, z, what an unpolarized
    measurement sees: averaged over a degenerate ground level
    (groundlevel.py), or in the thermal state with T>0. The keywords, and the
    default mode, are those of get_dynamical_correlator."""
    if j is None: j = i # overwrite
    for k in (i,j):
        if any(type(S[k]) in (int,float) for S in (sc.Sx,sc.Sy,sc.Sz)):
            raise ValueError("get_full_SS_correlator: the site %s has no spin"
                    % (k,))
    # one grid for the three components: in a sector Sx and Sy take another
    # route than Sz, with another default
    kwargs.setdefault("es",np.linspace(-1.,10,400))
    if T!=0.: kwargs["T"] = T
    else: kwargs["manifold"] = True
    out = [sc.get_dynamical_correlator(name=(S[i],S[j]),**kwargs)
           for S in (sc.Sx,sc.Sy,sc.Sz)]
    return out[0][0],sum(y for (es,y) in out)/3
