"""The table of README section 7: each cut against the full flow, run from
the folder that holds ref/ and cut/ (run_ll.py writes them)."""
import glob, json, sys, numpy as np
for T in ("0", "1"):
    try:
        r = np.load("ref/full_T%s.npz" % T)
    except FileNotFoundError:
        r = None
    if r is not None:
        ri = json.loads(str(r["info"]))
        print("T=%s full: %.0f s, dIdV(0)=%.4f, peak %.4f, max_coupling %.3f, warnings %s" % (
            T, r["seconds"], r["dIdV"][20], np.nanmax(r["dIdV"]), ri["max_coupling"], json.loads(str(r["warnings"]))))
    for c in ("0.5", "0.75", "1.0", "1.5"):
        try:
            d = np.load("cut/cut%s_T%s.npz" % (c, T))
        except FileNotFoundError:
            continue
        i = json.loads(str(d["info"]))
        if "cut_error_first_order" not in i: # the runs before the growth factor
            i["cut_error"] *= max(1., i["max_coupling"]/0.15)
        line = "T=%s cut %4s kept %3d  %6.0f s  scaled cert %.2e  weight %.2e  dIdV(0)=%.4f" % (
            T, c, i["n_kept"], d["seconds"], i["cut_error"], i["cut_weight"], d["dIdV"][20])
        if r is not None:
            peak = np.nanmax(np.abs(r["dIdV"]))
            dd = np.abs(d["dIdV"] - r["dIdV"])
            line += "  true max %.2e  at 0 %.2e  ratio true/cert %.2f" % (
                np.nanmax(dd)/peak, dd[20]/peak, np.nanmax(dd)/peak/max(i["cut_error"], 1e-300))
        print(line)
