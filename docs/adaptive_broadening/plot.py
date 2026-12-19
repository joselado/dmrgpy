"""The figure of phase 0 (docs/adaptive_broadening_plan.md), from
phase0.npz only: fixed against adaptive broadening on the resonant level
and on the gap edge of a classical spin, the scan in alpha, and the jump
of the Wilson chain at z = 0+. Writes phase0.png next to this file."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(HERE, "phase0.npz"))
fig, ax = plt.subplots(2, 3, figsize=(14, 8))
x = (d["rl_pw"] + 0.05)/1e-3
for a, key, title in ((ax[0, 0], "rl_2.5_4_zp", "Lambda = 2.5, nz = 4"),
                      (ax[0, 1], "rl_2_8_zp", "Lambda = 2, nz = 8")):
    a.plot(x, d["rl_pw_exact"], "k", lw=2, label="continuum")
    for rule, c in (("fixed", "C0"), ("plan", "C3")):
        a.plot(x, d[key + "_peak_" + rule], c, label="%s, rms %.3f"
               % ("fixed" if rule == "fixed" else "adaptive", d[key + "_rms_" + rule]))
    a.axvspan(-6, 6, color="0.9", zorder=0)
    a.set(xlabel="(w - eps_d)/Gamma", ylabel="A_d(w)", title="resonant level, zp, alpha = 1, " + title)
    a.legend(fontsize=8)
al = d["alphas"]
for key, m in (("rl_2.5_4_zp", "o"), ("rl_2_4_zp", "s"), ("rl_2_8_zp", "^"),
               ("rl_2_16_zp", "D")):
    lab = key[3:].replace("_zp", "").replace("_", ", nz=")
    ax[0, 2].plot(al, d[key + "_scan_rms_fixed"], "C0" + m + "-", label="fixed, L=" + lab)
    ax[0, 2].plot(al, d[key + "_scan_rms_plan"], "C3" + m + "-", label="adaptive, L=" + lab)
    if key in ("rl_2_8_zp", "rl_2_16_zp"):
        ax[0, 2].plot(al, d[key + "_scan_rms_bare"], "C2" + m + ":",
                      label="no floors, L=" + lab)
    ax[1, 2].plot(al, np.abs(d[key + "_scan_tv_plan"]), "C3" + m + "-", label="adaptive, L=" + lab)
    ax[1, 2].plot(al, np.abs(d[key + "_scan_tv_fixed"]), "C0" + m + "--", label="fixed, L=" + lab)
ax[0, 2].set(xlabel="alpha = b nz/ln(Lambda)", ylabel="relative rms within 6 Gamma", title="resonant level, scan in alpha")
ax[0, 2].legend(fontsize=7)
ax[1, 2].set(xlabel="alpha", ylabel="|total variation of ln A / continuum - 1|", yscale="log",
             title="comb and spikes over 1e-4 < |w| < 0.5")
ax[1, 2].legend(fontsize=7)
xi = d["ge_xi"]/1e-3
for rule, c in (("fixed", "C0"), ("plan", "C3")):
    ax[1, 0].semilogx(xi, d["ge_mean_4_ratio_" + rule], c, label="%s, edge %.3f"
                      % ("fixed" if rule == "fixed" else "adaptive", d["ge_mean_4_edge_" + rule]))
ax[1, 0].axhline(np.exp(1.5*0.4**2), color="k", ls=":", label="exp(3 b^2/2)")
ax[1, 0].set(xlabel="xi/Delta", ylabel="A/A_Shiba", title="gap edge, classical spin, b = 0.4, nz = 4")
ax[1, 0].legend(fontsize=8)
n = np.arange((d["st_zp_flat_jump"].shape[1] - 1)//2) # the bonds, after the n energies
for i, c in ((0, "C0"), (3, "C1"), (6, "C2")):
    ax[1, 1].semilogy(n, d["st_zp_flat_jump"][i][-len(n):], c + "-",
                      label="z = %.0e above 0" % d["st_d"][i])
    ax[1, 1].semilogy(n, d["st_zp_flat_cont"][i][-len(n):], c + "--",
                      label="z = 1 - %.0e" % d["st_d"][i])
ax[1, 1].set(xlabel="bond n", ylabel="|t_n(z) - t_n(0)|/t_n", title="the chain at z = 0: zp, flat band, Lambda = 2")
ax[1, 1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "phase0.png"), dpi=110)
