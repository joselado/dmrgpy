"""Write cases.md from the files of survey.py.

    python3 docs/method_resolver_plan/tabulate.py OUTPUT_FOLDER > docs/method_resolver_plan/cases.md
"""
import glob
import json
import os
import sys

SECTORS = ("none", "keeps", "changes")
# the function that computes the curve -> its name in the tables; the first
# one of this list found in the route is the one that is written
KERNELS = [
    ("sectordc:dynamical_correlator", "SECTOR"),
    ("sectorpair:lowest_states", "EX per sector"),
    ("sectorpair:_nh_ex", "EX per sector, L and R"),
    ("dcex:thermal_correlator", "EX, thermal"),
    ("dcex:dynamical_correlator", "EX"),
    ("nonhermitian/kpm:charged_correlator", "NH-KPM"),
    ("nonhermitian/kpm:dynamical_correlator_nhkpm", "NH-KPM"),
    ("nonhermitian/kpm:dynamical_correlator_nhkpm_ed", "NH-KPM"),
    ("kpmsector:dynamical_correlator", "KPM per sector"),
    ("kpmdmrg:get_dynamical_correlator", "KPM"),
    ("edtk/dynamics:dynamical_correlator_kpm", "KPM"),
    ("edtk/thermaldynamics:_kpm", "KPM"),
    ("tdz:dynamical_correlator_tdz", "TDZ"),
    ("timedependent:dynamical_correlator", "TD"),
    ("rootndmrg:dynamical_correlator", "ROOTN"),
    ("edtk/dynamics:dynamical_correlator_rootn", "ROOTN"),
    ("edtk/thermaldynamics:_rootn", "ROOTN"),
    ("taskdmrg:dynamical_correlator", "TASK"),
    ("distribution:dynamical_correlator_positive_defined", "maxent"),
    ("cvm:dynamical_correlator_analytic_continuation", "CVMimag"),
    ("cvmexplicit:dynamical_correlator", "sweeps"),
    ("nonhermitian/dynamics:dynamical_correlator_of_state", "resolvent"),
    ("edtk/dynamics:dynamical_correlator_inv", "resolvent"),
    ("edtk/dynamics:dynamical_correlator_ED", "sum"),
    ("edtk/dynamics:dynamical_correlator_finite_T", "sum"),
    ("sectorpair:_lehmann_ed", "sum"),
    ("edtk/nhthermal:state_correlator", "sum"),
    ("edtk/nhthermal:correlator", "NH sum"),
    ("thermalmps:nh_correlator", "NH-KPM"),
    # ROOTN of ED at T>0 when its own kernel is inside the ensemble
    ("edtk/thermaldynamics:correlator", "ROOTN"),
]


def cell(x):
    if x["status"] != "ok":
        return x["status"].replace("NotImplementedError", "refused")
    names = [n for f, n in KERNELS if f in x["route"]]
    if not names:
        return "?" + x["route"][-1]
    name, asked = names[0], x["submode"]
    if name == "EX" and any("is used instead" in w for w in x["warnings"]):
        name = names[1] # nex takes every level, whose sum is the resolvent
    if name == "NH sum" and asked == "KPM":
        name = "NH-KPM"
    elif name == "NH sum":
        name = "sum"
    marks = ""
    if "sectorpair:without_sector" in x["route"]:
        marks += "s"
    if "thermalmps:thermal_correlator" in x["route"] and not \
            name.startswith("EX"): # EX sums states of the chain itself
        marks += "t"
    if any("is used instead" in w for w in x["warnings"]):
        marks += "w"
    marks += {"dict": "i", "ignored": "n"}.get(x.get("info"), "")
    return name + (" (%s)" % marks if marks else "")


def main(folder):
    R = {}
    for f in glob.glob(os.path.join(folder, "*.json")):
        for x in json.load(open(f)):
            R[x["solver"], x["hermitian"], x["T"], x["sector"],
              x["submode"]] = cell(x)
    subs = list(dict.fromkeys(k[4] for k in R))
    order = [None, "KPM", "TD", "TDZ", "CVM", "CVM_explicit", "CVMimag",
             "ROOTN", "EX", "SECTOR", "TASK", "maxent", "ED", "INV"]
    assert set(subs) == set(order)
    print(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "cases_head.md")).read())
    differ = [k for k in R if k[0] == "python" and R[k] != R[("v3",) + k[1:]]]
    for solver, title in (("python", "DMRG"), ("ED", "ED")):
        for T in (0., 0.5):
            for h in (True, False):
                print("## %s, %s, %s\n" % (title, "T = 0" if T == 0. else
                      "T > 0", "Hermitian H" if h else "non-Hermitian H"))
                print("| submode | no sector | sector, pair keeps the charge "
                      "| sector, pair changes the charge |\n|---|---|---|---|")
                for s in order:
                    print("| %s | %s |" % ("default" if s is None else
                          "`%s`" % s, " | ".join(R[solver, h, T, c, s]
                                                 for c in SECTORS)))
                print()
    print("v3 and `\"python\"` take the same route in %d of %d cases.%s"
          % (len(R)//3 - len(differ), len(R)//3, "" if not differ else
             " They differ in: " + "; ".join("%s, %s, T=%g, %s: %s against %s"
             % (k[4], "H" if k[1] else "NH", k[2], k[3], R[k],
                R[("v3",) + k[1:]]) for k in differ)))


if __name__ == "__main__":
    main(sys.argv[1])
