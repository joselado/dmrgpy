"""The number of decisions of the dispatch of get_dynamical_correlator, for the
rule of docs/method_resolver_plan.md: python3 count.py [root of a checkout].

old: what is left of the 11 functions that decided before. resolver: the module
resolver.py. new: the functions that steps 2 and 3 added. files: every function
of the files that the pilot touches, where nothing can hide."""
import ast
import os
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__))))
OLD = {"manybodychain.py": ["get_dynamical_correlator"],
       "dynamics.py": ["get_dynamical_correlator", "several_correlators"],
       "edtk/dynamics.py": ["get_dynamical_correlator"],
       "nonhermitian/dynamics.py": ["resolvent_route"],
       "thermalmps.py": ["thermal_correlator"],
       "sectorpair.py": ["correlator", "thermal_ed", "dense_resolvent"],
       "edtk/thermaldynamics.py": ["correlator", "check_submode"]}
NEW = {"edtk/dynamics.py": ["_not_the_lowest", "_measured", "kpm_of_state",
                            "nhkpm_of_state", "inverse_of_state",
                            "resolvent_of_state", "nh_resolvent_of_state",
                            "rootn_of_state", "time_of_state",
                            "contour_of_state", "sum_of_level",
                            "sum_of_state", "nh_sum_of_state",
                            "excited_of_state", "thermal_sum",
                            "thermal_excited"],
       "sectorpair.py": ["nh_thermal_ed"], "sectordc.py": ["correlator_on"]}
FILES = sorted(set(OLD) | set(NEW) | {"resolver.py", "kpmsector.py",
                                      "dynamicstk/groundlevel.py",
                                      "fermionchain.py", "edtk/edchain.py"})


def tree(path):
    path = os.path.join(ROOT, "src", "dmrgpy", path)
    return ast.parse(open(path, encoding="utf-8").read()) \
        if os.path.exists(path) else ast.parse("")


def functions(table):
    return [n for path, names in table.items() for n in ast.walk(tree(path))
            if isinstance(n, ast.FunctionDef) and n.name in names]


def show(label, nodes):
    every = [x for n in nodes for x in ast.walk(n)]
    ifs = sum(isinstance(x, (ast.If, ast.IfExp)) for x in every)
    joined = sum(len(x.values) - 1 for x in every if isinstance(x, ast.BoolOp))
    print("%-9s %4d if %4d and/or %5d both" % (label, ifs, joined,
                                               ifs + joined))


if __name__ == "__main__":
    show("old", functions(OLD))
    show("resolver", [tree("resolver.py")])
    show("new", functions(NEW))
    show("all three", functions(OLD) + [tree("resolver.py")] + functions(NEW))
    show("files", [tree(p) for p in FILES])
