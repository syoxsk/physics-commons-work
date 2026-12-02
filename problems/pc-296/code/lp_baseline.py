"""LP baselines: smallest distance-to-ray (as defined in search.py) over
(a) Sigma_4 with the 6 Ingleton instances on A,B,C,D (a cone that CONTAINS the stabilizer cone),
(b) Sigma_4 with all 30 Ingleton instances of the purified 5-party picture (the 4-party stabilizer
    cone: LMRW 2013, Theorem 13, "the Ingleton inequality (and all its permutations)"),
(c) the cone of the 36 realized extreme rays of Sigma_4;
and the maximum of the BCWW (4.6) left side over these cones. Usage: python3 lp_baseline.py"""
import itertools
import json
import os

import numpy as np
from scipy.optimize import linprog

from qentropy import NAMES, RAY_I, RAY_II, all_basic_rows, mi

rows = all_basic_rows()
ing = []
for a, b in itertools.combinations("ABCD", 2):
    c, d = [x for x in "ABCD" if x not in (a, b)]
    ing.append(mi(a, b, c) + mi(a, b, d) + mi(c, d) - mi(a, b))
ing = np.array(ing)


def _c5(sub):
    """4-party coefficient vector of S(sub) for a pure state on ABCDE (E = purifier)."""
    sub = set(sub)
    c = np.zeros(15)
    if not sub or len(sub) == 5:
        return c
    if "E" in sub:
        sub = set("ABCD") - (sub - {"E"})
    if sub:
        c[NAMES.index("".join(sorted(sub)))] += 1
    return c


def _mi5(X, Y, Z=""):
    return _c5(X + Z) + _c5(Y + Z) - _c5(X + Y + Z) - _c5(Z)


ing30 = []
for four in itertools.combinations("ABCDE", 4):
    for a, b in itertools.combinations(four, 2):
        c, d = [x for x in four if x not in (a, b)]
        ing30.append(_mi5(a, b, c) + _mi5(a, b, d) + _mi5(c, d) - _mi5(a, b))
ing30 = np.unique(np.round(np.array(ing30), 9), axis=0)
assert len(ing30) == 30
here = os.path.dirname(os.path.abspath(__file__))
rays = json.load(open(os.path.join(here, "rays_n4.json")))
for name, r in (("rayI", RAY_I), ("rayII", RAY_II)):
    a = rows[np.abs(rows @ r) < 1e-12].sum(axis=0)
    A_ub = -np.vstack([rows, ing])
    res = linprog(a, A_ub=A_ub, b_ub=np.zeros(len(A_ub)), A_eq=np.ones((1, 15)), b_eq=[1],
                  bounds=[(0, None)] * 15, method="highs")
    A30 = -np.vstack([rows, ing30])
    res30 = linprog(a, A_ub=A30, b_ub=np.zeros(len(A30)), A_eq=np.ones((1, 15)), b_eq=[1],
                    bounds=[(0, None)] * 15, method="highs")
    # realized rays: classes 1-6 of the S5 classification (those with Ingleton >= 0 on all members)
    best = None
    for cl in rays["classes_Sn"]:
        for m in cl["members"]:
            v = np.array(m, float)
            if (ing @ v).min() >= 0:
                d = a @ v / v.sum()
                best = d if best is None or d < best else best
    print(f"{name}: LP min over Sigma_4 + 6 Ingleton = {res.fun:.6f}; over Sigma_4 + 30 Ingleton (stabilizer cone) = "
          f"{res30.fun:.6f}; over the realized extreme rays = {best:.6f}")

# BCWW candidate (4.6): maximum of its left side over the Ingleton cone and over Sigma_4 (sum S = 1)
from qentropy import BCWW46  # noqa: E402
for label, A in (("Sigma_4 + 6 Ingleton", np.vstack([rows, ing])),
                 ("Sigma_4 + 30 Ingleton (stabilizer cone)", np.vstack([rows, ing30])), ("Sigma_4", rows)):
    res = linprog(-BCWW46, A_ub=-A, b_ub=np.zeros(len(A)), A_eq=np.ones((1, 15)), b_eq=[1],
                  bounds=[(0, None)] * 15, method="highs")
    print(f"max of (4.6) LHS over {label} (sum S = 1): {-res.fun:.6f}")
