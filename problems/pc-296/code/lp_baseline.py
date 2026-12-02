"""LP baselines: smallest distance-to-ray (as defined in search.py) over (a) Sigma_4 restricted to
the Ingleton cone (all 6 Ingleton instances >= 0; equals the 4-party stabilizer cone by LMRW 2013)
and (b) the cone of the 36 realized extreme rays. Usage: python3 lp_baseline.py"""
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
here = os.path.dirname(os.path.abspath(__file__))
rays = json.load(open(os.path.join(here, "rays_n4.json")))
for name, r in (("rayI", RAY_I), ("rayII", RAY_II)):
    a = rows[np.abs(rows @ r) < 1e-12].sum(axis=0)
    A_ub = -np.vstack([rows, ing])
    res = linprog(a, A_ub=A_ub, b_ub=np.zeros(len(A_ub)), A_eq=np.ones((1, 15)), b_eq=[1],
                  bounds=[(0, None)] * 15, method="highs")
    # realized rays: classes 1-6 of the S5 classification (those with Ingleton >= 0 on all members)
    best = None
    for cl in rays["classes_Sn"]:
        for m in cl["members"]:
            v = np.array(m, float)
            if (ing @ v).min() >= 0:
                d = a @ v / v.sum()
                best = d if best is None or d < best else best
    print(f"{name}: LP min over Ingleton cone = {res.fun:.6f};  min over realized extreme rays = {best:.6f}")

# BCWW candidate (4.6): maximum of its left side over the Ingleton cone and over Sigma_4 (sum S = 1)
from qentropy import BCWW46  # noqa: E402
for label, A in (("Sigma_4 with all Ingleton", np.vstack([rows, ing])), ("Sigma_4", rows)):
    res = linprog(-BCWW46, A_ub=-A, b_ub=np.zeros(len(A)), A_eq=np.ones((1, 15)), b_eq=[1],
                  bounds=[(0, None)] * 15, method="highs")
    print(f"max of (4.6) LHS over {label} (sum S = 1): {-res.fun:.6f}")
