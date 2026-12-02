"""Optimize 5-party pure states for entropy-vector objectives (PC-296, Step B).

Objectives (all functions of the 4-party entropy vector s, maximized):
  ingleton   : -Ingleton(s) / sum(s)                       (> 0 means Ingleton violated)
  lw         : LW_GAIN(s) / (LW_CONSTRAINTS(s) + delta)     Linden-Winter trade-off ratio
  cosI/cosII : cosine of the angle between s and ray I / ray II (not informative; kept for the log)
  rayI/rayII : minus the distance to the ray (summed slack of the SSA/WM rows tight on the ray / sum(s))
  zy         : ZhangYeung(s) / sum(s)                       (> 0 would violate quantum Zhang-Yeung)
  zyratio    : 2I(C;D) / [I(A;B)+I(A;CD)+3I(C;D|A)+I(C;D|B)+delta]  (> 1 would violate Zhang-Yeung)
  bcww46     : BCWW(4.6)(s) / sum(s)                        (> 0 violates the candidate (4.6))

Usage: python3 search.py OBJ d_A d_B d_C d_D d_E RESTARTS SEED OUT.json [maxiter]
Environment: LW_DELTA (delta, default 1e-9); INIT_FROM (result json with the same dims) and
INIT_NOISE for structured starting points.
For every optimum the minimum over all 150 SSA/WM rows is recorded as "basic_min" (it is reported,
not enforced; values below about -1e-9 would indicate a numerical problem).
L-BFGS-B tolerances: ftol 1e-16, gtol 1e-11 (since 2026-12-02 21:40; earlier runs used scipy's
defaults and are under-converged, see log.md).
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import minimize

from qentropy import (BCWW46, INGLETON, LW_CONSTRAINTS, LW_GAIN, RAY_I, RAY_II, ZY,
                      Purified, all_basic_rows, mi)

import os
DELTA = float(os.environ.get("LW_DELTA", "1e-9"))


def objective(name):
    """Return f(s) -> (value, df/ds)."""
    if name == "ingleton":
        def f(s):
            t = s.sum()
            return -INGLETON @ s / t, -INGLETON / t + (INGLETON @ s) / t**2 * np.ones(15)
    elif name == "lw":
        def f(s):
            den = LW_CONSTRAINTS @ s + DELTA
            num = LW_GAIN @ s
            return num / den, LW_GAIN / den - num / den**2 * LW_CONSTRAINTS
    elif name in ("cosI", "cosII"):
        r = (RAY_I if name == "cosI" else RAY_II)
        r = r / np.linalg.norm(r)
        def f(s):
            n = np.linalg.norm(s)
            v = r @ s / n
            return v, r / n - v * s / n**2
    elif name in ("rayI", "rayII"):
        # homogeneous distance to the ray: sum of the slacks of the SSA/WM rows that are tight on
        # the ray, divided by sum(s). It is 0 exactly when s lies on the ray (s in Sigma_4).
        r = RAY_I if name == "rayI" else RAY_II
        rows = all_basic_rows()
        a = rows[np.abs(rows @ r) < 1e-12].sum(axis=0)
        def f(s):
            t = s.sum()
            return -(a @ s) / t, -(a / t - (a @ s) / t**2 * np.ones(15))
    elif name == "zyratio":
        # 2 I(C;D) / [I(A;B) + I(A;CD) + 3 I(C;D|A) + I(C;D|B) + delta]; > 1 means a ZY violation.
        # Unlike ZY/sum(S), this is not maximized by trivial states where both sides vanish.
        num_c = 2 * mi("C", "D")
        den_c = mi("A", "B") + mi("A", "CD") + 3 * mi("C", "D", "A") + mi("C", "D", "B")
        def f(s):
            den = den_c @ s + DELTA
            num = num_c @ s
            return num / den, num_c / den - num / den**2 * den_c
    elif name in ("zy", "bcww46"):
        a = ZY if name == "zy" else BCWW46
        def f(s):
            t = s.sum()
            return a @ s / t, a / t - (a @ s) / t**2 * np.ones(15)
    else:
        raise ValueError(name)
    return f


def run(obj, dims, restarts, seed, maxiter=3000):
    P = Purified(dims)
    f = objective(obj)
    rows = all_basic_rows()
    rng = np.random.default_rng(seed)

    def fun(x):
        s, G = P.entropies(x, grad=True)
        v, c = f(s)
        g = np.zeros(P.D, dtype=complex)
        for k in range(15):
            g += c[k] * G[k]
        return -v, -P._to_x_grad(x, g)

    results = []
    t0 = time.time()
    init_x = None
    if os.environ.get("INIT_FROM"):
        # structured start: a stored optimum (same dims) plus Gaussian noise of relative size INIT_NOISE
        init_x = np.array(json.load(open(os.environ["INIT_FROM"]))["best"]["x"])
        noise = float(os.environ.get("INIT_NOISE", "0.1"))
    for r in range(restarts):
        if init_x is not None and len(init_x) == 2 * P.D:
            x0 = init_x / np.linalg.norm(init_x) + noise * rng.standard_normal(2 * P.D) / np.sqrt(2 * P.D)
        else:
            x0 = P.random_x(rng)
        res = minimize(fun, x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxfun": 4 * maxiter, "ftol": 1e-16, "gtol": 1e-11})
        s = P.entropies(res.x)
        v, _ = f(s)
        basic_min = float((rows @ s).min())
        results.append({"restart": r, "value": float(v), "s": s.tolist(), "basic_min": basic_min,
                        "x": res.x.tolist(),
                        "nit": int(res.nit), "lw_gain": float(LW_GAIN @ s),
                        "lw_constraints": float(LW_CONSTRAINTS @ s), "ingleton": float(INGLETON @ s)})
    best = max(results, key=lambda d: d["value"])
    return {"objective": obj, "dims": list(dims), "restarts": restarts, "seed": seed,
            "seconds": time.time() - t0, "best": best,
            "values": sorted((d["value"] for d in results), reverse=True),
            "min_basic_over_all": min(d["basic_min"] for d in results),
            "all": [{k: v for k, v in d.items() if k != "x"} for d in results]}


if __name__ == "__main__":
    obj = sys.argv[1]
    dims = tuple(int(a) for a in sys.argv[2:7])
    restarts, seed, out = int(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
    maxiter = int(sys.argv[10]) if len(sys.argv) > 10 else 3000
    R = run(obj, dims, restarts, seed, maxiter)
    with open(out, "w") as fh:
        json.dump(R, fh)
    b = R["best"]
    print(f"{obj} dims={dims} restarts={restarts} best={b['value']:.6g} "
          f"(gain {b['lw_gain']:.4g}, constraints {b['lw_constraints']:.4g}, ingleton {b['ingleton']:.4g}) "
          f"top5={[round(v, 6) for v in R['values'][:5]]} basic_min={R['min_basic_over_all']:.2e} "
          f"time={R['seconds']:.0f}s")
