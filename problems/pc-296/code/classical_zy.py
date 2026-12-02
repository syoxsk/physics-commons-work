"""Code check: Zhang-Yeung holds for all classical distributions (theorem, Zhang & Yeung 1998), so the
maximum of ZY/sum(S) over distributions on {0..k-1}^4 must be <= 0 (up to rounding).
Usage: python3 classical_zy.py k restarts"""
import sys
import numpy as np
from scipy.optimize import minimize
from classical_check import entvec
from qentropy import ZY

k, restarts = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(5)
best = -np.inf
for _ in range(restarts):
    def f(z):
        p = np.exp(z - z.max()); p /= p.sum()
        s = entvec(p, k)
        return -(ZY @ s) / s.sum()
    r = minimize(f, rng.standard_normal(k ** 4), method="Powell", options={"maxiter": 40000})
    best = max(best, -r.fun)
print(f"classical k={k}: max ZY/sum(S) over {restarts} optimized distributions = {best:.3e}")
