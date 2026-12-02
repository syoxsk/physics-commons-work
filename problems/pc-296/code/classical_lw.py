"""Linden-Winter ratio G/(C + delta) for classical distributions on {0..k-1}^4 (diagonal states).
Usage: python3 classical_lw.py k restarts delta"""
import sys
import numpy as np
from scipy.optimize import minimize
from classical_check import entvec
from qentropy import LW_CONSTRAINTS, LW_GAIN

k, restarts, delta = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
rng = np.random.default_rng(1)
best = (-np.inf, None)
for _ in range(restarts):
    def f(z):
        p = np.exp(z - z.max()); p /= p.sum()
        s = entvec(p, k)
        return -(LW_GAIN @ s) / (LW_CONSTRAINTS @ s + delta)
    r = minimize(f, rng.standard_normal(k ** 4), method="Powell", options={"maxiter": 40000})
    if -r.fun > best[0]:
        p = np.exp(r.x - r.x.max()); p /= p.sum(); s = entvec(p, k)
        best = (-r.fun, (LW_GAIN @ s, LW_CONSTRAINTS @ s))
print(f"classical k={k}: max G/(C+{delta:g}) = {best[0]:.6g}  (G = {best[1][0]:.3g}, C = {best[1][1]:.3g})")
