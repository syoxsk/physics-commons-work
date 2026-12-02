"""Is the BCWW candidate (4.6) violated already by classical distributions (diagonal states)?
Optimize over probability distributions on {0..k-1}^4, entropies in nats; then test simple
uniform distributions on few atoms exhaustively. Usage: python3 classical_check.py"""
import itertools
import numpy as np
from scipy.optimize import minimize
from qentropy import BCWW46, INGLETON, MASKS, NAMES, all_basic_rows

rows = all_basic_rows()


def entvec(p, k):
    P = p.reshape((k,) * 4)
    s = np.zeros(15)
    for j, m in enumerate(MASKS):
        keep = [i for i in range(4) if m >> i & 1]
        drop = tuple(i for i in range(4) if i not in keep)
        q = P.sum(axis=drop).ravel()
        q = q[q > 1e-300]
        s[j] = -np.sum(q * np.log(q))
    return s


def run_opt(k, restarts, seed):
    rng = np.random.default_rng(seed)
    best = (-1, None)
    for _ in range(restarts):
        z0 = rng.standard_normal(k ** 4)
        def f(z):
            p = np.exp(z - z.max()); p /= p.sum()
            s = entvec(p, k)
            return -(BCWW46 @ s) / s.sum()
        r = minimize(f, z0, method="Nelder-Mead" if k ** 4 <= 16 else "Powell",
                     options={"maxiter": 20000, "xatol": 1e-10, "fatol": 1e-12})
        if -r.fun > best[0]:
            best = (-r.fun, r.x)
    return best


def main():
    for k in (2, 3):
        v, z = run_opt(k, 20 if k == 2 else 6, k)
        p = np.exp(z - z.max()); p /= p.sum()
        s = entvec(p, k)
        print(f"k={k}: max (4.6)/sum(S) over classical distributions = {v:.6f}; (4.6) = {BCWW46 @ s:.6f}, "
              f"Ingleton = {INGLETON @ s:.6f}; support size {(p > 1e-6).sum()}")

    # exhaustive: uniform distributions on t atoms of {0,1}^4, t = 2..6
    best = None
    for t in range(2, 7):
        for atoms in itertools.combinations(range(16), t):
            p = np.zeros(16); p[list(atoms)] = 1.0 / t
            s = entvec(p, 2)
            val = BCWW46 @ s
            if best is None or val > best[0]:
                best = (val, atoms, s)
    val, atoms, s = best
    print("best uniform-atom distribution on {0,1}^4: (4.6) =", round(val, 6), "atoms (bits in order A,B,C,D):",
          [format(a, "04b") for a in atoms])


if __name__ == "__main__":
    main()
