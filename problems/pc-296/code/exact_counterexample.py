"""Exact check: the uniform distribution on 5 atoms of {0,1}^4 violates the BCWW candidate (4.6).
Atoms (A,B,C,D): 0000, 0001, 0010, 0100, 1011, each with probability 1/5.
Entropies are computed symbolically (sympy) as rational combinations of log 2, log 3, log 5;
the sign of (4.6) is then certified with interval-free high-precision evaluation and an exact
reduction to a comparison of integers. Usage: python3 exact_counterexample.py"""
from collections import Counter
import sympy as sp

atoms = [(0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 1, 1)]
idx = {"A": 0, "B": 1, "C": 2, "D": 3}


def H(sub):
    cnt = Counter(tuple(a[idx[c]] for c in sub) for a in atoms)
    return sp.nsimplify(sum(sp.Rational(n, 5) * sp.log(sp.Rational(5, n)) for n in cnt.values()))


terms = [("ABD", 1), ("ABC", 1), ("BCD", 1), ("BD", -2), ("BC", -2), ("CD", 1), ("AD", -1), ("AC", -1),
         ("AB", -1), ("B", 2), ("A", 1)]
val = sp.expand_log(sp.simplify(sum(c * H(s) for s, c in terms)), force=True)
val = sp.nsimplify(sp.expand(val))
print("(4.6) LHS =", val)
print("numerically =", sp.N(val, 40))
# exact certificate: val = (1/5) * log(N/M) with integers N, M, so val > 0 iff N > M
a2, a3, a5 = [sp.Rational(val.coeff(sp.log(p))) for p in (2, 3, 5)]
assert sp.simplify(val - (a2 * sp.log(2) + a3 * sp.log(3) + a5 * sp.log(5))) == 0
L = sp.ilcm(*[q.q for q in (a2, a3, a5)])
e2, e3, e5 = [int(q * L) for q in (a2, a3, a5)]
num = 2 ** max(e2, 0) * 3 ** max(e3, 0) * 5 ** max(e5, 0)
den = 2 ** max(-e2, 0) * 3 ** max(-e3, 0) * 5 ** max(-e5, 0)
print(f"(4.6) LHS = (1/{L}) * log({num}/{den});  {num} > {den}: {num > den}")


def I(X, Y, Z=""):
    return H(X + Z) + H(Y + Z) - H(X + Y + Z) - (H(Z) if Z else 0)


ing = sp.nsimplify(sp.expand(sp.expand_log(I("A", "B", "C") + I("A", "B", "D") + I("C", "D") - I("A", "B"), force=True)))
cmi = sp.nsimplify(sp.expand(sp.expand_log(I("C", "D", "B"), force=True)))
print("Ingleton(AB;CD) =", ing, "  I(C;D|B) =", cmi)
print("identity (4.6) LHS = -Ingleton(AB;CD) - I(C;D|B) holds here:", sp.simplify(val + ing + cmi) == 0)
