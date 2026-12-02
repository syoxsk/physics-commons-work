"""Kaced-Romashchenko (arXiv:1207.5742, Claim 4) binary family, mapped to the Linden-Winter labels.

KR atoms (A',B',C',D') with probabilities eps, eps, 1/4, 1/4-eps, 1/4-eps, 1/4 (table as reproduced
from the paper; the asymptotics computed below are checked against the paper's statements).
Label map to our (Linden-Winter) frame: our A = KR C', our B = KR D', our C = KR A', our D = KR B'.
Then our Ingleton(AB;CD) = KR box_{A'B',C'D'} and the LW constraints C = I(A;C|B) + I(B;C|A) + I(A;B|D).
Usage: python3 kr_family.py"""
from collections import Counter
import sympy as sp

e = sp.symbols("epsilon", positive=True)
kr = {(0, 0, 0, 0): e, (1, 1, 0, 0): e, (0, 1, 1, 0): sp.Rational(1, 4),
      (1, 1, 1, 0): sp.Rational(1, 4) - e, (0, 0, 0, 1): sp.Rational(1, 4) - e, (1, 0, 0, 1): sp.Rational(1, 4)}
assert sp.simplify(sum(kr.values()) - 1) == 0
# our (A,B,C,D) = KR (C', D', A', B')
dist = {(a2[2], a2[3], a2[0], a2[1]): p for a2, p in kr.items()}
pos = {"A": 0, "B": 1, "C": 2, "D": 3}


def H(sub):
    if not sub:
        return 0
    cnt = Counter()
    for atom, p in dist.items():
        cnt[tuple(atom[pos[c]] for c in sub)] += p
    return sum(-q * sp.log(q) for q in cnt.values())


def I(X, Y, Z=""):
    return H(X + Z) + H(Y + Z) - H(X + Y + Z) - H(Z)


quant = {
    "Ingleton(AB;CD)": I("A", "B", "C") + I("A", "B", "D") + I("C", "D") - I("A", "B"),
    "I(A;C|B)": I("A", "C", "B"), "I(B;C|A)": I("B", "C", "A"), "I(A;B|D)": I("A", "B", "D"),
}
quant["C (LW constraints)"] = quant["I(A;C|B)"] + quant["I(B;C|A)"] + quant["I(A;B|D)"]
quant["G = C - Ingleton"] = quant["C (LW constraints)"] - quant["Ingleton(AB;CD)"]
for k, v in quant.items():
    ser = sp.series(v, e, 0, 4).removeO()
    print(f"{k:20s} = {sp.simplify(ser)} + O(eps^4)   [nats]")
print()
for ev in ("1/100", "1/1000", "1/10000"):
    val = {k: sp.N(v.subs(e, sp.Rational(ev)), 30) for k, v in quant.items()}
    print(f"eps = {ev}: Ingleton = {sp.N(val['Ingleton(AB;CD)'], 8)}, C = {sp.N(val['C (LW constraints)'], 8)}, "
          f"G/C = {sp.N(val['G = C - Ingleton'] / val['C (LW constraints)'], 8)}")
