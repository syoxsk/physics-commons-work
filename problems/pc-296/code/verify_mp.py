"""Recompute the entropy vector of a stored state in high precision (mpmath) and report the
Linden-Winter quantities. Usage: python3 verify_mp.py RESULT.json [dps]"""
import json
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from qentropy import BCWW46, INGLETON, LW_CONSTRAINTS, LW_GAIN, MASKS, NAMES, ZY, all_basic_rows  # noqa: E402


def entropies_mp(psi, dims):
    D = len(psi)
    T = np.array(psi, dtype=object).reshape(dims)
    out = []
    for m in MASKS:
        inside = [i for i in range(4) if m >> i & 1]
        outside = [i for i in range(5) if i not in inside]
        dX = int(np.prod([dims[i] for i in inside]))
        M = T.transpose(inside + outside).reshape(dX, D // dX)
        if dX > D // dX:
            M = M.T
        A = mp.matrix(M.shape[0], M.shape[1])
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                A[i, j] = M[i, j]
        rho = A * A.H
        ev = mp.eighe(rho, eigvals_only=True)
        out.append(sum((-e * mp.log(e)) for e in ev if e > 0))
    return out


def main():
    R = json.load(open(sys.argv[1]))
    mp.mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 50
    dims = R["dims"]
    x = R["best"]["x"]
    D = int(np.prod(dims))
    phi = [mp.mpc(mp.mpf(repr(x[i])), mp.mpf(repr(x[D + i]))) for i in range(D)]
    nrm = mp.sqrt(sum(abs(z) ** 2 for z in phi))
    psi = [z / nrm for z in phi]
    s = entropies_mp(psi, dims)
    lin = lambda c: sum(mp.mpf(int(ci)) * si for ci, si in zip(c, s))  # noqa: E731
    G, C, I = lin(LW_GAIN), lin(LW_CONSTRAINTS), lin(INGLETON)
    rows = all_basic_rows()
    bmin = min(lin(r) for r in rows)
    print("dims", dims, "dps", mp.mp.dps)
    print("s =", [mp.nstr(v, 12) for v in s])
    print("LW gain     G =", mp.nstr(G, 15))
    print("constraints C =", mp.nstr(C, 15))
    print("Ingleton      =", mp.nstr(I, 15), "  check C - G - Ingleton =", mp.nstr(C - G - I, 5))
    print("ratio G/C     =", mp.nstr(G / C, 15), "   float64 value was", R["best"]["value"])
    print("min SSA/WM row =", mp.nstr(bmin, 8))
    tot = sum(s)
    print("BCWW (4.6) LHS =", mp.nstr(lin(BCWW46), 15), "  /sum(S) =", mp.nstr(lin(BCWW46) / tot, 10), "  (candidate says <= 0)")
    print("Zhang-Yeung LHS-RHS =", mp.nstr(lin(ZY), 15), "  (classical: <= 0)")


if __name__ == "__main__":
    main()
