"""Exact enumeration of the extreme rays of Sigma_n (SSA + weak monotonicity cone), n = 3, 4.

Coordinates: s(X) for nonempty X subset of {0..n-1}, X given as a bitmask; s(empty) = 0.
Inequalities, for all subsets X, Y (including empty and equal ones; redundant rows are fine):
    SSA: s(X) + s(Y) - s(X|Y) - s(X&Y) >= 0
    WM : s(X) + s(Y) - s(X-Y) - s(Y-X) >= 0
Rays are computed with cddlib in exact rational arithmetic (pycddlib, cdd.gmp) and scaled to
primitive integer vectors. They are then grouped into orbits under S_n (permuting the parties)
and under S_{n+1} (adding a purifying party E: for a pure (n+1)-party state S(Y u E) = S(complement of Y)).

Usage: python3 enumerate_rays.py [n]     (writes rays_n<n>.json next to this file)
"""
import itertools
import json
import math
import os
import sys
from fractions import Fraction

import cdd.gmp as cdd

LETTERS = "ABCDE"


def subsets(n):
    return list(range(1, 1 << n))


def name(mask, n):
    return "".join(LETTERS[i] for i in range(n) if mask >> i & 1)


def order_lw(n):
    """Coordinate order: by size, then lexicographic (A,B,C,D,AB,AC,...), as in Linden-Winter."""
    return sorted(subsets(n), key=lambda m: (bin(m).count("1"), name(m, n)))


def inequalities(n):
    idx = {m: i for i, m in enumerate(order_lw(n))}
    dim = len(idx)
    rows = set()
    for X in range(1 << n):
        for Y in range(1 << n):
            for plus, minus in (((X, Y), (X | Y, X & Y)), ((X, Y), (X & ~Y, Y & ~X))):
                c = [0] * dim
                for m in plus:
                    if m:
                        c[idx[m]] += 1
                for m in minus:
                    if m:
                        c[idx[m]] -= 1
                if any(c):
                    rows.add(tuple(c))
    return sorted(rows)


def primitive(v):
    den = 1
    for x in v:
        den = den * x.denominator // math.gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = math.gcd(g, abs(x))
    return tuple(x // g for x in w)


def extreme_rays(n):
    rows = inequalities(n)
    mat = cdd.matrix_from_array([[0] + list(r) for r in rows], rep_type=cdd.RepType.INEQUALITY)
    poly = cdd.polyhedron_from_matrix(mat)
    gen = cdd.copy_generators(poly)
    rays = []
    for row in gen.array:
        assert row[0] == 0, "a cone has no vertices other than the apex"
        v = [Fraction(x) for x in row[1:]]
        if any(v):
            rays.append(primitive(v))
    return sorted(set(rays)), rows


def satisfies(v, rows):
    return all(sum(a * b for a, b in zip(r, v)) >= 0 for r in rows)


def perm_mask(mask, p):
    out = 0
    for i in range(len(p)):
        if mask >> i & 1:
            out |= 1 << p[i]
    return out


def orbit_key_sn(v, n):
    order = order_lw(n)
    s = dict(zip(order, v))
    best = None
    for p in itertools.permutations(range(n)):
        w = tuple(s[perm_mask(m_inv, p)] for m_inv in order)
        if best is None or w < best:
            best = w
    return best


def orbit_key_sn1(v, n):
    """Orbit under S_{n+1}: extend to n+1 parties by purification, permute, restrict back."""
    order = order_lw(n)
    s = dict(zip(order, v))
    full = (1 << n) - 1

    def s5(Y):  # Y subset of {0..n}
        if Y == 0 or Y == (1 << (n + 1)) - 1:
            return 0
        if Y >> n & 1:
            comp = full & ~Y
            return s[comp] if comp else 0
        return s[Y]

    best = None
    for p in itertools.permutations(range(n + 1)):
        w = tuple(s5(perm_mask(m, p)) for m in order)
        if best is None or w < best:
            best = w
    return best


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    rays, rows = extreme_rays(n)
    order = order_lw(n)
    print(f"n = {n}: {len(order)} coordinates, {len(rows)} distinct inequality rows, {len(rays)} extreme rays")
    print("coordinate order:", ",".join(name(m, n) for m in order))
    sn = {}
    for v in rays:
        sn.setdefault(orbit_key_sn(v, n), []).append(v)
    sn1 = {}
    for k in sn:
        sn1.setdefault(orbit_key_sn1(k, n), []).append(k)
    print(f"orbits under S_{n}: {len(sn)};  under S_{n+1} (with purifier): {len(sn1)}")
    out = {"n": n, "order": [name(m, n) for m in order], "num_rays": len(rays),
           "classes_Sn": [], "classes_Sn1": []}
    for i, (k, members) in enumerate(sorted(sn.items(), key=lambda kv: (sum(kv[0]), kv[0]))):
        print(f"  S_{n} class {i + 1}: size {len(members):2d}  rep {k}")
        out["classes_Sn"].append({"rep": list(k), "size": len(members), "members": [list(m) for m in members]})
    for i, (k, members) in enumerate(sorted(sn1.items(), key=lambda kv: (sum(kv[0]), kv[0]))):
        tot = sum(len(sn[m]) for m in members)
        print(f"  S_{n + 1} class {i + 1}: {len(members)} S_{n} classes, {tot} rays  rep {k}")
        out["classes_Sn1"].append({"rep": list(k), "Sn_classes": [list(m) for m in members], "rays": tot})
    if n == 4:
        checks = {
            "LW ray I (CD=4)": (3, 3, 2, 2, 4, 3, 3, 3, 3, 4, 4, 4, 3, 3, 2),
            "LW ray II": (3, 3, 3, 3, 4, 4, 4, 4, 4, 6, 5, 5, 5, 5, 2),
            "BCWW family 7 as listed (CD=3)": (3, 3, 2, 2, 4, 3, 3, 3, 3, 3, 4, 4, 3, 3, 2),
        }
        ray_set = set(rays)
        out["checks"] = {}
        for label, v in checks.items():
            inside = satisfies(v, rows)
            extreme = primitive([Fraction(x) for x in v]) in ray_set
            print(f"  {label}: in Sigma_4: {inside}; extreme ray: {extreme}")
            out["checks"][label] = {"vector": list(v), "in_cone": inside, "extreme": extreme}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"rays_n{n}.json")
    with open(fn, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", fn)


if __name__ == "__main__":
    main()
