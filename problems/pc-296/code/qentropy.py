"""Entropy vectors of 5-party pure states and their gradients.

A pure state psi on A x B x C x D x E (local dimensions dims[0..4]) gives the entropy vector of the
4-party mixed state on ABCD, in the coordinate order A,B,C,D,AB,AC,AD,BC,BD,CD,ABC,ABD,ACD,BCD,ABCD
(natural logarithms, nats). Every 4-party mixed state arises this way (purification), so this
parametrization covers the whole 4-party state space once dims[4] is large enough.

The state is parametrized by an unnormalized complex vector phi, psi = phi / |phi|; functions take
x = [Re phi, Im phi] so that scipy's real optimizers can be used. Gradients are analytic:
for rho_X = M M^dagger (M = psi reshaped to X x rest), dS(X) = -Tr[log(rho_X) d rho_X] (the
"+1" term vanishes because the trace is fixed), so dS/d(conj M) = -log(rho_X) M.
"""
import numpy as np

NAMES = "A,B,C,D,AB,AC,AD,BC,BD,CD,ABC,ABD,ACD,BCD,ABCD".split(",")
MASKS = [sum(1 << "ABCD".index(ch) for ch in nm) for nm in NAMES]
EIG_FLOOR = 1e-300


def coord(name):
    return NAMES.index("".join(sorted(name)))


def mi(X, Y, Z=""):
    """Coefficient vector of I(X;Y|Z) = S(XZ) + S(YZ) - S(XYZ) - S(Z)."""
    c = np.zeros(15)
    for nm, sgn in ((X + Z, 1), (Y + Z, 1), (X + Y + Z, -1), (Z, -1)):
        if nm:
            c[coord(nm)] += sgn
    return c


def _split(mask):
    inside = [i for i in range(4) if mask >> i & 1]
    outside = [i for i in range(5) if i not in inside]
    return inside, outside


class Purified:
    def __init__(self, dims):
        self.dims = tuple(int(d) for d in dims)
        self.D = int(np.prod(self.dims))
        self.plans = []
        for m in MASKS:
            inside, outside = _split(m)
            perm = inside + outside
            dX = int(np.prod([self.dims[i] for i in inside]))
            inv = np.argsort(perm)
            self.plans.append((perm, inv, dX, self.D // dX))

    def psi(self, x):
        phi = x[: self.D] + 1j * x[self.D:]
        return phi / np.linalg.norm(phi)

    def entropies(self, x, grad=False):
        psi = self.psi(x).reshape(self.dims)
        s = np.zeros(15)
        G = [] if grad else None
        for k, (perm, inv, dX, dR) in enumerate(self.plans):
            M = psi.transpose(perm).reshape(dX, dR)
            if dX <= dR:
                lam, U = np.linalg.eigh(M @ M.conj().T)
            else:
                lam, U = np.linalg.eigh(M.conj().T @ M)
            lam = np.clip(lam, 0.0, None)
            nz = lam > 1e-18
            s[k] = -np.sum(lam[nz] * np.log(lam[nz]))
            if grad:
                L = (U * np.log(np.maximum(lam, EIG_FLOOR))) @ U.conj().T
                g = -(L @ M) if dX <= dR else -(M @ L)
                g = g.reshape([self.dims[i] for i in perm]).transpose(inv)
                G.append(g.reshape(-1))
        return (s, G) if grad else s

    def value_and_grad(self, x, coeffs):
        """f = coeffs . s and its gradient with respect to x (real vector)."""
        s, G = self.entropies(x, grad=True)
        g = np.zeros(self.D, dtype=complex)
        for k in range(15):
            if coeffs[k] != 0:
                g += coeffs[k] * G[k]
        return float(coeffs @ s), s, self._to_x_grad(x, g)

    def _to_x_grad(self, x, g_psi):
        """Chain rule through psi = phi/|phi| and to real coordinates."""
        phi = x[: self.D] + 1j * x[self.D:]
        nrm = np.linalg.norm(phi)
        psi = phi / nrm
        g_phi = (g_psi - psi * np.real(np.vdot(psi, g_psi))) / nrm
        return 2.0 * np.concatenate([g_phi.real, g_phi.imag])

    def random_x(self, rng):
        return rng.standard_normal(2 * self.D)


def all_basic_rows():
    """All SSA and WM rows (coefficient vectors c with c . s >= 0 on Sigma_4)."""
    rows = set()
    idx = {m: k for k, m in enumerate(MASKS)}
    for X in range(16):
        for Y in range(16):
            for plus, minus in (((X, Y), (X | Y, X & Y)), ((X, Y), (X & ~Y, Y & ~X))):
                c = [0] * 15
                for m in plus:
                    if m:
                        c[idx[m]] += 1
                for m in minus:
                    if m:
                        c[idx[m]] -= 1
                if any(c):
                    rows.add(tuple(c))
    return np.array(sorted(rows), dtype=float)


# Linear functionals used in the study
INGLETON = mi("A", "B", "C") + mi("A", "B", "D") + mi("C", "D") - mi("A", "B")
LW_CONSTRAINTS = mi("A", "C", "B") + mi("B", "C", "A") + mi("A", "B", "D")
LW_GAIN = mi("C", "AB") - mi("C", "D")          # = 2 on rays I and II, must be <= 0 when constraints = 0
RAY_I = np.array([3, 3, 2, 2, 4, 3, 3, 3, 3, 4, 4, 4, 3, 3, 2], dtype=float)
RAY_II = np.array([3, 3, 3, 3, 4, 4, 4, 4, 4, 6, 5, 5, 5, 5, 2], dtype=float)

# Classical Zhang-Yeung functional, ZY . s <= 0 for classical entropies (validity for quantum: open):
# 2 I(C;D) <= I(A;B) + I(A;CD) + 3 I(C;D|A) + I(C;D|B)
ZY = 2 * mi("C", "D") - (mi("A", "B") + mi("A", "CD") + 3 * mi("C", "D", "A") + mi("C", "D", "B"))
# Candidate inequality (4.6) of Bao, Cao, Walter, Wang (arXiv:1507.05650) as transcribed in our
# literature report (to be checked against the paper): BCWW46 . s <= 0
BCWW46 = np.zeros(15)
for _nm, _c in (("ABD", 1), ("ABC", 1), ("BCD", 1), ("BD", -2), ("BC", -2), ("CD", 1), ("AD", -1),
                ("AC", -1), ("AB", -1), ("B", 2), ("A", 1)):
    BCWW46[coord(_nm)] += _c
