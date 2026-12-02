# Two negative results on proposed routes to a new quantum entropy inequality (PC-296)

Sebastian Krausch (Independent researcher), with Claude (Anthropic) as an AI assistant.
2 December 2026. Repository: https://github.com/syoxsk/physics-commons-work/tree/main/problems/pc-296

## Summary

PC-296 asks whether, for n ≥ 4 parties, the closed quantum entropy cone Γ̄_n equals the cone Σ_n
cut out by strong subadditivity (SSA) and weak monotonicity (WM). For n = 4 the question reduces to
whether the two Linden–Winter rays I and II (and their symmetry images) can be approached
[LW05, LMRW13]. We do not settle this. We close two proposed routes and record three side facts:

1. **Linden–Winter Conjecture 6 is false.** It already fails for classical distributions (diagonal
   4-qubit states). The counterexample is the binary family of Kaced and Romashchenko [KR13, Claim 4],
   relabelled. So the Linden–Winter constrained inequality is *essentially conditional* in the
   sense of [KR13] (no Lagrange multipliers turn it into an unconditional one), and in particular
   so is Majenz's.
2. **The candidate inequality (4.6) of Bao, Cao, Walter and Wang [BCWW15] is false.** An explicit
   counterexample is a uniform distribution on five atoms of {0,1}^4, certified by 3^9 > 2^14.
3. Side facts: (S1) the LW conclusion differs from Ingleton only by the constraint terms (exact
   identity below); (S2) the LW constraint set contains the constraints of the conditional Ingleton
   inequality (I4′) of Matúš / Kaced–Romashchenko; (S3) Family 7 in [BCWW15, Table 1] is misprinted.

A targeted literature search (December 2026) found none of the statements 1, 2, S1–S3 in print.
Result 1 is a direct consequence of [KR13]; we claim only the observation, not the construction.
We also reproduced the known enumeration of the 76 extreme rays of Σ_4 (no novelty claimed).

## Notation

Entropies are in nats (natural logarithms; LW and KR use bits, which rescales every quantity by
ln 2 and changes no sign). For a four-party state on A, B, C, D:

- I(X;Y|Z) = S(XZ) + S(YZ) − S(XYZ) − S(Z) ≥ 0 (SSA);
- Ing(AB;CD) = I(A;B|C) + I(A;B|D) + I(C;D) − I(A;B) (the Ingleton expression);
- C = I(A;C|B) + I(B;C|A) + I(A;B|D) (the three LW constraint terms);
- G = I(C;AB) − I(C;D) (the LW "gain").

LW's constrained inequality [LW05, Theorem 1]: if C = 0 then G ≤ 0.

## (S1) An exact identity

**Lemma.** For every four-party state (quantum or classical), C − G = Ing(AB;CD).

*Proof.* Expanding in entropies, both sides equal
S(AB) + S(AC) + S(BC) + S(AD) + S(BD) − S(ABC) − S(ABD) − S(CD) − S(A) − S(B). ∎

Hence G/C = 1 − Ing/C, LW's Theorem 1 says "C = 0 ⇒ Ing(AB;CD) ≥ 0", and LW's Conjecture 6 with
equal weights κ is equivalent to Ing(AB;CD) + (κ − 1)·C ≥ 0. Since pure states of at most five
qubits never violate Ingleton [KMMN25, Cor. 1], G ≤ C for all of them; our optimizer reproduces
this (max G/C = 1.0000 at local dimensions (2,2,2,2,2)).

## (S2) Relation to the conditional Ingleton inequality (I4′)

KR write (I4′) as I(A′:D′|C′) = I(A′:C′|D′) = 0 ⇒ □_{A′B′,C′D′} ≥ 0, with
□_{A′B′,C′D′} = I(C′:D′|A′) + I(C′:D′|B′) + I(A′:B′) − I(C′:D′) [KR13]. Under the relabelling
A = C′, B = D′, C = A′, D = B′ this reads: I(A;C|B) = I(B;C|A) = 0 ⇒ Ing(AB;CD) ≥ 0. So the
first two LW constraints are exactly the (I4′) constraints, and by the Lemma the LW conclusion is
Ingleton. Majenz's inequality [Maj18, Theorem 2.9] (I(A:C|B) = I(B:C|A) = 0 ⇒ I(C:AB) ≤ I(C:D) +
I(A:B|D)) is, by the Lemma, exactly the quantum version of (I4′), and LW's Theorem 1 is the
quantum analogue of (I4′) with the extra constraint I(A;B|D) = 0.

## Result 1: Linden–Winter Conjecture 6 is false

**The conjecture** [LW05, Sec. 6]: "There exist positive constants κ1, κ2 and κ3, such that for all
quadripartite states"

  κ1 I(A;C|B) + κ2 I(C;B|A) + κ3 I(A;B|D) + [I(C;D) − I(C;AB)] ≥ 0.

Majenz restates it as Conjecture 2.8 and presents his Theorem 2.9 as "a step towards proving
Conjecture 2.8" [Maj18]. Ibinson, Linden and Winter doubted the heuristics behind it but wrote that
"the conjectured entropy inequality itself may well still be true" [ILW08].

**The family.** KR's Claim 4 distribution on binary (A′,B′,C′,D′), ε ∈ [0, 1/4] [KR13], written in
our labels (A,B,C,D) = (C′,D′,A′,B′):

| (A,B,C,D) | 0000 | 0011 | 0100 | 0110 | 1001 | 1011 |
|---|---|---|---|---|---|---|
| probability | ε | ε | 1/4 − ε | 1/4 | 1/4 | 1/4 − ε |

As a quantum state this is ρ_ε = Σ_x p_ε(x) |x⟩⟨x| on four qubits.

**Exact values** (`code/kr_family.py`, sympy; series in ε, nats):

- I(A;C|B) = I(B;C|A) = 4ε³ + O(ε⁴),
- I(A;B|D) = 0 exactly,
- Ing(AB;CD) = −2ε² + 4ε³ + O(ε⁴),
- G = I(C;AB) − I(C;D) = 2ε² + 4ε³ + O(ε⁴), so G/C = 1/(4ε) + O(1).

These agree with KR's statements I(A:C|D) = I(A:D|C) = Θ(ε³) and □ = −(2/ln 2)ε² + O(ε³) bits
[KR13], which KR use to show "Inequalities (I1–I6) and (I4′–I5′) are essentially conditional".

**Consequence.** For any real κ1, κ2, κ3 (positive or not; Majenz's Conjecture 2.8 only says
"constants") the left side of Conjecture 6 equals −2ε² + 4(κ1 + κ2 − 1)ε³ + O(ε⁴), with the
O-constant depending on κ, so it is negative for all small enough ε. Exact evaluations:
κ1 = κ2 = κ3 = 100, ε = 10⁻³ gives −1.204·10⁻⁶; κ = 10⁴, ε = 10⁻⁷ gives −1.99·10⁻¹⁴. Diagonal
density matrices are quadripartite quantum states, so Conjecture 6 is false. Equivalently, the LW
constrained inequality admits no unconditional extension with multipliers, already on diagonal
states; in particular neither does Majenz's (which has fewer constraints).

**What this does not settle.** The family tends to a point with C = G = 0, not to a point with
C = 0 and G > 0. It says nothing about whether rays I and II lie in Γ̄_4; it only removes
Conjecture 6 as a route to Γ̄_4 ≠ Σ_4.

**Independent numerical evidence.** Before finding the family, our state optimizer (5-party pure
states, local dimensions up to (3,3,3,3,9)) found G/C growing as C → 0 in every dimension that
allows Ingleton violation, re-checked in 50-digit arithmetic: G/C = 102, 460, 803 at
C = 2.0·10⁻⁷, 2.1·10⁻⁹, 2.1·10⁻¹⁰ (local dimensions (2,2,2,2,4)), with G ≈ C^0.70. The family has
G ∝ C^{2/3}. Classical distributions on {0,1}^4 show the same growth.

## Result 2: the BCWW candidate (4.6) is false

**The candidate** [BCWW15, Sec. 4, eq. (4.6)], for four-party states:

  S(ABD) + S(ABC) + S(BCD) − 2S(BD) − 2S(BC) + S(CD) − S(AD) − S(AC) − S(AB) + 2S(B) + S(A) ≤ 0.

The authors note that it holds on families 1–6 of their Table 1 and that it "has not been tested to
a greater extent"; they suggest testing it numerically with random 5-partite pure states.

**Counterexample.** Let (A,B,C,D) be uniform on the five atoms 0000, 0001, 0010, 0100, 1011 (bits in
the order A, B, C, D), i.e. ρ = (1/5)Σ|x⟩⟨x| on four qubits. Then (`code/exact_counterexample.py`,
sympy) the left side of (4.6) equals

  (9 ln 3 − 14 ln 2)/5 = (1/5)·ln(3⁹/2¹⁴) = (1/5)·ln(19683/16384) ≈ +0.036690 > 0.

The certificate is the integer inequality 3⁹ = 19683 > 2¹⁴ = 16384.

**Why it fails.** Expanding in entropies gives the identity

  LHS of (4.6) = −Ing(AB;CD) − I(C;D|B),

so (4.6) is equivalent to Ing(AB;CD) + I(C;D|B) ≥ 0. Consequences:

- (4.6) holds on all of Σ_4 ∩ {the six Ingleton instances on A, B, C, D}: the maximum of the LHS
  there is 0 (linear program, `code/lp_baseline.py`). So every violation needs an Ingleton
  violation. This cone contains the four-party stabilizer cone, which LMRW characterize by the
  Ingleton inequality "and all its permutations" [LMRW13, Theorem 13] — in the purified 5-party
  picture 30 instances; the maximum is also 0 there. Hence stabilizer states never violate (4.6).
- It fails whenever Ing(AB;CD) < 0 while I(C;D|B) = 0. The five-atom example is exactly such a
  point: I(C;D|B) = 0 and Ing(AB;CD) = −(1/5)·ln(3⁹/2¹⁴) (both exact).
- Over all of Σ_4 (normalized to ΣS = 1) the LHS can reach 1/23 ≈ 0.0435. Numerically optimized
  quantum states reach (4.6)/ΣS ≈ 0.00619 (LHS +0.0847 nats at local dimensions (2,2,2,2,4),
  Ingleton ≈ −0.093, checked in 50-digit arithmetic); optimized classical distributions reach
  0.00599 ({0,1}^4) and 0.00599 ({0,1,2}^4).

Since classical distributions are quantum states, (4.6) is valid for neither.

## (S3) A misprint in [BCWW15, Table 1]

In the five-party coordinates A B C D E AB AC AD AE BC BD BE CD CE DE, Family 7 is printed as
3 3 2 2 2 4 3 3 3 3 3 3 3 4 4, i.e. S(CD) = 3. For a pure 5-party state S(E) = S(ABCD),
S(AE) = S(BCD), S(BE) = S(ACD), S(CE) = S(ABD), S(DE) = S(ABC), so in four-party coordinates the row
is LW's ray I except for S(CD); LW's ray I has S(CD) = 4 [LW05]. Our exact enumeration of Σ_4
(`code/enumerate_rays.py`) shows that the vector with S(CD) = 4 is an extreme ray of Σ_4, while the
printed vector with S(CD) = 3 lies in Σ_4 but is not an extreme ray. Among all single-entry changes
of the printed row (entries 0–8), S(CD) = 4 is the only one that gives an extreme ray. So Family 7
should read S(CD) = 4.

## Extreme rays of Σ_4

Exact enumeration with cddlib (rational arithmetic): Σ_4 has 76 extreme rays, in 16 orbits under
permutations of A, B, C, D and in 8 orbits under permutations of A, B, C, D and the purifier E.
The latter matches LW's count of 76 extremal rays in 8 symmetry classes [LW05, Sec. 4] (LMRW
likewise list their rays up to permutation of all five parties). Rays I and II lie in orbits
of 10 and 30 rays, so the two open classes contain 40 of the 76 rays; the six classes realized by
stabilizer states [LMRW13] contain 36. Since Γ̄_4 is invariant under all five-party permutations,
Γ̄_4 = Σ_4 if and only if rays I and II themselves are approachable.

## Rays I and II themselves (open; numerical side results, not part of the claim)

Two numerical probes, both with converged L-BFGS-B runs (ftol 1e-16, gtol 1e-11) over 5-party
pure states (8–30 random restarts per run, see log):

- **Distance to the rays.** Measured as the summed slack of the SSA/WM rows tight on the ray,
  divided by ΣS (0 exactly on the ray). Over the stabilizer cone (Σ_4 with all 30 Ingleton
  instances, linear program, `code/lp_baseline.py`) the minimum is 1/9 for ray I and 1/17 for
  ray II; for ray I it is attained at (2,2,1,1,2,2,2,2,2,2,2,2,2,2,1), an image of LMRW's ray 0,
  which is realized by their stabilizer state ψ0 [LMRW13, Table 1]. Best found by the optimizer
  (16 restarts per run): ray I 1/7 at (2,2,2,2,4) and (2,2,2,2,16), 0.1265 at (3,3,3,3,3) and
  (3,3,3,3,9), and exactly 1/9 at (4,4,4,4,4) — the stabilizer value, never below it; ray II 1/14 at
  (2,2,2,2,4), (2,2,2,2,16) and (4,4,4,4,4), 0.0699 at (3,3,3,3,3), 0.1111 at (3,3,3,3,9) (stuck),
  never reaching 1/17.
- **Zhang–Yeung.** Both rays violate the classical Zhang–Yeung inequality
  2I(C;D) ≤ I(A;B) + I(A;CD) + 3I(C;D|A) + I(C;D|B) (in some labelling), so approaching them
  requires quantum states that violate it — an open question. Maximizing the ratio
  2I(C;D)/[I(A;B) + I(A;CD) + 3I(C;D|A) + I(C;D|B) + 10⁻⁹] over every placement of one larger
  factor (4 or 16 with qubits, 9 with qutrits) and at (3,3,3,3,3) and (4,4,4,4,4): the maximum is
  1 − 4.4·10⁻¹⁰ (equality cases; the deficit is the 10⁻⁹ regularizer), never above 1. Consistent
  with Cadney–Linden–Winter, who found no violation of classical non-Shannon inequalities in small
  local dimensions.

At these sizes we see no sign that rays I and II can be approached. This is not evidence against
it in larger dimensions.

## Reproduction

```
pip install "pycddlib>=3" sympy mpmath scipy numpy   # pycddlib 3.x API; needs cddlib and gmp (Ubuntu: libcdd-dev libgmp-dev)
cd code
python3 enumerate_rays.py 4              # extreme rays and orbits of Sigma_4
python3 kr_family.py                     # Result 1 (exact)
python3 exact_counterexample.py          # Result 2 (exact)
python3 lp_baseline.py                   # 1/9, 1/17 baselines; (4.6) maxima 0 and 1/23
python3 classical_check.py               # (4.6) on classical distributions
python3 classical_lw.py 2 30 1e-9        # LW ratio for classical distributions
python3 search.py lw 2 2 2 2 4 40 5 out.json && python3 verify_mp.py out.json   # numerics
```

The full work log, including all runs and two corrected mistakes, is in [log.md](log.md).

## References

- [BCWW15] N. Bao, C. Cao, M. Walter, Z. Wang, "Holographic entropy inequalities and gapped phases
  of matter", JHEP 09 (2015) 203, arXiv:1507.05650 (v2), Sec. 4, eq. (4.6), Table 1.
- [ILW08] B. Ibinson, N. Linden, A. Winter, "Robustness of quantum Markov chains", Commun. Math.
  Phys. 277 (2008) 289–304, arXiv:quant-ph/0611057, Sec. VII.
- [KMMN25] Khumalo, Mehta, Munizzi, Narang, arXiv:2511.16724, Corollary 1.
- [KR13] T. Kaced, A. Romashchenko, "Conditional information inequalities for entropic and almost
  entropic points", IEEE Trans. Inf. Theory 59(11) (2013) 7149–7167, arXiv:1207.5742,
  (I4′), Theorem 3, Claim 4.
- [LMRW13] N. Linden, F. Matúš, M. B. Ruskai, A. Winter, "The quantum entropy cone of stabiliser
  states", TQC 2013, arXiv:1302.5453, Theorem 13, Table 1.
- [LW05] N. Linden, A. Winter, "A new inequality for the von Neumann entropy", Commun. Math. Phys.
  259 (2005) 129–138, arXiv:quant-ph/0406162, Theorem 1, Sec. 4, Conjecture 6.
- [Maj18] C. Majenz, PhD thesis, arXiv:1810.10436, Conjecture 2.8, Theorem 2.9.
- Problem statement: Physics Commons PC-296,
  https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-296
