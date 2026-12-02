# Work log — PC-296 (Universal linear inequalities for the quantum entropy cone)

Times are Europe/Berlin.

## 2026-12-02

- 16:45 Package `tasks/PC-000296/` downloaded from the gated dataset
  `OpenPhysics-Bench/physics-commons-tasks` (not copied here: the dataset terms forbid redistribution).
  The registered checker (V1, Lean) only accepts proofs of Σ_n ⊆ Γ_n for n = 4 and all n ≥ 5
  (the "equality" branch). The other branch (a new inequality) has no machine checker.
- 18:45–19:30 Literature check (Advanced Research report, shared in the chat). Key points we rely on,
  each to be re-checked against the papers before any claim:
  Σ_4 has 76 extreme rays in 8 classes (Linden & Winter 2005, quant-ph/0406162, Sec. 4); 6 classes
  are realized by stabilizer states (Linden, Matúš, Ruskai, Winter, arXiv:1302.5453); rays I and II
  cannot be realized exactly (LW 2005, Corollary 5), approximability is open; LW Conjecture 6
  (κ-weighted trade-off) would settle n = 4 negatively. No published numerical study of how close
  states get to rays I/II was found.
- Plan agreed with the owner: Step A reproduce the enumeration; Step B numerical study of rays I/II.

### Step A — enumeration of the extreme rays (20:20)

- `code/enumerate_rays.py`: all SSA and WM instances (150 distinct rows for n = 4), extreme rays by
  cddlib in exact rational arithmetic, primitive integer vectors, orbits under S_n and under S_{n+1}
  (purifying party E). Output: `code/rays_n3.json`, `code/rays_n4.json`.
- Predictions from the literature, before running: n = 3: 8 extreme rays (LW 2005); n = 4: 76 rays
  in 8 classes.
- Results: n = 3: 8 rays (4 orbits under S_3, 3 under S_4). n = 4: **76 rays; 16 orbits under S_4,
  8 orbits under S_5.** So LW's "8 classes" are orbits under S_5 (permutations including the
  purifier), not under S_4.
- S_5 classes (rays per class): 10, 5, 1, 5, 5, 10, 10, 30. LW ray I lies in the class with 10 rays
  (S_4 orbits of sizes 4 and 6), LW ray II in the class with 30 rays (S_4 orbits 12 + 12 + 6).
  The six realized classes contain 36 rays; the two open classes contain **40 of the 76 rays**.
  Since Γ̄_4 is invariant under S_5 (purification), Γ̄_4 = Σ_4 iff rays I and II themselves are
  approachable.
- Ray I in the form printed by Linden & Winter (S(CD) = 4) is an extreme ray. The variant with
  S(CD) = 3 (as the report says Bao–Cao–Walter–Wang, arXiv:1507.05650, list it) lies in Σ_4 but is
  NOT an extreme ray — LW's version is correct. (We have not yet opened BCWW ourselves.)
- Both rays: I(A;C|B) = I(B;C|A) = I(A;B|D) = 0, I(C;D) = 0, I(C;AB) = 2, Ingleton = −2
  (computed from the vectors).

### Step B — entropy code and checks (from 20:20)

- `code/qentropy.py`: entropy vectors of 5-party pure states (A,B,C,D + purifier E; every 4-party
  mixed state arises this way), analytic gradients; `code/search.py`: L-BFGS-B over states with
  random restarts; `code/verify_mp.py`: recomputes a stored optimum with 50-digit arithmetic (mpmath).
- Code checks:
  - analytic vs finite-difference gradient: max relative error 6e-10 (2,2,2,2,2) and 1.4e-9 (2,3,2,3,4);
  - 5-qubit GHZ gives all 15 entropies = ln 2 (exact up to 1e-12);
  - 800 random states at four dimension choices: no SSA/WM row negative (theorems);
  - prediction (theorem, Khumalo et al. 2025 as reported): no Ingleton violation for 5-qubit pure
    states. Measured: max of −Ingleton/ΣS over 40 optimized restarts at (2,2,2,2,2) = −5e-9, i.e. none. ✓
  - prediction: diagonal ("classical") states with a 4-dimensional purifier can violate Ingleton, so
    a violation must be found at (2,2,2,2,4). Measured: Ingleton = −0.117 nats (−Ing/ΣS = 0.0077). ✓
- On all 76 extreme rays: the BCWW candidate (4.6) (as transcribed in the report) is ≤ 0 on the 36
  realized rays and positive (+2) on some rays of both open classes, as the report says; the same
  holds for the Zhang–Yeung functional and for Ingleton (−2).

### Step B — Linden–Winter trade-off (until about 20:25)

- Identity (found after seeing the first runs, then checked symbolically): with
  C = I(A;C|B) + I(B;C|A) + I(A;B|D) and G = I(C;AB) − I(C;D),
  **C − G = Ingleton(AB;CD)** exactly. So G/C = 1 − Ingleton/C, and G/C > 1 iff Ingleton is
  violated. Consequence: for ≤ 5-qubit pure states (no Ingleton violation) G/C ≤ 1. Measured max at
  (2,2,2,2,2) (4 restarts): 1.0000 — consistent. (At (3,3,3,3,3) the same short run also gave 1.0000,
  but that is not a qubit case; a longer run later found G/C = 224 there, see below.)
  LW Conjecture 6 with equal weights κ is equivalent to Ingleton + (κ − 1)·C ≥ 0.
- At (2,2,2,2,4) the ratio G/C is large and keeps growing as C → 0 (objective G/(C + δ), δ swept);
  best states re-verified in 50-digit arithmetic (min SSA/WM row ≥ 0 in all cases):

  | δ | C | G | G/C (50 digits) |
  |---|---|---|---|
  | 1e-7 | 1.994e-7 | 2.041e-5 | 102.4 |
  | 1e-9 | 2.072e-9 | 9.521e-7 | 459.6 |
  | 1e-11 | 2.068e-10 | 1.661e-7 | 803.1 |
  | 1e-13 | 3.116e-10 | 2.168e-7 | 695.9 (optimizer no longer improves; precision limit) |

  Empirically G ≈ C^0.70, so G/C ≈ C^−0.30 over three decades of C. If this continues, G/C is
  unbounded and LW Conjecture 6 is false for every choice of κ1, κ2, κ3 (since G ≤ κ_max·C would be
  needed). This is numerical evidence, NOT a proof; a proof needs an explicit family of states.
- Structure of the optimal states: all near one point s0 = ln2·(1,1,1,1, 1,2,1, 2,1, 2, 2,1,2,2, 1)
  where C = G = Ingleton = 0 (A, B, D GHZ-like correlated, C correlated only with ABD jointly);
  reduced spectra have small eigenvalues ~4e-4 (ε² with ε ≈ 0.02). Mechanism suggested by this:
  near s0 Ingleton decreases about linearly in the perturbation while C grows faster.
  Note this concerns the conjecture, not rays I/II: the states approach s0 (C = G = 0), not a
  point with C = 0 and G > 0.
- Literature status of Conjecture 6 (from the report): open; Majenz 2018 calls his inequality a step
  towards proving it. No refutation found yet.

### Candidate inequalities on optimized states (20:25–20:30)

60 restarts per objective; value = functional / ΣS, positive = violation.

| dims | BCWW (4.6) (max) |
|---|---|
| (2,2,2,2,4) | **+0.00619** |
| (2,2,2,2,8) | **+0.00616** |
| (3,3,3,3,3) | **+0.00593** |
| (3,3,3,3,9) | −5.3e-5 (optimizer stuck) |

- (The Zhang–Yeung values of this sweep were under-converged and are replaced by the converged
  sweep in "Zhang–Yeung block" below: no violation.)
- **BCWW candidate (4.6) is violated.** Re-checked in 50-digit arithmetic: at (2,2,2,2,4) the
  (4.6) left side is +0.08475 nats with all SSA/WM slacks ≥ 5e-6; at (3,3,3,3,3) +0.07611 nats.
  Formula and sign convention checked against the paper itself (arXiv:1507.05650, Sec. 4, ineq. (4.6),
  "≤ 0", 4-party entropies with E the purifier) — matches our transcription.
- The violating states have Ingleton ≈ −0.09, which suggested a classical mechanism. `code/classical_check.py`:
  classical distributions (diagonal states) on {0,1}^4 reach (4.6)/ΣS = 0.005989, on {0,1,2}^4
  0.005986 — slightly below the quantum optimum 0.00619. So (4.6) fails already classically.
- **Exact counterexample** (`code/exact_counterexample.py`, sympy): the uniform distribution on the
  five atoms (A,B,C,D) ∈ {0000, 0001, 0010, 0100, 1011} — i.e. the diagonal 4-qubit state
  ρ = (1/5)Σ|a⟩⟨a| — gives (4.6) LHS = (9 ln 3 − 14 ln 2)/5 = (1/5)·ln(19683/16384) ≈ +0.036690 > 0.
  The certificate is the integer comparison 3^9 = 19683 > 2^14 = 16384. So the candidate (4.6) is
  not a valid inequality for quantum (or even classical) entropies.
- Side note: the paper's Table 1 prints family 7 with S(CD) = 3; Step A shows that vector is not an
  extreme ray, while Linden–Winter's ray I (S(CD) = 4) is — a misprint in BCWW Table 1.

### More Linden–Winter ratio runs (δ = 1e-9, 40 restarts)

| dims | max G/C (float64) | C at optimum |
|---|---|---|
| (2,2,2,2,8) | 313.2 | 2.0e-9 |
| (2,2,2,2,16) | 313.9 | 2.1e-9 |
| (3,3,3,3,3) | 224.1 | 8.4e-9 |
| (3,3,3,3,9) | 425.6 | 4.0e-9 |

Same behaviour in every dimension where Ingleton can be violated (the value is limited by δ).
(The distance-to-ray numbers of this sweep were under-converged; the converged values are in the
"Zhang–Yeung block, hour 1" section below.)

### Linden–Winter Conjecture 6 is false — explicit counterexample (20:40–20:55)

- Correction first: an earlier note in this log (now removed) said that classically G/C is bounded,
  based on a WebFetch summary of Boege (arXiv:2204.03971). That summary mixed up which Ingleton
  instance is meant. Direct test (`code/classical_lw.py`, classical distributions on {0,1}^4):
  max G/(C+δ) = 15.0, 65.9, 296.1 for δ = 1e-5, 1e-7, 1e-9 — the same growth as for quantum states.
  So the effect is already classical.
- Kaced & Romashchenko (IEEE Trans. Inf. Theory 59 (2013) 7149, arXiv:1207.5742) prove that the
  classical conditional Ingleton inequality (I4′) — "I(A′:D′|C′) = I(A′:C′|D′) = 0 ⇒ Ingleton
  □_{A′B′,C′D′} ≥ 0" — is essentially conditional (no Lagrange multipliers), via a binary family
  (their Claim 4, ε ∈ [0, 1/4]; atoms (A′,B′,C′,D′): 0000 ε, 1100 ε, 0110 1/4, 1110 1/4−ε, 0001 1/4−ε,
  1001 1/4; table read from the ar5iv HTML of the paper).
- Relabel A = C′, B = D′, C = A′, D = B′. Then (I4′)'s constraints are exactly the first two LW
  constraints I(A;C|B) = I(B;C|A) = 0, and □ is our Ingleton(AB;CD). `code/kr_family.py` (sympy,
  exact): in nats,
    Ingleton = −2ε² + 4ε³ + O(ε⁴)   (matches KR's −(2/ln2)ε² in bits),
    I(A;C|B) = I(B;C|A) = 4ε³ + O(ε⁴)   (matches KR's Θ(ε³)),
    I(A;B|D) = 0 exactly,
    G = I(C;AB) − I(C;D) = 2ε² + 4ε³ + O(ε⁴),   C = 8ε³ + O(ε⁴),   G/C = 1/(4ε) + O(1).
  Exact values: ε = 10^−2, 10^−3, 10^−4 give G/C = 25.50, 250.50, 2500.50.
- Conjecture 6 (LW 2005, Sec. 6, checked in the paper): "there exist positive constants κ1, κ2, κ3
  such that for all quadripartite states κ1 I(A;C|B) + κ2 I(C;B|A) + κ3 I(A;B|D) + [I(C;D) − I(C;AB)] ≥ 0".
  On the family above the left side is −2ε² + 4(κ1 + κ2 − 1)ε³ + O(ε⁴) (O-constant depending on κ),
  negative for small ε, for every real choice of κ1, κ2, κ3. The family consists of classical distributions, i.e. diagonal 4-qubit
  density matrices, which are quadripartite quantum states. **So Conjecture 6 is false.**
- Consistency with our numerics: the family has G ∝ C^{2/3}; the optimizer found G ≈ C^{0.70}.
- Consequence for PC-296: the route "prove Conjecture 6 ⇒ Γ̄_4 ≠ Σ_4" is closed. Majenz's quantum
  inequality (arXiv:1810.10436, Thm 2.9: I(A:C|B) = I(B:C|A) = 0 ⇒ I(C:AB) ≤ I(C:D) + I(A:B|D)),
  described there as "a step towards proving" the conjecture, is a quantum version of the
  conditional inequality (I4′); by KR it has no unconditional extension with multipliers even for
  classical distributions. It does not settle whether rays I/II are approachable: the family tends to
  a point with C = G = 0, not to a point with C = 0 and G > 0.
- Literature check for prior notice of this: not found in the report, in Majenz 2018 (still calls it
  a step towards a proof), or in a quick web search. Needs a final check before any claim of novelty.

### Novelty check and write-up (21:20–21:45)

- Second Advanced Research report (novelty check, shared in the chat): no source found that states
  that LW Conjecture 6 is false, links it to Kaced–Romashchenko, or calls the LW/Majenz inequality
  essentially conditional; no published test, counterexample or erratum for BCWW (4.6); the (I4′)
  connection, the C − G = Ingleton identity and the Table 1 misprint were not found noted anywhere.
  Closest prior statement: Ibinson–Linden–Winter (arXiv:quant-ph/0611057, Sec. VII) doubted the
  heuristics but kept the conjecture open. Search was targeted, not exhaustive.
- All quotes used in RESULTS.md re-checked against the papers (LW 2005 Sec. 6; Majenz 2018;
  ILW Sec. VII; KR 2013 Theorem 3 and (I4′); BCWW Sec. 4.2).
- New exact facts while writing up:
  - LHS of (4.6) = −Ingleton(AB;CD) − I(C;D|B) (coefficient check), so (4.6) ⇔
    Ingleton(AB;CD) + I(C;D|B) ≥ 0.
  - Max of the (4.6) LHS (ΣS = 1) is 0 over Σ_4 with the six A,B,C,D Ingleton instances and over
    Σ_4 with all 30 purified instances (the stabilizer cone); over Σ_4 it is 1/23 (LP).
  - In the five-atom counterexample I(C;D|B) = 0 and Ingleton(AB;CD) = −(1/5)ln(3^9/2^14) exactly.
  - Sample exact check of Result 1: κ1 = κ2 = κ3 = 100, ε = 1/1000 gives Conjecture-6 LHS = −1.204e-6.
- Wrote `RESULTS.md` (polished note with statements, proofs, citations and reproduction commands).

### Zhang–Yeung block, hour 1 (21:30–21:45)

- Code check (theorem): Zhang–Yeung holds for all classical distributions. `code/classical_zy.py`:
  max ZY/ΣS over optimized distributions = 1.2e-16 ({0,1}^4, 30 restarts) and −1.1e-15 ({0,1,2}^4) ✓.
- Placement trick: the state space with local dimensions (d_A,…,d_E) under a party permutation is the
  space with permuted dimensions, so running ZY on every placement of the large factor covers all
  inequivalent ZY instances (S_5 orbit) for these dimension patterns.
- **Optimizer problem found and fixed:** with scipy's default L-BFGS-B tolerances the runs stopped
  after 10–90 iterations (relative ftol), far from convergence at small objective values. Fixed by
  ftol = 1e-16, gtol = 1e-11, maxfun = 4·maxiter (now 1000–3600 iterations per restart). This
  affects the earlier distance-to-ray and Zhang–Yeung numbers (they were under-converged); the
  LW-ratio and (4.6) findings are unaffected (they rest on found violations and exact families).
- Converged Zhang–Yeung search (max ZY/ΣS; positive would be a violation; smallest effect we would
  count: > 1e-6 and confirmed in 50 digits):

  | dimension patterns (all placements) | restarts each | max ZY/ΣS |
  |---|---|---|
  | (2,2,2,2,2) with one factor 4, 8 or 16 (15 runs) | 30 | between −3e-14 and −3e-16 |
  | (3,3,3,3,3) with one factor 9 (5 runs) | 12 | between −6e-13 and −4e-14 |
  | (3,3,3,3,3) | 40 | −2.9e-14 |
  | (4,4,4,4,4) | 12 | −1.2e-13 |

  No violation: the maximum is 0 (attained by states where both sides vanish). Consistent with
  Cadney–Linden–Winter 2012, now up to local dimension 16 on one party and 4 on all five.
- Converged distance to rays (stabilizer baseline: ray I 1/9 = 0.1111, ray II 1/17 = 0.0588):

  | dims | ray I | ray II |
  |---|---|---|
  | (2,2,2,2,4), (2,2,2,2,16) | 0.1429 (1/7) | 0.0714 (1/14) |
  | (3,3,3,3,3) | 0.1265 | 0.0699 |
  | (3,3,3,3,9) | 0.1265 | 0.1111 (stuck) |
  | (4,4,4,4,4) | **0.1111 = 1/9** | 0.0714 |

  At (4,4,4,4,4) the optimizer reaches exactly the stabilizer value for ray I (Ingleton ≈ 0 at the
  optimum) but never goes below it; ray II stays above its baseline. No sign of approach.
- Structured starts (21:45–22:05): Zhang–Yeung from Ingleton-violating optima ((4.6) and LW-ratio
  optima at (2,2,2,2,4), noise 0.05/0.2/0.5, 10 restarts each): max ZY/ΣS between −9e-15 and
  +3.6e-15 (rounding level, below the 1e-6 threshold) — no violation. At (4,4,4,4,4) starting from
  the ray-I optimum (noise 0.02/0.1/0.3): ZY max ≈ −3e-13; distance to ray I stays exactly 1/9.
  (Three runs failed: an old result file without stored state.)
- Problem with the ZY/ΣS objective: its maximum 0 is attained by trivial states where both sides
  vanish, which attract the optimizer. New objective `zyratio` = 2I(C;D)/[I(A;B) + I(A;CD) +
  3I(C;D|A) + I(C;D|B) + δ]; a violation means a value > 1. First test: max = 1 (saturation, not
  exceeded) at (2,2,2,2,4) and (3,3,3,3,3).

Plan for hour 2 (22:30–23:30): `zyratio` over all placements and larger dimensions, report the
maximum with full digits; verify anything > 1 + 1e-6 in 50 digits; update README/RESULTS.

- 22:00 Owner posted the submission as issue #68 (OpenRSI-Foundation/physics-commons). Intake bot
  comment: automatic check of commit 6646f1a queued. Note: that commit predates the optimizer fix,
  so its ray-distance sentence in RESULTS.md uses under-converged numbers; the two counterexamples
  are unaffected.

### Zhang–Yeung block, hour 2 (22:20–22:35)

- `zyratio` (converged), max over restarts (16 per placement for qubits+4/16, 30 at (3,3,3,3,3),
  8 per placement for qutrits+9, 8 at (4,4,4,4,4)): every run 1 − (4.4…7.5)·1e-10; overall max
  1 − 4.41e-10 at (4,4,4,4,4). The deficit equals the δ = 1e-9 regularizer in the denominator
  (equality cases), so ZY is saturated but never exceeded. No candidate to verify.
- RESULTS.md: replaced the under-converged ray paragraph with the converged numbers and the ZY
  result, marked as numerical side results outside the claim of #68. README updated to match.

### Independent review and fixes (22:40–23:10)

- A separate reviewer agent (no access to how the work was produced) re-ran all scripts, re-derived
  both identities and both families with its own code, read every cited source (all reachable) and
  confirmed every quote. Verdict: not OK to freeze until one blocker was fixed; all numbers survive.
- Blocker (fixed): RESULTS.md called Σ_4 ∩ {six A,B,C,D Ingleton instances} "the stabilizer cone".
  Wrong: LMRW Theorem 13 needs the Ingleton inequality "and all its permutations" — 30 instances in
  the purified 5-party picture; the six-instance cone has extreme rays whose S_5 images violate
  Ingleton. `code/lp_baseline.py` now computes both; the numbers are unchanged (ray I 1/9, ray II
  1/17, max of (4.6) = 0 on both cones). Verified the ray-I minimizer (2,2,1,1,2,…,2,1) is an S_5
  image of LMRW's ray 0 (realized by their stabilizer state ψ0; LMRW Table 1 read via WebFetch).
- Other fixes: S_5-orbit remark removed from the novelty claim (LMRW already list rays up to
  permutation); KMMN25 hedge removed (Corollary 1 confirmed by the reviewer); asymptotics written
  as −2ε² + 4(κ1+κ2−1)ε³ + O(ε⁴), valid for any real κ; "equivalently" for Majenz changed to "in
  particular"; LW Theorem 1 described as the quantum analogue of (I4′); classical (4.6) optimum
  corrected to 0.00599 (quantum 0.00619); side facts relabelled S1–S3; (S3) now shows the
  5-party → 4-party conversion and that S(CD) = 4 is the only single-entry change of the printed
  row giving an extreme ray (checked); restart counts and the stuck ray-II run stated; reproduction
  block completed (lp_baseline.py, classical_lw.py, pycddlib >= 3); search.py docstring corrected
  (basic_min is recorded, not enforced; all objectives listed). Additional exact sample:
  κ = 10⁴, ε = 10⁻⁷ gives Conjecture-6 LHS = −1.992e−14 (checked).
- Re-check by the same reviewer after the fixes: "OK to freeze" (all items fixed; committed
  bytecode removed afterwards, .gitignore added).
- Frozen version for #68: commit ba895aa0aa5aa3e69a3c3ba323568c610bd20a58 (`ba895aa`). Pushing the tag pc-296-v1 from this session
  was refused by the git proxy (HTTP 403), so the frozen version is referenced by its commit
  permalink; the owner can add the tag as a GitHub release if wanted.
