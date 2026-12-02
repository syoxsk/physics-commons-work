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
