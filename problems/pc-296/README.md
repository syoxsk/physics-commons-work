# PC-296 — Universal linear inequalities for the quantum entropy cone

Physics Commons page: https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-296
Submission: https://github.com/OpenRSI-Foundation/physics-commons/issues/68 (negative result, posted 2026-12-02)
Status: **in progress.** Two negative results are written up in [RESULTS.md](RESULTS.md) (main document for review);
the question about rays I and II is still open and being worked on.

## Question

For n ≥ 4 parties, does the closed quantum entropy cone Γ̄_n equal Σ_n, the cone cut out by strong
subadditivity and weak monotonicity, or is there a new unconstrained linear inequality?

## What we do

- **Step A (done):** exact enumeration of the extreme rays of Σ_4 and their symmetry classes.
- **Step B (running):** numerical study of how close entropy vectors of explicit states get to the two
  Linden–Winter rays I and II (the only open classes), as a function of local dimension, measured by
  the Linden–Winter trade-off; plus tests of proposed candidate inequalities on the same states.

Numerical results are not proofs. Everything here is reported as evidence, with dimensions,
optimizer and code stated.

## Results so far

- Σ_4: 76 extreme rays, 16 orbits under S_4, 8 orbits under S_5 (with purifier) — reproduces the known
  count. The two open classes (Linden–Winter rays I and II) contain 40 of the 76 rays.
- **Linden–Winter Conjecture 6 (2005) is false.** The binary family of Kaced & Romashchenko (2013,
  Claim 4), relabelled, is a family of diagonal 4-qubit states with I(A;C|B) = I(B;C|A) = 4ε³ + O(ε⁴),
  I(A;B|D) = 0 and I(C;AB) − I(C;D) = 2ε² + O(ε³) (nats), so no positive constants κ1, κ2, κ3 work.
  Exact computation in `code/kr_family.py`. Our optimizer found the same behaviour independently.
- **The candidate inequality (4.6) of Bao, Cao, Walter & Wang (2015) is false.** Counterexample: the
  uniform distribution on the atoms (A,B,C,D) ∈ {0000, 0001, 0010, 0100, 1011} (a diagonal 4-qubit state)
  gives left side (1/5)·ln(3^9/2^14) > 0. Exact check in `code/exact_counterexample.py`.
- Identity: I(A;C|B) + I(B;C|A) + I(A;B|D) − [I(C;AB) − I(C;D)] = Ingleton(AB;CD).
- Rays I/II themselves: no sign of approach up to local dimension 4 on all parties (distance never below the
  stabilizer value; no quantum Zhang–Yeung violation, max ratio 1 − 4.4e-10). Numerical side result only.
  Details for everything in [log.md](log.md).

## Reproduction

```
pip install "pycddlib>=3" sympy mpmath scipy numpy   # pycddlib 3.x API; needs cddlib and gmp (Ubuntu: libcdd-dev libgmp-dev)
python3 code/enumerate_rays.py 3
python3 code/enumerate_rays.py 4
python3 code/kr_family.py              # Conjecture 6 counterexample (sympy)
python3 code/exact_counterexample.py    # BCWW (4.6) counterexample (sympy)
python3 code/lp_baseline.py             # stabilizer baselines and (4.6) maxima (LP)
python3 code/search.py lw 2 2 2 2 4 40 5 out.json   # numerical search, see log for all runs
```

## Sources used

- Problem page and task package (gated): https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks
- N. Linden, A. Winter, Commun. Math. Phys. 259 (2005) 129, arXiv:quant-ph/0406162 (Theorem 1, Conjecture 6 checked in the paper)
- N. Linden, F. Matúš, M. B. Ruskai, A. Winter, arXiv:1302.5453 (Theorem 13, Table 1)
- N. Bao, C. Cao, M. Walter, Z. Wang, JHEP 09 (2015) 203, arXiv:1507.05650 (Sec. 4, ineq. (4.6); Table 1)
- T. Kaced, A. Romashchenko, IEEE Trans. Inf. Theory 59 (2013) 7149, arXiv:1207.5742 (Claim 4)
- C. Majenz, PhD thesis, arXiv:1810.10436 (Conjecture 2.8, Theorem 2.9)
