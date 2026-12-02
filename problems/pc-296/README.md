# PC-296 — Universal linear inequalities for the quantum entropy cone

Physics Commons page: https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-296
Status: **in progress** — computational study, no claim yet.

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

- Σ_4: 76 extreme rays, 16 orbits under S_4, 8 orbits under S_5 (with purifier). The two open
  classes (Linden–Winter rays I and II) contain 40 of the 76 rays. Details in [log.md](log.md).

## Reproduction

```
pip install pycddlib   # needs cddlib and gmp (Ubuntu: libcdd-dev libgmp-dev)
python3 code/enumerate_rays.py 3
python3 code/enumerate_rays.py 4
```

## Sources used

- Problem page and task package (gated): https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks
- N. Linden, A. Winter, Commun. Math. Phys. 259 (2005) 129, arXiv:quant-ph/0406162 (via the literature report)
- N. Linden, F. Matúš, M. B. Ruskai, A. Winter, arXiv:1302.5453 (via the literature report)
