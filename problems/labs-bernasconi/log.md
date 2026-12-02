# Work log — Problem 19 (labs-bernasconi)

Times are Europe/Berlin.

## 2026-12-02

- 13:20 Folder created. Problem statement and record lines taken from the Physics Commons problem list
  (`data/commons.json` in https://github.com/OpenRSI-Foundation/openrsi-physics).
- Waiting for: problem package (`task.md`, checking program) from the gated Hugging Face dataset
  `OpenPhysics-Bench/openphysics-bench`, folder `labs-bernasconi/`.
- Compute available: 2 CPU cores, 8 GB RAM; long jobs are stopped a few minutes after each reply,
  so searches run in chunks with checkpointing.

- 13:35 Hugging Face access granted; package `tasks/labs-bernasconi/` downloaded from the gated dataset
  `OpenPhysics-Bench/openphysics-bench`. The package itself is NOT copied into this repository
  (gated data; redistribution would bypass the access gate).
- Key rules from `task.md` (freeze date 2026-11-05):
  - submission: `sequences.json`, 1–4 entries, at most one per length in {451, 455, 493, 527}, ≤ 8192 bytes;
  - we must implement our own search; no seeding from published incumbent strings, answer tables,
    supplementary sequence files, author solver repositories or previous solutions;
  - method references (prose only): arXiv:2409.07222 and arXiv:2607.09688;
  - no sources dated after 2026-11-05.
  - Scoring per length: L1 needs F ≥ 7; L3 (improvement) needs E < R; record lines
    R = 12625 / 13043 / 15622 / 19343 for n = 451 / 455 / 493 / 527.
- 13:36 Pipeline test: random sequence from `starter.py --length 527 --seed 1`.
  Prediction from theory: for i.i.d. random spins E[C_k²] = n − k, so E[E] = n(n−1)/2 = 138,601,
  with Var(E) ≈ Σ 2(n−k)² ≈ 2n³/3, std ≈ 9,880; F ≈ 1.
  Measured: E = 151,027 (+1.26 σ, consistent), F = 277729/302054 ≈ 0.919, checker milestone L0, score 0, valid.
  Checker and submission format work.
