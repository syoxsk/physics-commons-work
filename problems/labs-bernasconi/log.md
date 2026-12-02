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

- 13:40 Wrote `code/labs.c` (our own C solver): memetic search with tabu search, free and
  skew-symmetric modes. Verified the incremental energy against direct computation after
  2000 random moves (n = 101, 451, 527; both modes) — all ok; in skew mode all odd C_k stay 0
  (theorem for skew-symmetric sequences). Sanity: reproduces the Barker optima E = 6 (n = 13)
  and E = 5 (n = 11).
- Speed prediction for skew mode with only even k evaluated: cost per step halves, so
  generations per second should double. Measured: 2.7 vs 1.4 generations/s (×1.9). Consistent.
- Calibration at n = 527 (single seeds; differences between single runs are NOT significant):

  | run | mode | time | best E | F |
  |---|---|---|---|---|
  | cal_free | free tabu, iterfac 8 | 240 s | 27671 | 5.018 |
  | cal_skew | skew tabu, iterfac 8 | 240 s | 26039 | 5.333 |
  | sk_i8 | skew tabu, even-k, iterfac 8 | 300 s | 25735 | 5.396 |
  | sk_i32 | skew tabu, even-k, iterfac 32 | 300 s | 26399 | 5.260 |

- 13:55 Read the abstracts (method prose only) of arXiv:2607.09688 and arXiv:2409.07222: both
  search skew-symmetric spaces first and refine in the full space; 2607.09688 uses parallel
  self-avoiding walks plus Thompson sampling over partitions of the search space; both use GPUs.
- Added a self-avoiding walk (best unvisited neighbour, visited set via 64-bit Zobrist hashes),
  written by us from that idea.

  | run | mode | time | best E | F |
  |---|---|---|---|---|
  | saw20k | skew SAW, walk 20000, P = 8 | 300 s | 24223 | 5.733 |
  | saw100k | skew SAW, walk 100000, P = 8 | 300 s | 24759 | 5.609 |

  Target for milestone L1 at n = 527: F ≥ 7, i.e. E ≤ 19837; record E = 19343.

- 13:56–14:15 Production runs, n = 527, P = 8, walk 20000, 1140 s each (single seeds):

  | run | mode | best E | F | best found at |
  |---|---|---|---|---|
  | prod_skew (seed 5) | skew SAW | 23527 | 5.902 | 246 s, then no improvement for 15 min |
  | prod_s2f (seed 6) | skew SAW, free SAW after 840 s | 23919 | 5.806 | 150 s; free phase gave no improvement |

  Both runs stagnate after a few minutes while the population mean keeps creeping down:
  the population converges, so more time with this exact method will not close the gap to F = 7.
- Official checker on the prod_skew sequence (now in `submission/sequences.json`, output in
  `check_output.txt`): valid, level A, E = 23527, F = 277729/47054 ≈ 5.902, milestone L0.
- Points: `tests/check.py` prints a raw score on its own scale (here 16.341154 = 1153375/70581);
  the judge (`tests/judge.py`, `anchor_points`) maps raw 0/30/100 to points 0/20/100 linearly and caps
  by milestone (L0 10, L1 15, L2 20, L3 50, L4 100). For L0 that gives (20/9)(F−1), exactly the
  `task.md` table. Judged points for this sequence: 16.341154 × 2/3 = 10.894 → capped at 10, as
  predicted from `task.md`. Checker, judge and `task.md` are consistent.

- 14:30 Added the bandit layer to `code/labs.c` (`-bandit b`): arm = fixed values of the first b
  variables of a skew-symmetric sequence (s_0 = +1 by the sign symmetry E(−s) = E(s)), 2^(b−1) arms
  covering the whole skew space; each pull = one self-avoiding walk from a random start in the arm;
  arm choice by Gaussian Thompson sampling on the walks' best energies (pooled variance).
  Our idea "maps from our own runs"; arXiv:2607.09688 describes Thompson sampling over partitions
  in its abstract — implementation and partition scheme are ours. Re-verified incremental energy: ok.

### Plan for the 2-hour block (written before the runs)

- Hour 1: two independent bandit runs, n = 527, b = 7 (64 arms), walk 20000, 3300 s, seeds 11 and 12.
- Hour 2: decided after hour 1 (refine the top pools, or continue the bandit).
- Stopping rule, fixed in advance: fit E_best(t) = a − b·ln t by least squares to the improvement
  points (t in seconds) of the better run; extrapolate t* = exp((a − 19837)/b), the time to reach
  F = 7. If t* is longer than the remaining budget, stop Problem 19 after this block and move to
  PC-296 unless the owner grants more compute.

### Hour 1 results (14:26–15:21)

| run | best E | F | pulls | best found at |
|---|---|---|---|---|
| bandit11 | 24119 | 5.758 | 870 | 1578 s |
| bandit12 | 24223 | 5.733 | 870 | 2568 s |

- The bandit with single walks is weaker than the memetic search: 24119 after 55 min vs
  23527 after 4 min (prod_skew). Walks without recombination do not get as low.
- Do the arms carry information? Test fixed before computing: Spearman correlation of the 64 arm
  mean energies between the two independent runs; under "no arm effect" rho ≈ 0 with
  sd 1/sqrt(63) = 0.126, so effects below 2 SE = 0.252 are not seen. Measured rho = 0.122:
  no arm effect seen. Partitioning by the first 7 spins does not carry usable information here.
- Stopping rule (pre-registered) on the better run, bandit11: fit E_best = 25277.2 − 136.3·ln t,
  t* = exp((25277.2 − 19837)/136.3) ≈ 2.2·10^17 s (~7·10^9 years). Far beyond any budget →
  **stop Problem 19 after this 2-hour block.**
- Cross-check on the memetic run prod_skew: its fit through the early improvements
  (E = 31546.9 − 1454.4·ln t) predicts E ≈ 21311 at t = 1140 s; the run actually ended at 23527
  (no improvement after 246 s). That fit is falsified by its own run, so it gives no better outlook.
- Hour 2 decision: one last refinement — memetic SAW search seeded with our own best pools
  (bandit tops + memetic populations), both cores, then close Problem 19.

### Hour 2 (started 15:24)

- Refinement: memetic SAW, skew, P = 40, walk 20000, 3300 s; seed 21 starts from prod_skew population + bandit11 top 32, seed 22 from prod_skew population + bandit12 top 32.
- Launch error: seed 22 started before its init file was written (my shell command backgrounded
  the file creation together with the first run), so it began from random sequences (loaded = 0).
  Killed after ~10 min and restarted at 15:34 with the pool loaded (loaded = 40), time 2700 s.

### Hour 2 results (15:25–16:20)

| run | start pool | best E | F | best found at |
|---|---|---|---|---|
| refine21 | prod_skew pop + bandit11 top | 23527 | 5.902 | no improvement on the loaded best in 3300 s |
| refine22 | prod_skew pop + bandit12 top | 23183 | 5.990 | 451 s, then no improvement for 2250 s |

- New best: n = 527, E = 23183, F = 277729/46366 ≈ 5.990. Checker (now `submission/sequences.json`,
  `check_output.txt`): valid, level A, milestone L0, raw score 16.633093, judged points
  16.633093 × 2/3 = 11.09 → capped at 10. Matches the prediction from `task.md`.
- Same pattern as before: one improvement early, then stagnation of the population.

### Problem 19 closed (2026-12-02, 16:20)

- Per the pre-registered stopping rule (hour 1), work on Problem 19 stops here.
- Final best: n = 527, E = 23183, F ≈ 5.99 — 19.9 % above the record E = 19343 and 16.9 % above the
  F = 7 line (E ≤ 19837). No record beaten; nothing is submitted to Physics Commons.
- What we learned: skew-symmetric search with even-k evaluation is ~2× faster and better than free
  search at equal time; self-avoiding walks beat tabu search here; a bandit over prefix partitions
  showed no arm effect (rho = 0.122 < 0.252); with 2 CPU cores our search stagnates near F ≈ 6.
  The published records were found with GPU-parallel search (per the abstracts of arXiv:2409.07222
  and arXiv:2607.09688).
