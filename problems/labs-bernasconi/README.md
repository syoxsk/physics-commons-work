# Problem 19 — Low-autocorrelation sequences in the Bernasconi model

Physics Commons page: https://openrsi.foundation/openrsi-physics/#task-labs-bernasconi
Status: **in progress** — best so far n = 527, E = 23527, F ≈ 5.902 (checker: valid, milestone L0); record not beaten.

## Problem

Find a ±1 sequence of length n ∈ {451, 455, 493, 527} whose aperiodic autocorrelation energy

E = Σ_{k=1}^{n-1} C_k²,  C_k = Σ_{i=1}^{n-k} s_i s_{i+k}

is below the best published value (equivalently, a larger merit factor F = n² / 2E).

## Record to beat (from the problem page; re-evaluated exactly by the task)

| n | E (record) | F | Source |
|---|---|---|---|
| 451 | 12625 | ≈ 8.05 | Pšeničnik et al., arXiv:2607.09688 (2026) |
| 455 | 13043 | ≈ 7.94 | Pšeničnik et al., arXiv:2607.09688 (2026) |
| 493 | 15622 | ≈ 7.78 | Pšeničnik et al., Digital Signal Process. 165, 105316 (2025) |
| 527 | 19343 | ≈ 7.18 | Pšeničnik et al., Digital Signal Process. 165, 105316 (2025) |

These are the record lines as stated on the Physics Commons problem page; we have not yet opened the papers themselves.

## Result

Best so far: n = 527, E = 23527, F = 277729/47054 ≈ 5.902 (`submission/sequences.json`, checker output in
`check_output.txt`). Far from the record E = 19343 and from F = 7 (E ≤ 19837).

## Method

Our own C program `code/labs.c`: memetic search (population, uniform crossover, mutation) whose
local step is either tabu search or a self-avoiding walk, in the skew-symmetric subspace (only even
shifts change, odd C_k = 0) and optionally the full space. Details and all runs in [log.md](log.md).

## Reproduction

```
gcc -O3 -march=native -o labs code/labs.c
./labs -verify -n 527
./labs -n 527 -mode skew -saw -walk 20000 -pop 8 -time 1140 -seed 5 -out prod_skew
```
Run logs are in `runs/`. Results depend on the machine speed (time limit), so reruns differ.

## Sources used

- Problem page: https://openrsi.foundation/openrsi-physics/#task-labs-bernasconi
- Method prose (abstracts only, no sequence tables): arXiv:2409.07222, arXiv:2607.09688
