# physics-commons-work

Work on open physics problems for [OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons):
problem attempts, checker output, work logs and reproducible code.

Owner and credited contributor: Sebastian Krausch (Independent researcher), GitHub `syoxsk`.
Tools used: Claude (Anthropic) as an AI assistant; commits made by the assistant are authored as "Claude".

## Layout

```
problems/<problem-id>/
  README.md          result, method, sources, reproduction commands
  log.md             work log: what was tried, what failed, commands, numbers
  submission/        exactly what the problem's checking program reads
  check_output.txt   full output of the checking program on that submission
  code/              code that produces the submission
```

Each problem folder is self-contained, so it can be linked directly from a Physics Commons issue.

## Attempts

| Problem | Folder | Status | Issue |
|---|---|---|---|
| PC-296 — Universal linear inequalities for the quantum entropy cone | [problems/pc-296](problems/pc-296) | negative result submitted; rays I/II still open | [#68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68) |
| Problem 19 — Low-autocorrelation sequences in the Bernasconi model | [problems/labs-bernasconi](problems/labs-bernasconi) | closed — best F ≈ 5.99 at n = 527, record not beaten | not submitted |

## Rules we follow

- Cite only sources we actually opened (URL, arXiv or DOI). No invented citations, results or quotes.
- Follow every rule in the problem's `task.md` (answer format, limits, forbidden sources, cut-off dates).
- Every number in a README is reproducible from the code and data in the same folder.
- Partial or negative results are reported as such, stating clearly what is proved and what is not.
- Nothing is posted to Physics Commons without the owner's explicit approval.

## Before a submission (agreed 2026-12-02)

1. Freeze: all runs finished and converged; every number in the write-up re-computed from the final
   code; log closed. No "updated numbers will follow".
2. Independent check: a separate reviewer that has not seen the work re-runs the verification
   scripts and checks every claim against its source. Post only if nothing is found.
3. Fixed version: the issue links to a frozen commit permalink (github.com/…/tree/<full SHA>/…) or a tag,
   not the moving branch; later work goes into the log and never changes what reviewers are checking.
4. Secondary results stay out: open or purely numerical side results go into a clearly separate
   "ongoing" section or a later issue.

## License

Code: Apache License 2.0 (see [LICENSE](LICENSE)).
