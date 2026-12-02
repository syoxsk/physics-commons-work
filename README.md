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

## License

Code: Apache License 2.0 (see [LICENSE](LICENSE)).
