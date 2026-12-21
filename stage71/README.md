# Stage 71. Evidence for the existing rubric

[Score](../SCORE.md) · [Included sources](../article_current/main.tex#L248-L261) · [Archived output](../article_current/main.pdf) · [Rebuild test](build.py) · [Recorded result](build.log)

The November score predates [the December 2 tree](https://github.com/lbotao399-stack/holomorphic-twist-quantization/commit/3b685d2). No manuscript file was edited. The source and compiled artifact in `article_current` can be checked independently of the earlier monograph.

| Historical stage | Locations in the included source | Limit of this check |
|---|---|---|
| [22](../stage22/README.md) | [Extended symmetry, restriction and transfer](../article_current/sec6_existence.tex#L22-L100), [quartic terms](../article_current/sec4_diagrams.tex#L778) | The source includes the statements. The later source and gauge argument is [separate](../stage43/README.md). |
| [23](../stage23/README.md) | [Operator comparison](../article_current/sec7_supercharge.tex#L16), [physical charge through order three](../article_current/sec7_supercharge.tex#L130-L150), [Konishi amplitudes](../article_current/sec4_diagrams.tex#L276) | The original component and whole-path certificates remain separate. |
| [24](../stage24/README.md) | [Pair table](../article_current/sec4_diagrams.tex#L536), [fan formula](../article_current/sec7_supercharge.tex#L334) | The graph-by-graph tests on the 64 two-loop words and the five-loop Wick controls in sections 2c–2f of the historical README are not contained in this source. |
| [25](../stage25/README.md) | [Spin projection](../article_current/sec3_dr_oneloop.tex#L165), [sourced pole identity](../article_current/sec3_dr_oneloop.tex#L203), [field-strength pairs](../article_current/sec3_dr_oneloop.tex#L273), [jets](../article_current/sec3_dr_oneloop.tex#L526) | The 716 historical component tests and separate pole tables still require their own replay. |

**G1.** Partial self-assessment 3/5. The older 1.5/5 credited the source through Stage 23. Central results from both subsequent stages now occur in the same reproducible document. The remaining two points are withheld because full coverage of every Stage 22–25 result has not been established. This is a judgment about documentation under the original rubric. The build does not certify a mathematical statement.

**G3.** No external credit. [The related paper](https://arxiv.org/abs/2611.24160) uses the comparison as an input. The [December 21 check of repository pull requests](https://github.com/lbotao399-stack/holomorphic-twist-quantization/pulls?q=is%3Apr) found no submitted review of the proof. A local rerun by the same contributor supplies reproducibility evidence only.

## Reproduction

Use pdfTeX 1.40.27, TeX Live 2025, the New PX fonts and PyMuPDF 1.27.2.2. From the repository root run

```sh
python3 -B stage71/build.py | diff -u stage71/build.log -
python3 -B stage42/score.py
```

The script follows the source inclusions and checks thirteen named anchors. In a new temporary directory it copies the original TeX files and figures and runs three passes with shell escape disabled. Both PDFs have 119 pages. Numbered objects 1 through 3836, including all compressed streams, agree. The leading 2,924,954 bytes are identical. Object 3837 represents the same date in local time and UTC. The cross-reference stream has different document IDs, compressed length and offsets. Every uncompressed offset is checked against the actual object header. The two files differ bytewise. No output of this test replaces the tracked file.
