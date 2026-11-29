# Article Writing & Dual-Scorer Audit System (`writing_score/`)

This directory archives the quantitative manuscript writing, zero-leak exposition, and automated audit system (`C1–C96`) accompanying [`article_current/main.pdf`](../article_current/main.pdf).

## Components

- [`SKILL.md`](SKILL.md): Complete specification of the 24-axis 1000-point rubric, 4 mandatory pass/fail hard gates (`Gates A–D`), and reader-first zero-leak exposition rules.
- [`scripts/score_article.py`](scripts/score_article.py): Quantitative 24-axis scorer enforcing Gates A–C (bidirectional Zettelkasten notation sync, clean build with zero `Overfull \hbox` / zero defensive or wrapper-notation leaks, and bibliographic citation integrity).
- [`scripts/strict_audit.py`](scripts/strict_audit.py): Article-agnostic second reader audit across four categories:
  - `[L]` Detail leaks (`35` pts): provenance/tooling talk, raw enumeration counts, defensive hedges, overlong parentheticals, and forward macro uses;
  - `[M]` Communication mode (`30` pts): display equations vs. word walls, inline-math density, figure-to-equation pairing, and visual coverage;
  - `[S]` Story (`20` pts): verification that required physical claims appear in reader language where needed (configured via [`story_article.json`](story_article.json));
  - `[J]` Jargon placement (`15` pts): keeping formal homotopy/pAQFT vocabulary inside the foundations chapter and `Background Card` / summary blocks.
- [`references/comment-evolution-log.md`](references/comment-evolution-log.md): Chronological rule-evolution ledger (`C1–C96`) distilled from author review comments.
- [`references/zettelkasten-notation-ledger.md`](references/zettelkasten-notation-ledger.md): Canonical symbol, index-variance, and sign ledger synchronized between the manuscript and the Zettelkasten vault.

## Running Both Audits

From the repository root:

```bash
python3 writing_score/scripts/score_article.py article_current/main.tex
python3 writing_score/scripts/strict_audit.py article_current/main.tex \
  --story writing_score/story_article.json \
  --math-files sec5_paqft_transfer \
  --skip-files appendix_conventions
```

Current scores on [`article_current/main.tex`](../article_current/main.tex):
- **24-Axis Quality Score:** `1000.0 / 1000.0 [PASS]` (`Gates A, B, C: PASS (0)`)
- **Strict Reader Audit:** `92.0 / 100.0` (`L: 35.0/35`, `M: 22.0/30`, `S: 20.0/20`, `J: 15.0/15`)

## The rewrite (`article_rewrite/`)

[`article_rewrite/article_rewrite.pdf`](../article_rewrite/article_rewrite.pdf) is the reader-first rewrite in the
requested chapter order (Ward identities → DR and the working definition of $s_n$ → Costello BV → quantum twist map →
one loop diagram by diagram → all loops → foundations → $\mathcal{N}=4$ → appendices). Its story spec is
[`story_rewrite.json`](story_rewrite.json):

```bash
cd article_rewrite
python3 ../writing_score/scripts/score_article.py main.tex
python3 ../writing_score/scripts/strict_audit.py main.tex --story ../writing_score/story_rewrite.json \
  --math-files ch08 --skip-files appendix_a
```

Current scores (stricter audit that also reads footnotes, captions, theorem titles and prose beside displays): 24-axis `1000.0 / 1000.0 [PASS]`; strict reader audit `98.5 / 100.0` (`L 35`, `M 28.5`, `S 20`,
`J 15`; the two remaining findings sit in Proposition `prop:letter-grading-invariance`, awaiting the author).

On `article_current/` (438b575) the stricter audit reads `88.0 / 100.0`: 45 inline-math paragraphs, two long footnotes and several count phrases in captions and theorem titles.
