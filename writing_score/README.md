# Article Writing & Dual-Scorer Audit System (`writing_score/`)

This directory archives the quantitative manuscript writing, zero-leak & notation-economy exposition, and automated audit system (`C1–C106`) accompanying [`article_current/main.pdf`](../article_current/main.pdf) and [`article_rewrite/article_rewrite.pdf`](../article_rewrite/article_rewrite.pdf).

## Components

- [`SKILL.md`](SKILL.md): Complete specification of the 24-axis 1000-point rubric, 4 mandatory pass/fail hard gates (`Gates A–D`), and reader-first zero-leak, unconditional first-appearance symbol definition, pedagogical analogy isolation, epistemic order, and notation-economy rules (`C1–C106`).
- [`scripts/score_article.py`](scripts/score_article.py): Quantitative 24-axis scorer enforcing Gates A–C (bidirectional Zettelkasten notation sync, clean build with zero `Overfull \hbox`, unconditional front-matter first-use symbol definitions, zero `"unmarked"`/`"untwisted"`/combinatorial/canonicalization/`LIM` detail leaks, zero premature presuppositions before definition, `algebraic (local, non-propagating)` clarity, strict §2.2 dilatation-analogy isolation, and bibliographic citation integrity).
- [`scripts/strict_audit.py`](scripts/strict_audit.py): Article-agnostic second reader audit across five pillars:
  - `[L]` Detail leaks (`25` pts): provenance/tooling talk, internal negative-contrast jargon (`unmarked`, `untwisted`), combinatorial/slot/canonicalization leaks (`ordered BPS`, `slot order`, `largest free index`, `normal-form network`, `LIM`), premature presuppositions (`defined as they are`, `why define ... this way`), unexplained `algebraic retraction`, raw and `$N$`-wrapped enumeration counts, defensive hedges, overlong parentheticals/footnotes, symbol-local front-matter & body forward macro uses, and prose forward `\eqref` jumps;
  - `[N]` Notation economy (`20` pts): total custom-notation budget (`:=` symbols + custom preamble macros), colliding redefinitions of core symbols, reducible single-letter/momentum/skew aliases, dead one-off `:=` shorthands, and local shorthands escaping local proof scope (`<= 45` lines);
  - `[M]` Communication mode (`25` pts): display equations vs. word walls, inline-math density, figure-to-equation pairing, and visual coverage;
  - `[S]` Story (`15` pts): verification that required physical claims (including physical coupling shifts vs. exact coordinate redefinitions and natural $\hbar^n\delta S_n, \mathcal{O}_n$ variations) appear in reader language where needed (configured via [`story_article.json`](story_article.json));
  - `[J]` Jargon placement (`15` pts): keeping formal homotopy/pAQFT vocabulary inside the foundations chapter and `Background Card` / summary blocks.
- [`references/comment-evolution-log.md`](references/comment-evolution-log.md): Chronological rule-evolution ledger (`C1–C106`) distilled from author review comments.
- [`references/zettelkasten-notation-ledger.md`](references/zettelkasten-notation-ledger.md): Canonical symbol, index-variance, and sign ledger synchronized between the manuscript and the Zettelkasten vault.

## Running Both Audits (`article_current/`)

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
- **Strict Reader Audit:** `93.5 / 100.0` (`L: 25.0/25`, `N: 20.0/20`, `M: 18.5/25`, `S: 15.0/15`, `J: 15.0/15`)

## Running Both Audits (`article_rewrite/`)

[`article_rewrite/article_rewrite.pdf`](../article_rewrite/article_rewrite.pdf) uses [`story_rewrite.json`](story_rewrite.json):

```bash
cd article_rewrite
python3 ../writing_score/scripts/score_article.py main.tex
python3 ../writing_score/scripts/strict_audit.py main.tex --story ../writing_score/story_rewrite.json \
  --math-files ch08 --skip-files appendix_a
```
