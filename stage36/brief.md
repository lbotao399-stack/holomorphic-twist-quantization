# Stage 36: answering the author's calculation audit, common brief

The author asked Claude (2026-12-02) to verify and complete the calculations listed in
`CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md` (repository root; also tagged in situ as `% [CLAUDE-AUDIT: ChX-Y]` in
`article_current/*.tex`, which equals their live folder ~/.gemini/antigravity/scratch/holomorphic-twist-article at
commit 3b685d2). The author approved starting them. Read that request file in full first; your items are named in
your own brief.

## Standards
- Compute from the bare four-dimensional component action of the author's Chapter 5
  (`article_current/sec3_action_gauges.tex`, eqs. (5.2)–(5.5): conventions C135, ∇ = ∂ − igV, δφ = −igc tφ,
  s c = +(g/2)Ccc, S_L/S_R only, gauge path (σ, t, t′, t″) ∈ [0,1]⁴ per C136). Our rewrite's ch05_twist_map.tex is a
  faithful port of it.
- Exact arithmetic (rationals, log 2, log 3, log(3/2), π) wherever possible; every claimed equality verified two ways
  (independent engine, or analytic + numeric). Runnable scripts with fixed seeds; record versions.
- Our engines (read READMEs; they compute in C111 — convert g ↦ −g on odd-g terms and say so):
  heat kernel: stage31/oneloop (ol_engine.py), stage33/checks/oneloop_product (kernels.py: open indices, G0 and GS,
  transport U; conventions.py), stage35/ch06_explicit (per-graph splitting of all pairs, std/split), stage34
  (gauge_family σ-family, complex_rep, abelian); DR-BMHV: stage25 (bmhv.py + quartic gluon vertex added in
  stage35/ch03_explicit), stage26 (fp.py, density, allorders, exact; chiral/ = sterile-partner scheme),
  stage35/ch03_explicit. The author's scripts: article_current/checks/{enumerate_konishi_open.py,verify_ch06_all_pairs.py}.
- Sign lesson (stage31/konishisign/README.md): engines use exp(+S/ħ) with a compensating source sign; the printed
  Q_1 sign is correct; always check source normalization.

## Memory and processes (HARD RULE; the machine has 25.8 GB and several agents run)
At most ONE heavy process of yours at a time, ≤ 1.5 GB resident; measure a small case first (`/usr/bin/time -l`);
stream/chunk; no Mathematica unless your brief allows it; check `memory_pressure` before each heavy run (wait if free
< 25 %, via a background run + polling its own output, never foreground sleep). Never kill or touch processes you did
not start.

## Deliverables (in your own subfolder of stage36/)
README.md answering each audit item you own: verdict (confirmed / corrected / completed / open), exact results,
how verified, and every discrepancy with the author's text (equation label + what it should say); runnable scripts;
outputs (JSON); a LaTeX fragment `<item>.tex` in the article's style (C129–C137 rules: no Γ/1PI, no s_4, no
Slavnov–Taylor, no "action principle", \fxi ξ legs, \hchg red on σ/t/t′/t″-dependent factors, footnotes for remarks,
figure+equation pairing, banned words) ready to integrate.
Do NOT edit article_rewrite/ (another agent is editing it) or article_current/ (the author's). Do not commit or push.
