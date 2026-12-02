# Integration brief (round 5): put the Stage 34–36 results and the audit corrections into the rewrite

All audit computations requested by the author (`CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`, repository root) are
done. Each result folder has a README with "Answer to audit …" sections and drop-in LaTeX fragments:
- stage34/gauge_family (σ-family s₁ all pairs; audit Ch6-1; Konishi CT sign), stage34/complex_rep (complex R, W ≠ 0
  operator renormalization), stage34/abelian (reductive g, FI, kinetic mixing);
- stage36/ch6_0_3 (Ch6-0 audit of the author's scripts, D1–D6; Ch6-3 all-pairs along (t,t′) with primitives),
  stage36/ch6_2_4_5 (Ch6-2 derivative UV: lem:cut-scaling; Ch6-4 g³ external-V graphs; Ch6-5 lem:contact-matching),
  stage36/ch3_1_4 (Ch3-1 single-Majorana γ5 replay; Ch3-4 g³ complex R, restoring counterterm),
  stage36/ch3_2_3_5 (Ch3-2 glueball g³ boxes, 𝓑_glue g/2, three-gluon pole; Ch3-3 off-shell; Ch3-5 non-BPS),
  stage36/ch7_1 (thm:path, u_t graph formula, gauge independence of s₂ along the path), stage36/ch8_1 (already
  integrated as ch07c_deformations.tex).
Read the READMEs of your items in full; use the exact values and labels there. Where a README corrects the article,
apply the correction to OUR text (and keep a short note in your report). Never edit article_current/ or the author's
live folder.

Rules: `notes/brief_polish3.md` (incl. UPDATE: C135 signs, C136 \hchg, C130 \fxi, C132 footnotes, C129 bans) and C137
(comment log line 143). Proof standard: proved statements as theorems/propositions with proofs; computed statements
with "computed/verified" wording and the check; open items as remarks and in ch10's open directions (positive
language). Keep all labels referenced elsewhere (grep before removing). Figures+equations preferred; physical language.
The author's live folder was unchanged at 2026-12-02 09:22 (= source_live3); diff it again at the end for your files.

Each agent edits ONLY its own files (listed in its brief). Do NOT run latexmk on main.tex (compile standalone test
files; delete them). Memory: one process ≤ 1.5 GB. Targets: strict audit 0 findings; scorer no message on your files;
standalone build 0 errors / 0 Overfull; `python3 notes/check.py` clean. Do not commit.
