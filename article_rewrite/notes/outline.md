# Rewrite plan: chapter outline, source map, labels

Base: `source/` = the author's latest article (copied 2026-11-29 from the local article folder) plus the stage-28/29/30 drop-ins.
Target: `article_rewrite/main.tex` inputs `ch00_abstract … ch10_conclusion, appA_conventions, appB_two_loop, appC_enumeration`.
Preamble, macros, TikZ styles (`fpict, ffer, fbos, fhol, fcon, faux, fglu, fgho, fghoa, fcut, fvtx, fins`), theorem
environments (boxed breakable proofs), `summaryblock{Title}` are those of `source/main.tex` and are already in `main.tex`.
Figures `fig_*.pdf` are copied next to `main.tex` and can be reused with `\includegraphics`.

## Story (what the paper establishes)

1. Loop corrections to supersymmetry transformations of composite operators (the quantum supercharge $s_n$, $Q_n$)
   decide which classical BPS operators survive. They are defined through Ward identities / the renormalized quantum
   master equation of the operator-sourced action (Ch. 2), and computed directly in a familiar regulator (BMHV DR):
   the complete one-loop $Q_1$ of every renormalizable $\mathcal N=1$ gauge theory (Ch. 3).
2. Costello's proper-time BV formalism (Ch. 4) gives a regularization in which an explicit homotopy
   (standard gauge → intermediate → split gauge → contraction of the contractible sector) carries the physical theory to
   the holomorphic twist (Ch. 5).
3. At one loop the homotopy is visible graph by graph: every standard-gauge diagram of $Q_1$ deforms into split-gauge
   diagrams and then into the holomorphic triangle; the full sixteen-pair kernel is recovered (Ch. 6).
4. To all loops the physical pages $(\mathrm{BPS}_r,d_r)$ equal the holomorphic ones at a matched coupling
   $\bar W(\hbar)$; finite counterterms enter only through $\bar W(\hbar)$, which does not run (Ch. 7).
5. The mathematical foundations: pAQFT, prescription changes, renormalized canonical transformations, the universal
   one-loop bracket, the Konishi anomaly, and the Feynman integrals (log 3/2 cancellations, simplex densities,
   Hermite–Genocchi, fan integrals) (Ch. 8).
6. Extension: $\mathcal N=4$ one-loop superconformal structure (Ch. 9). Two loops and covariantization (App. B).

## Chapters, sources, new labels (old labels are kept for moved content)

| file | chapter | sources | section label (+ old aliases) |
|---|---|---|---|
| ch00_abstract | abstract | lead | – |
| ch01_intro | 1 Introduction | sec1_intro (lead rewrites) | `sec:intro` (+`sec:introduction` if present) |
| ch02_symmetry | 2 Symmetries in perturbative QFT: Ward identities and the quantum master equation | sec2_primer lines 1–238 (§2.1 Ward/SD/BV/regimes, §2.2 scale-invariance warm-up) | `sec:symmetry` + `sec:ward-bv-primer` |
| ch03_dr | 3 Dimensional regularization: the one-loop BV action and the one-loop supercharge of every N=1 gauge theory | sec2_primer lines 239–384 (BMHV SYM showcase, Δ0, amplitudes, restoring counterterm, full one-loop counterterm space) + sec3_dr_oneloop (all) + working definition of $s_n$ in a general scheme | `sec:dr` + `sec:dr-oneloop` |
| ch04_costello | 4 Costello's proper-time BV formalism | sec4_costello_primer (all) + sec5 lines 21–30 (Input costello) + sec5 lines 38–65 (Bogoliubov $\mathcal O_R[L]$, dg source pair, Prop amwi_op item (1) only) | `sec:costello` + `sec:costello-primer` |
| ch05_twist_map | 5 The quantum twist map: standard gauge → split gauge → holomorphic theory | sec3_action_gauges (all) + sec5 lines 31–36 (Input hpl), 66–80 (Input williams, Prop hol-source-finite), 82–158 (§7.2 dressing, gauge-interval homotopy, pushforward, three-stage summary) | `sec:twist-map` + `sec:action-gauges` + `sec:transfer` |
| ch06_one_loop | 6 The one-loop supercharge diagram by diagram | sec4_diagrams (all) + stage29 one-loop part (Lemma tree identities, Prop exact one-loop decomposition, Fig. s1-classes, DR remark) | `sec:one-loop` + `sec:diagrams` + `sec:certificates` |
| ch07_all_loop | 7 All loops: the physical supercharge equals the holomorphic one | sec6_existence (all) + sec7_supercharge lines 1–141 (§9.1–9.3) + stage28 (all) + stage29 all-loop part (first-order variation, homotopy lemma, Thm ct-independence) + stage30 (all) | `sec:all-loop` + `sec:existence` + `sec:supercharge` |
| ch08_foundations | 8 Mathematical foundations: BV-pAQFT, the universal bracket, and the Feynman integrals | sec5 lines 1–20 (functional spaces, antibracket, $\Delta_L$, intertwining, effective families) + SPG paragraph (line 38, first half) + Prop amwi_op item (2) as a new proposition + sec5 lines 159–308 (renormalized canonical transformations, universal bracket, consequences, Konishi literature normalization) + sec7 lines 142–246 (fan integrals on $R_n$, Kirchhoff map, letter-grading invariance) + a new subsection on the Feynman integrals met in the paper | `sec:foundations` + `sec:paqft-transfer` + `sec:review` |
| ch09_n4 | 9 Extended supersymmetry: one-loop superconformal structure of N=4 SYM | repo `n4/` (README, definitions.md, results) | `sec:n4` |
| ch10_conclusion | 10 Conclusion | sec8_conclusion (lead) | `sec:conclusion` |
| appA_conventions | A Conventions | appendix_conventions | `app:conventions` |
| appB_two_loop | B Two loops and covariantization | appendix_dr_higherloop + covariantization material (Prop covariant completion `prop:bmhv-covariant` stays in Ch.3 but App. B develops the argument; gauge dressing stays in Ch.6; iterated covariant collapse `prop:connection` stays in Ch.7) | `app:two-loop` + `app:dr-higherloop` |
| appC_enumeration | C Admissible weight enumeration | appendix_def | `app:def` |

Cross-references: any label defined in `source/*.tex` may be referenced; after the rewrite it is defined in the file that
absorbs its content per this table. Prop `amwi_op` keeps its label in Ch.4 with item (1) only; Ch.8 defines the
prescription-change covariance as `prop:spg-covariance` (references to "Proposition amwi_op(2)" become
`prop:spg-covariance`).

## Global writing rules (from `write-article` and `article-write-and-score`)
See `notes/brief_common.md`.
