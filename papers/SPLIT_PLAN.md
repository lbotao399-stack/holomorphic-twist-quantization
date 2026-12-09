# Splitting the rewrite into three papers (author's request, 2026-12-05)

Author's words: "split into about 3 papers: I, II, and III, each no more than 40–50 pages.
I: DR at one loop or even 2 loops. Full computation as an independent understanding and examination.
II: just in physical Costello: one-loop and 2-loop full computation, with seeing all freedom.
III: exact proof of holomorphic twist and underlying pAQFT math, all freedoms, all renormalization, and further development."

Source: `article_rewrite/` at commit 3dbdd6e (330 pp; synced with the author's live article through C137; the live
folder was unchanged on 2026-12-05 00:46). Never edit `article_rewrite/` or `article_current/`; each paper lives in
its own folder and copies what it needs.

## Page rule
**Revised 2026-12-08 (author):** "no need to impose it so strongly ... set the limit to about 60, not 50"; diagram
computations are being recast in a 4-step presentation, which saves space. The limit below now reads about 60 pages.

Main text ≤ 50 pages (target 40–48) in the article's class/geometry (11pt, a4, same preamble), references included,
appendices included. Everything that is complete but too long (per-graph tables, full atlases, long proofs of
lemmas, engine dictionaries) goes to a Supplementary Material PDF per paper (`supplement.tex`), cited as
"Supplementary Section S.x". Nothing is deleted from the record: every printed value in the main text is either
derived there or points to the supplement and to the runnable script in the repository.

Author's refinement (2026-12-05): "Not all computation of diagrams must be shown in the paper. It can show, for
example, three core and important examples of them, and for others just show the diagram and link the result to
Github." So each paper computes about three core examples in full; every other diagram is drawn, its result is
tabulated, and the computation is linked with `\ghlink{<repo path>}{…}` →
https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/main/<path> (stage READMEs, scripts, JSON).
Main theorems keep full proofs; only technical lemma proofs that exist in full in the repository may be sketched and
linked. The supplement becomes optional.

## Allocation (source chapter → paper; budgets in main-text pages)

| Paper I — Dimensional regularization (BMHV), one and two loops | pp |
|---|---|
| Intro: question, obstacles, results, roadmap (from ch01/ch02, DR parts only) | 3 |
| BV, Ward identities and the QME in DR: scale warm-up, ½{S_d,S_d}, chiral U(1)_R anomaly, three fates (ch02 condensed) | 7 |
| The d-dimensional action, BMHV continuation (single Majorana, chiral γ5), one-loop QME restoration and counterterms (ch03 §3.1) | 6 |
| Composite operators: uniform definition of [ŝ𝒪], singular-part cancellation, counterterm insertions (ch03) | 5 |
| Pure SYM: all letters, holomorphic derivatives (Hermite–Genocchi), external V₊ legs (g³, g⁴ dropout), 𝓑_glue (g/2), glueball counterterm, gaugino equivalence, non-BPS letters, off-shell cell (ch03) | 10 |
| General (g, R, W, W̄): single-Majorana replay, Δ_SUSY/Δ_BRST, per-diagram densities, full-g matter, g³ restoring counterterm (mixed bases open) (ch03) | 8 |
| Two loops in DR: planar tr(φ̄[φ̄,ψ̂]), the two-loop check of Q₂ (appendix B + ch07b DR check) | 5 |
| Conclusion + conventions appendix + references | 4 |

| Paper II — Costello's heat-kernel BV: one and two loops, and every freedom | pp |
|---|---|
| Intro (physical question; what is computed; relation to I and III) | 3 |
| Costello's formalism in brief: P(ε,L), K_ε, scale-L QME, O[L], dg sources, AMWI, five-step definition of s_n, counterterm-locking lemma, cut scaling (ch04 + parts of ch06) | 8 |
| Action and the gauge family: σ (Feynman → standard), t, t′ (standard → intermediate → split), complete propagator/vertex rules with red parameter factors (physical parts of ch05) | 7 |
| One loop, worked example: colour-open Konishi in Q_std and Q_split, ℋ_Kon, WW̄ triangle (ch06 §6.1) | 6 |
| One loop, all pairs: graph weights in both gauges, simplex tiling, derivative towers, transports and primitives, external V₊ legs (class-level covariance), contact matching (ch06) | 9 |
| Freedom at one loop: covariant-gauge family (r(σ), U_σ), operator counterterms and anomalous dimensions with W (Konishi family), complex R, Abelian factors / FI inert, scheme changes = redefinitions (chain-level Koszul bracket law, d₁ invariant) (ch06 + ch08 §8.2–8.3) | 7 |
| Loop-by-loop workflow and two loops: recursion, letter bound, the two-loop graphs in Q_std (cut chambers tile R₂, bubbles/quartic vanish), Q₂ along the gauge path, s₂ class gauge-independent (ch07a + ch07b, physical parts) | 6 |
| Conclusion + references | 3 |

| Paper III — The quantum holomorphic twist: all-orders proof, pAQFT foundations, freedoms, further structures | pp |
|---|---|
| Intro | 3 |
| pAQFT/BV foundations: functionals, Stückelberg–Petermann group, renormalized canonical transformations, MWI dictionary (ch08 §8.1–8.2, ch07a dictionary) | 6 |
| The twist map: dressing, transport along the gauge path (thm:path, family kernels, J^loc), pushforward, π_∞ (ch05 transfer parts) | 7 |
| All-orders theorems: existence with full super-Poincaré for compact reductive g, anomaly criterion, thm:obs, physical shortcut, counterterm independence, RG non-renormalization, Q_n fans (ch07, ch08 §8.4–8.5) | 12 |
| Deformations and what the twist forgets (ch07c) | 5 |
| Higher brackets and L∞ quadratic identities (ch08a) | 5 |
| The physical quantum BPS ring (ch08b) | 6 |
| N = 4 (ch09) | 2 |
| Conclusion, enumeration appendix (appC), references | 4 |

If Paper III cannot reach ≤ 50 pp without damaging proofs, report it: the fallback is IIIa (twist + pAQFT + all
renormalization) and IIIb/IV (deformations, brackets, ring, N=4). Do not silently drop proofs.

## Shared conventions
- Folders: `papers/I_dr/`, `papers/II_costello/`, `papers/III_twist/`, each with `main.tex`, `supplement.tex`,
  `story.json`, `README.md`, figures copied in, `build.sh`.
- Preamble: copy of article_rewrite/main.tex preamble (macros, \hchg, \fxi). Author block: Botao Li (as in
  article_rewrite). Titles: propose; the author decides.
- Companion papers are cited as `\cite{PaperI}`, `\cite{PaperII}`, `\cite{PaperIII}` (bibitems in
  `papers/companions.bib.tex`, shared) with explicit section/theorem pointers resolved by `xr-hyper` from the
  companion's `main.aux` with prefixes `I:`, `II:`, `III:` (`\externaldocument[II:]{../II_costello/main}`); the main
  session runs the final cross-build. Each paper must read standalone: state what is imported from a companion in one
  sentence with the precise pointer.
- Rules: all of `article_rewrite/notes/brief_polish3.md` (C123–C137 incl. C135 signs, C136 \hchg, C130 \fxi, C132
  footnotes, C129 bans) and C137; figure+equation pairing; physical language; minimal symbols.
- Targets per paper: build 0 errors / 0 undefined (except companion refs before the cross-build) / 0 Overfull;
  main.pdf ≤ 50 pages; author's scorer 1000/1000 PASS and strict audit 100/100 with a per-paper `story.json`
  (scorer flags: `--signature euclidean --vault ~/.gemini/antigravity/scratch/knowledge-vault`, `--missing-bg`
  chosen per paper, `--primer-files` = the paper's primer section if any); supplement builds cleanly.
