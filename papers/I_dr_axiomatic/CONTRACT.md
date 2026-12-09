# Paper I, axiomatic edition — writing contract (production note, not part of the PDF)

Goal: rewrite Paper I (BMHV dimensional regularization at one and two loops) with the skill
`~/.codex/skills/axiomatic-formula-paper/SKILL.md`. Read that skill first and follow it exactly.

## Sources (in priority order)

1. `source/reader_export/*.md` — the author's live reader of Paper I (2026-12-09), the newest wording and the 4-step
   diagram calculations. Image lines `![caption](/abs/path.png)` point to the reader's figure files.
2. `../I_dr/ch0*.tex`, `../I_dr/appendix_*.tex` — the LaTeX of Paper I (exact equations, labels, figure PDFs `../I_dr/fig_*.pdf`).
3. Repository checks named in the sources (stage25–stage37 folders at the repository root).

Transcribe equations faithfully (signs, factors, index positions). Add no result that the sources do not establish.

## Files

- Each writer owns exactly the section files assigned to them in `sections/`. Edit nothing else
  (not `preamble.tex`, not `main.tex`, not other sections, not `../I_dr/`).
- Local macros: `\providecommand` at the top of your own section file, names prefixed by your section key if new.
- Figures: copy reader PNGs you use into `figures/` (keep their file names); copy `../I_dr/fig_*.pdf` there if used;
  TikZ is welcome (styles `fpict, ffer, fbos, fglu, fgho, fcon, faux, fhol` and `\fxi` exist in `preamble.tex`).
  Include with `\includegraphics[width=...]{figures/NAME}`. Caption at most two lines.
- Test build: `./build_one.sh sNN_name` (from this folder). Required before you finish: no `!` errors, no Overfull
  boxes, `prose check passed`. References into other sections show as undefined in the one-section build; that is
  expected. Do not run `./build.sh`.

## Block grammar (from the skill)

Environments: `axiom`, `definition`, `calculation`, `proposition`, `theorem`, `lemma`, `corollary`, `proof`.
Diagram calculations: `\step{1}{Graph}`, `\step{2}{Rules}`, `\step{3}{Integral}`, `\step{4}{Value}`; a graph family
ends in ONE sum equation `(a_1)+(a_2)+\dots = \text{total}`. Red frames: `\rbox{...}` inside `equation`, or the
`resultbox` environment, for final results only. Prose: at most two rendered lines per text run; no "only", no
"does not", no hedging, no "remains open/unknown" in the PDF. Long derivations: aligned equation chains.
Results not shown in full: a figure + one sum/table line + `\ghkey{key}{text}` or `\ghlink{path}{text}` to the repository.

## Notation contract (binding for all sections)

| object | write | note |
|---|---|---|
| $(d-4)$-dimensional (evanescent) parts | `\hat\gamma^m, \hat\partial_m, \hat p, \hat\ell, \hat V_m, \hat g_{MN}, \hat\nabla_m`, hat spinor indices `\hat\alpha` | the hat means THIS and nothing else |
| BV-completed curvature letter | `\ft` $=\tilde f_{++}{}^A := f_{++}{}^A+2\ii\kappa^{AB}\lambda^{\ddagger-}{}_B$ | was $\hat f_{++}$ (`\fhat` now prints the tilde) |
| BV-completed matter letter | `\psit{}^I` $=\tilde\psi_+{}^I$ | was $\hat\psi_+$ |
| gauge-fixed (shifted) antifield, counting operator | `\tilde V^{M\ddagger}{}_A`, `\tilde{\mathcal N}_V` | were $\widehat V^{M\ddagger}$, $\widehat{\mathcal N}_V$ |
| quantum BV differential | `\shb` $= s_\hbar = s_0+\hbar s_1+\hbar^2 s_2+\cdots$ | was $\hat s$ |
| gauge multiplet indices | $A,B,C,\dots$ (adjoint), $\kappa_{AB}$, $C^A{}_{BC}$ | |
| matter indices | $I,J,K,\dots$ for $\cR$; $\phi^I,\bar\phi_I,\psi_a{}^I,\bar\psi_{\dot a I},F^I,\bar F_I$ | never $\bar\phi_A$ for matter |
| derivatives | $\nabla$ in all-order statements; restriction written out: $(\nabla_{+\dot a}\ghc)^A\big|_{V=0}=\partial_{+\dot a}\ghc^A$ | never mix silently |
| colour in graphs | open: $(t_At_B)^I{}_J$, $C^A{}_{BC}$ chains; Casimirs only in a final corollary saying so | |

## Story: one origin formula (the author, 2026-12-09: "the story is quite messy (especially too long!) … make it much clearer and easier to approach, especially to figure out where each physical effect comes from")

Section s04 proves the origin formula (from Paper I Theorem 4.4, eq. (bmhv-s1)) and every later section uses it:
\[
\hbar\,s_1\mathcal O=\Cop(\mathcal O)+\Cdef(\mathcal O)+\hbar\,\FS(\mathcal O)+\hbar\,\FO(\mathcal O),\qquad \Cdef=\CdefS+\CdefB+\Cdef|_{\xi^2},
\]
$\Cop(\mathcal O)=\lim_{\eps\to0}\langle\{S_d,\mathcal O\}_d-s_0\mathcal O\rangle_{\text{1-loop, local }x}$ (operator cut),
$\Cdef(\mathcal O)=-\lim_{\eps\to0}\langle\hbar^{-1}\Delta_0\,\mathcal O\rangle_{\text{1-loop, local }x}$ (defect cut, $\Delta_0=\tfrac12\{S_d,S_d\}_d$),
$\FS(\mathcal O)=\{\delta S_1,\mathcal O\}$ (action counterterm), $\FO(\mathcal O)=s_0\delta_1\mathcal O-\delta_1(s_0\mathcal O)$ (operator counterterm),
and the singular counterterms cancel. Macros `\Cop, \Cdef, \CdefS, \CdefB, \FS, \FO` are in `preamble.tex` (round 2, 2026-12-09: fraktur names by formula; tags name each term in words; α_g := g²/8π², Casimirs explicit; no symbol before its definition, checked by notation.tsv + first_use.py).
Rules for every section:
- every Proposition/Theorem/Lemma and every final Calculation carries `\origin{...}` naming its terms, e.g.
  `\origin{SUSY defect cut $\CdefS$ with one Yukawa vertex; BRST defect cut $\CdefB$ cancels the $\delta_{IJ}$-pairing}`;
- one full 4-step derivation per mechanism; other graphs of the same mechanism: one table or one sum equation, with a
  repository link;
- shorter is better; never repeat material owned by another section: cite its label.

## Label contract (cross-section references)

Section labels: `sec:map, sec:axioms, sec:definitions, sec:origins, sec:restoration, sec:glueball, sec:puresym,
sec:allorders, sec:general, sec:n4, sec:allloops, sec:results` (each owner defines its own).

| owner (source chapters) | labels it MUST define |
|---|---|
| s02_axioms (App. A; §2.2; §3.1 action) | `ax:spinors` (Weyl/Majorana, $\sigma$ identities, bispinor coordinates, $\partial_{+\dot a}$), `ax:gauge`, `ax:fields`, `ax:action` (`eq:S0`, pure SYM BV action in $d$ dims), `ax:bracket` (`eq:bracket`), `ax:bmhv` (`eq:bmhv-clifford`), `ax:ms`, `ax:qap` (quantum action principle, external input), `ax:scheme` (`eq:scheme-change`, external input) |
| s03_definitions (§2.3–2.4; §4.1–4.2; $R_1$ from §5) | `def:qme` (`eq:qme`), `def:rme`, `def:shbar` (`eq:shbar`), `def:Qn`, `def:letters` (`eq:ft`), `def:pages`, `def:R1` (`eq:R1`) |
| s04_origins (§2.5–2.7; §4.3; Thm 4.4) | `thm:origin` (`eq:origin`), `prop:sing-cancel` (`eq:sing-cancel`), `lem:pp` (spinor projection), `calc:fates` |
| s05_restoration (§3) | `calc:selfenergies`, `prop:restoring` (`eq:restoring`), `eq:ct-full` |
| s06_glueball (§4.4) | `calc:glueball`, `eq:glueball-ct` |
| s07_puresym (§5) | `thm:puresym-s1`, `prop:gaugino-equiv` (`eq:gaugino-equiv`), `prop:nonbps` |
| s08_allorders (§5A) | `thm:alld`, `prop:covariant` |
| s09_general (§6) | `def:general`, `lem:brst-general`, `calc:konishi`, `thm:general-s1`, `eq:all16`, `eq:glueball-q1`, `prop:matter-fullg` |
| s10_n4 (§7) | `thm:n4` |
| s11_allloops (§8; App. B) | `def:cf-graphs`, `thm:cutforest` (`eq:cf-sum`), `prop:s2-fff` |

Other labels: prefix with your section key, e.g. `s07:eq:...`, `s07:fig:...`.
Citations: keys of `bibliography.tex` (Adler, BBH, BellJackiw, BIMS2020, BIKMS2021, BIKMSW2023, BM1977, Brandt, BDQAP,
BGKWY, BGKWWY, BK, CDSW, ChangYin, ChangLin, Fujikawa, GKW, Konishi, KonishiShizuya, KSW2026, LLC, MPW, Stockinger2005,
Weibel, Weinberg, Weisswange2026, Beisert2004, MZ2003, Siegel1979, DuganGrinstein, PaperII, PaperIII, Zimmermann1973,
Bonneau1980a, Bonneau1980b). Repository keys: `repo_links.tex`.

## Page budget (total about 35 pages; hard upper limits)

s01 map 2 (author of this contract) · s02 axioms 3 · s03 definitions 2 · s04 origins 4 · s05 restoration 3 ·
s06 glueball 3 · s07 puresym 3 · s08 allorders 3 · s09 general 5 · s10 n4 2 · s11 allloops 4 · s12 results 1.

## The author's comments on the reader (2026-12-09), all binding

1. §6.1: "crash! one hat means d-4 part p, another hat means the antifields redefinition" → notation contract above.
2. §6.1: "$\bar\lambda\mapsto-\frac12\partial\ghc$ … so nabla and partial, which one is true?" → state
   $\bar\lambda_{\dot a}{}^A\equiv-\tfrac12(\nabla_{+\dot a}\ghc)^A$ mod $s_0$-exact, and its restriction to $V=0$ as a formula.
3. §6.1: the antisymmetric BRST breaking "survives for every R … weird, since N=1 SYM don't have this part … use the
   easiest way to define: $\bar\Psi\gamma^\mu\nabla_\mu\Psi$" → the matter fermion gets the full $d$-dimensional
   covariant kinetic term (stage36 variant H); see s09 brief.
4. Fig. 6.3(a1-i): "phi … should be just arbitrary representation, not adjoint, so no $\bar\phi_A$".
5. Fig. 6.3(b2-ii): "I want open color for all, but now you are closed color".
6. §6.4: "I don't need this line, I only need this in a 'sum (b_1)+(b_2)+… = … final result equation'".
Also binding: important final-result equations in red boxes.
