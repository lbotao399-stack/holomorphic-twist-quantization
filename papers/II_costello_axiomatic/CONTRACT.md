# Paper II, axiomatic edition — writing contract (production note, not part of the PDF)

Paper II: Costello's heat-kernel (proper-time) BV formalism at one and two loops and all its freedoms.
Read first: `~/.codex/skills/axiomatic-formula-paper/SKILL.md`, then `../AXIOMATIC_SERIES.md` (binding), then this file.

## Sources

1. `source/reader_export/NN_*.md` — the author's live reader (2026-12-09). Chapter files:
   `02_2_ward…` (§2), `03_3_costello…` (§3), `04_4_the_action…` (§4), `05_5_one_loop_first…` (§5),
   `06_6_one_loop_on_every_pair…` (§6, 600 KB: mostly per-pair tables; read §6.1–6.3 fully, skim the tables),
   `07_7_every_freedom…` (§7), `08_8_the_recursion…` (§8), `09_9_the_full_one_loop…` (§9), `12_a_conventions.md` (App. A).
2. `../II_costello/sec*.tex`, `../II_costello/appendix_conventions.tex` — the LaTeX (exact equations); figure files
   `../II_costello/fig_*.pdf`; reader figures under
   `/Users/libotao/Documents/Codex/Reader Files/twist-paper-ii-costello-reader/notion-reader/figures/`.
3. Repository checks named in the sources (`stage*/`, `n4/` at the repository root).

## The story (one origin formula)

The one-loop correction is a sum of four terms, each a graph with ONE subtracted heat-kernel cut or a counterterm
(source: eq. (3.22) and the operator/bulk cut sentence before it):
\[
s_1\mathcal O=\Cop(\mathcal O)+\Cbulk(\mathcal O)+\FS(\mathcal O)+\FO(\mathcal O),
\]
$\Cop$ = operator cut $\{S_{\rm int},\mathcal O\}_{\check K_\varepsilon}$ (cut line at the insertion),
$\Cbulk$ = bulk cut $-\hbar^{-1}\tfrac12\{S_{\rm int},S_{\rm int}\}_{\check K_\varepsilon}\mathcal O$ (cut line between two vertices),
$\FS=\{S^{\rm CT}_{{\rm int},1},\mathcal O\}_0$ (action counterterm), $\FO=s_0(\mathcal O^{\rm CT}_1)-(s_0\mathcal O)^{\rm CT}_1$
(operator counterterm), all under $\lim_{\varepsilon\to0}[\cdots]_{\hbar,\rm irr}$; poles and $\log\varepsilon$ cancel
in the sum (Lemma 3.7), each cut is free of $\log\varepsilon$ (Lemma 3.8).
Freedoms (gauge path $\sigma,t,t'$; scheme; finite counterterms) act by conjugation $s_\hbar\mapsto Ts_\hbar T^{-1}$,
$T=\mathrm{id}+O(\hbar)$; BPS pages are invariant. Higher loops: the recursion and the cut-forest formula.
Every Proposition/Theorem and final Calculation carries `\origin{...}` naming these terms (or "gauge transport",
"scheme change") by name and symbol.

## Sections, writers, labels (each owner defines `sec:<key>` and the labels listed)

| file | writer | source | labels it MUST define | pages |
|---|---|---|---|---|
| s00_abstract, s01_map, s11_results | paper owner | — | `sec:map`, `sec:results`, `s11:tab:results` | 2+1 |
| s02_axioms | A | App. A; §2.1; §3.1; §4.1 (Def 4.1) | `ax:coupling` (α_g), `ax:spinors`, `ax:gauge`, `ax:fields`, `ax:action` (`eq:S0`), `ax:bracket` (`eq:bracket`: ω_BV, {,}, Δ), `ax:heat` (K_τ, P(ε,L), Q^GF, the subtracted kernel Ǩ_ε), `ax:costello` (Input 3.3, imported) | 3 |
| s03_definitions | A | §2.2–2.4; §3.2–3.3; letters of §4.1 | `def:letters` (`eq:letters`: ψ̃₊, f̃₊₊, BPS letters), `def:qme` (`eq:qme`, QME at scale L), `lem:bvrg` (Prop 3.2), `def:renop` (Def 3.4), `def:shbar` (`eq:shbar`), `def:Qn`, `def:freedoms` (§2.3), `def:pages` (Def 2.2), `prop:ward` (Prop 3.5) | 3 |
| s04_origins | B | §3.4 Steps 1–3, 5 | `lem:one-source` (Lemma 3.6), `def:cuts` (Cop, Cbulk, FS, FO), `thm:origin` (`eq:origin`, = (3.22)), `lem:ct-trio` (Lemma 3.7), `lem:nolog` (Lemma 3.8), `prop:Qn-from-sn` (Step 5) | 4 |
| s05_gauges | B | §4.1.1, §4.2, §4.3 | `prop:std-gauge` (Prop 4.2), `lem:homotopy` (Lemma 4.3), `tab:rules` (Feynman rules in the three gauges) | 3 |
| s06_konishi | C | §5 | `lem:konishi-ct` (Lemma 5.1), `calc:konishi` (4-step, the core example 1), `prop:konishi` (Prop 5.2, `eq:konishi`) | 4 |
| s07_pairs | C | §6 | `lem:simplex` (Lemma 6.1), `prop:pairs` (Prop 6.2, one table + link), `calc:cf` (core example 2, the pair (c, f̃₊₊)), `prop:covariant` (§6.4), `ex:tower` (Ex. 6.3), W decoupling (§6.5) | 4 |
| s08_freedoms | D | §7 | `prop:gauge-lines` (7.1), `calc:konishi-family` (7.2, core example 3), `thm:transport` (7.3), `ex:complex-rep` (7.4), `thm:scheme` (7.5) | 3 |
| s09_allloops | E | §8 | `prop:one-source` (8.1), `thm:recursion` (8.2, `eq:recursion`), `def:cf-graphs` (8.3), `thm:cutforest` (8.4, `eq:cf-sum`), `thm:twoloop` (8.5), `ex:fff` (8.6), consistency at two loops (§8.4) | 4 |
| s10_n4 | D | §9 | `def:equivariant` (9.1), `def:sc-components` (9.2), `prop:determine` (9.3), `prop:qdagger` (§9.4, Q†=S), `thm:n4` (§9.1+9.5: Konishi lift and data; define γ_K before use) | 2 |

Total about 35 pages; the numbers above are upper limits. Other labels: prefix with your section key (`s07:eq:...`).
Symbols each section may use without redefining: everything defined in a lower-numbered section of this table.
Companion papers: `\cite{PaperI}`, `\cite{PaperIII}`; theorem pointers `Paper~I, Theorem~\Iref{thm:origin}` resolve
against `../I_dr_axiomatic/main.aux` (labels: `thm:origin`, `thm:puresym-s1`, `thm:general-s1`, `thm:n4`,
`thm:cutforest`, `prop:restoring`); Paper III axiomatic is being written now: cite it as `\cite{PaperIII}` in words.

## Section briefs

- s02/s03 (A): conventions as Axioms; the heat-kernel regularization as one Axiom with its formulas
  ($K_\tau$, $P(\varepsilon,L)=\int_\varepsilon^L Q^{\rm GF}K_\tau\,\dd\tau$, $\check K_\varepsilon$); Costello's
  existence/obstruction theorem imported as an Axiom. Definitions in dependency order; the Ward identity
  (Prop 3.5) with its proof chain. Freedoms (§2.3) as one Definition with three formulas.
- s04 (B): the origin theorem with proof (Steps 1–3), a figure of the two cuts (TikZ, like Paper I's
  `s04:fig:cuts`: crimson `fcut` line), the counterterm trio and no-log lemmas; Step 5 ($s_n\to Q_n$) as a Proposition.
- s05 (B): the three gauges and the affine homotopies; one table of Feynman rules per gauge (or one combined table).
- s06 (C): Konishi as the 4-step template: Graph (figure), Rules, Integral (proper-time / Feynman parameters),
  Value; all graphs of a gauge in ONE sum equation; result boxed in $\alpha_g$ with $\operatorname{tr}_{\mathcal R}$.
- s07 (C): the simplex lemma, the all-pairs result as one formula + one table (link the rest), the (c, f̃₊₊) core
  example in 4 steps, covariant completion, derivative towers, decoupling of W.
- s08 (D): where the gauge parameter enters; Konishi across the family (one table over σ, t, t′); transport theorem;
  complex-representation example; scheme changes as redefinitions (Koszul-bracket law).
- s09 (E): recursion, cut-forest (one figure), the two-loop supercharge with the fan / five-cut picture, the
  three-field-strength example; consistency at two loops.
- s10 (D): N=4 one-loop BV with superconformal generators; define $\gamma_{\mathcal K}$ (one-loop Konishi anomalous
  dimension, with its value and citation) BEFORE stating the lift; Q†=S; computed data in one table.
