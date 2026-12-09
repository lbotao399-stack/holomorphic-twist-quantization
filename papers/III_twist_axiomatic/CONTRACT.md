# Paper III, axiomatic edition — writing contract (production note, not part of the PDF)

Paper III: the physical $\mathcal N=1$ supercharge equals the holomorphic one to all orders, through the quantum
twist map. Read first: `~/.codex/skills/axiomatic-formula-paper/SKILL.md`, then `../AXIOMATIC_SERIES.md`
(binding), then this file.

## Sources

1. `source/reader_export/NN_*.md` — the author's live reader (2026-12-09): `02_2_renormalized_bv…` (§2),
   `03_3_the_quantum_twist_map` (§3), `04_4_all_loops…` (§4), `05_5_the_twist_map_on_all…` (§5),
   `06_6_loop_corrections_as_resistor…` (§6), `07_7_deformations…` (§7), `08_8_higher_brackets…` (§8),
   `09_9_the_quantum_bps_ring…` (§9), `10_10_mathcal_n_4…` (§10), `13_a_conventions.md` (App. A).
2. `../III_twist/*.tex` — the LaTeX: main text `ch08_foundations` (§2), `sec5_paqft_transfer` (§3), `ch07_all_loop`
   (§4), `sec5_paqft_transfer_all_operators` (§5), `ch07d_fans` (§6), `ch07c_deformations` (§7), `ch08a_brackets`
   (§8), `ch08b_ring` (§9), `ch09_n4` (§10), `appendix_conventions`; the proofs are in the supplement files
   `supp_*.tex` (link them with `\ghlink{papers/III_twist/supp_twist.tex}{Supplement, §S.3}` etc.).
   Reader figures: `/Users/libotao/Documents/Codex/Reader Files/twist-paper-iii-twist-reader/notion-reader/figures/`.
3. Repository checks named in the sources.

## The story (one origin formula)

All of Paper III is the intertwining identity of the twist map (source: Theorem 5.3(2), eq. (5.5); Def. 5.1):
\[
\mathcal T_{{\rm twist},\hbar}\;s_\hbar^{\rm phys}=s_\hbar^{\rm hol}\big[\overline W(\hbar)\big]\;\mathcal T_{{\rm twist},\hbar},\qquad
\mathcal T_{{\rm twist},\hbar}=\pi_\infty+\sum_{n\ge1}\hbar^n\mathcal T^{(n)}_{\rm twist},
\]
with the twist map built from three factors — dressing $\Xi_L$ (absorbs $S^{(2)}_{\rm susy}$), gauge transport along
$Q^{\rm GF}_{\rm std}\xrightarrow{t}Q^{\rm GF}_{\rm mid}\xrightarrow{t'}Q^{\rm GF}_{\rm split}$, Gaussian pushforward $\pi$
over the contractible fields — and one coupling, the matched antichiral superpotential $\overline W(\hbar)$.
Origins of effects, named in every `\origin{...}` tag by words and symbol:
dressing $\Xi_L$; gauge transport $(t,t')$; Gaussian pushforward $\pi$; matched coupling $\overline W(\hbar)$
(the channel of every counterterm and of the renormalization group); holomorphic fan graphs (the page differentials
$s^{\rm hol}_n$); the cubic anomaly (existence). Use these names; introduce no fraktur letters beyond the series ones.

## Sections, writers, labels (each owner defines `sec:<key>` and the labels listed)

| file | writer | source | labels it MUST define | pages |
|---|---|---|---|---|
| s00_abstract, s01_map, s11_results | paper owner | — | `sec:map`, `sec:results`, `s11:tab:results` | 2+1 |
| s02_axioms | A | App. A; Def 3.1; §2.1 (Costello inputs); the holomorphic theory | `ax:coupling` (α_g), `ax:spinors`, `ax:gauge`, `ax:fields`, `ax:action` (`eq:S0`, Def 3.1), `ax:bracket`, `ax:costello` (imported), `ax:hol` (`eq:Shol`: holomorphic BF–βγ fields, action, $\bar\partial$, $\Delta^{\rm hol}$, $P^{\rm hol}$) | 3 |
| s03_definitions | A | §2 | `lem:bvrg` (2.1), `def:effective` (2.2), `prop:ward` (2.4), `def:shbar` (`eq:shbar`), `def:pages` (2.5), `prop:prescription` (2.6), `def:canonical` (2.8), `prop:three-sources` (2.9), `thm:bracket-law` (2.10), `lem:words` (2.11), `prop:konishi-norm` (2.12) | 4 |
| s04_twistmap | B | §3; Def 5.1 | `prop:classical-twist` (3.2), `thm:contraction` (3.3), `prop:letters` (3.4: tilde letters), `lem:blocks` (3.5), `prop:dressing` (3.7, `eq:dressing` Ξ_L), `thm:gauge-lift` (3.8), `prop:pushforward` (3.11), `def:twist` (Def 5.1, `eq:twist`) | 4 |
| s05_existence | C | §4.1–4.2 | `thm:existence` (4.1), `cor:n4-existence` (4.3), `prop:restriction` (4.4), `thm:anomaly` (4.5), `thm:coupling` (4.6: matched $\overline W(\hbar)$, `eq:Wbar-hbar`) | 3 |
| s06_operators | C | §4.3; §5 | `thm:observables` (4.7), `prop:collapse` (4.8), `thm:origin` (Thm 5.3, `eq:origin` = (5.5) intertwining), `thm:representative` (4.9) | 4 |
| s07_counterterms | D | §4.4–4.6 | `thm:bare-split` (4.10), `prop:sees-Wbar` (4.11), `lem:homotopy-ops` (4.13), `thm:ct-independence` (4.14), `lem:scale` (4.15), `thm:rg` (4.16) | 3 |
| s08_fans | D | §6 | `prop:fan` (6.1, `eq:fan`), `cor:fan-all` (6.2), `thm:twoloop` (6.3), the imported one- and two-loop values (§6.3) as one table citing Papers I, II | 3 |
| s09_deformations_brackets | E | §7, §8 | `def:deformations` (7.1), `thm:obstructions` (7.2), `thm:classical-def` (7.3), `thm:def-complexes` (7.4), `prop:fi` (7.6), `thm:admissible` (7.7), `thm:local-defect` (8.1), `def:brackets` (8.2), `thm:bracket-formula` (8.3), `prop:collision` (8.4), `thm:quadratic` (8.5), `thm:finite-ren` (8.6), `cor:rings` (8.8) | 4 |
| s10_ring_n4 | E | §9, §10; Example 11.1 | `prop:descent` (9.2), `thm:marked` (9.4), `thm:point-split` (9.6), `thm:ring` (9.7), `thm:ring-iso` (9.8), `ex:konishi-product` (9.9), `def:sc-components` (10.1), `prop:n4-determine` (10.2), `prop:n4-ward` (10.3), `ex:konishi` (Example 11.1, the benchmark) | 3 |

Total about 36 pages; the numbers above are upper limits. Other labels: prefix with your section key.
Symbols a section may use without redefining: everything defined in a lower-numbered section of this table.
Companion papers: `\cite{PaperI}`, `\cite{PaperII}`; pointers `Paper~I, Theorem~\Iref{thm:origin}` resolve against
`../I_dr_axiomatic/main.aux`; Paper II axiomatic is being written now: cite `\cite{PaperII}` with words.

## Section briefs

- s02/s03 (A): conventions and imported Costello theorems as Axioms; the holomorphic target theory as an Axiom;
  the renormalized BV foundations of §2 as Definitions/Propositions in dependency order. Proposition 2.12 (Konishi
  coefficient in literature normalization) states its coefficient in $\alpha_g$ with $\operatorname{tr}_{\mathcal R}$.
- s04 (B): the twist map built step by step, one block per factor, with one figure of the gauge path
  std → mid → split and one of the field splitting (BPS / contractible); end with the Definition of
  $\mathcal T_{\rm twist}$ in a red box.
- s05 (C): existence with full super-Poincaré symmetry, the anomaly criterion (cubic anomaly), the matched coupling
  $\overline W(\hbar)$ (define it in a red box, it is used by every later section).
- s06 (C): observable cohomology equivalence, then the ORIGIN theorem (intertwining on all local operators, pages)
  in a red box, then the constructive representative comparison.
- s07 (D): counterterms seen through $\overline W(\hbar)$ only; counterterm independence of pages; RG = flavour rotations.
- s08 (D): resistor fans (one figure of a fan and its cells), the fan formula boxed, two-loop theorem, imported
  values table.
- s09 (E): deformations (obstructions = page differentials), then brackets: definition, bracket formula, collision
  values, quadratic identities, finite renormalizations; one figure of the bracket as collision of cut cores.
- s10 (E): BPS ring (descent, marked product, ring theorem, twist = ring isomorphism), Konishi product example,
  then N=4 at one loop (components, what they determine, two-point Ward identity) and the Konishi benchmark
  (Example 11.1) as the closing Calculation.
