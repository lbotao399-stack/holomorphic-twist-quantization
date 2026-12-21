# Score of this repository

**Current score: 94 / 100** (research branch, Stage 91, self-assessment against the original rubric).

## What 100 means

100 is the final goal, with every result in this repository used. The goal is a gap-free answer to *does quantization commute with the holomorphic twist?* for perturbative 4d $\mathcal N=1$ gauge theory. It has five parts:

- **Existence.** An all-order physical quantization exists, at the regularized ($\varepsilon\to L$) level, for the action and for composite operators.
- **Comparison.** It is quasi-isomorphic to the direct holomorphic quantization, and the physical $Q_-$ is identified on completed operators.
- **Graphs.** Every $Q_n$ is computed from graphs of the original theory, with covariant derivatives, in the split and the standard gauge.
- **Invariants.** Its scheme- and gauge-invariant part is identified and confirmed in a second regulator.
- **Write-up.** All of this is in one current manuscript that discharges the assumption stated in arXiv:2611.24160 and is checked by someone other than the author.

## Scoring rules

- The score is the sum of the 28 items below, grouped in 8 areas.
- An item gets its full weight when either:
  - it is **proved**, using no hypotheses beyond the cited framework theorems (Costello–Gwilliam; Maggiore–Piguet–Wolf and Brandt anomaly cohomology; Wang's convergence theorem); or
  - it is **computed exactly** by a script whose output is in the repository.
- It gets a stated fraction when it is checked only in a finite range, or proved with a retained hypothesis.
- It gets 0 when it is not done.
- Every grade names its evidence. A stage README that moves an item should say which one, and this file should be updated in the same commit.

## A. Existence of the quantization — 12 / 12

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| A1 All-order extended-BRST QME, compact semisimple $G$, vanishing cubic anomaly | 4 | 4 | [stage22](stage22/README.md), `physical-quantization-and-ghosts.tex` | — |
| A2 Rigid SUSY/translation ghosts as coefficients; restriction to $Q_-$ as a dg coefficient map | 3 | 3 | stage22 | — |
| A3 Regularized level for the action and for operators; locality of operator counterterms | 3 | 3 | [Stage 43 source locality and finite scale](stage43/SOURCES.md), [contact recursion](stage43/CONTACTS.md) | Coefficientwise finite jets. |
| A4 Abelian factors, perturbative R-current anomalies | 2 | 2 | [Reductive restoration](stage43/FULL.md), [perturbative current traces in two regulators](stage43/CURRENTS.md) | Direct current evaluation at one loop. Higher-order protection uses the hypotheses of the current theorem. |

## B. The comparison theorem — 20 / 20

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| B1 Classical local quasi-isomorphism lifts to a quantum one; BPS spectral pages | 6 | 6 | [Gauge resolution](stage43/DESCENT.md), [relative source construction](stage43/APPENDIX_B.md), [completed homotopy and pages](stage43/OPERATORS.md) | Formal perturbative point operators. |
| B2 Physical Noether $Q_-$ identified on completed operators, before cohomology | 5 | 5 | [stage23](stage23/README.md), `physical-ward-identity.md`, `physical-shortcut-theorem.md` | — |
| B3 Coupling matching (marginal deformation complex, flavour action) | 4 | 4 | [Marginal classification and formal orbit algorithm](stage43/MATCHING.md), [noncommuting examples](stage43/tests/flavour.log) | Fixed compact action. Varying algebraic charges require the full trace equation. |
| B4 All-source cancellation with an explicit contractible remainder at every order | 5 | 5 | [All simultaneous sources and contacts](stage43/CONTACTS.md), [explicit linear-input remainder](stage43/OPERATORS.md), [contact output](stage43/tests/contacts.log) | Fixed source schemes require their actual complement columns. |

## C. $Q_1$ from the original theory — 15 / 15

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| C1 All letter pairs (gauge and matter), manuscript action, two-site densities and closed traces | 5 | 5 | [stage24](stage24/README.md), `report/q1_report.pdf` | — |
| C2 Standard gauge and the gauge path; $s_1^{G_0}-s_1^{\rm split}=Q_{\rm lin}U_1$ | 3 | 3 | stage24, stage19, stage23 path proof | — |
| C3 Covariant completion at all orders in $g$ | 3 | 3 | stage24 §2d–2e ($g^2$, $g^3$ direct); [stage26](stage26/README.md) Prop. `prop:bmhv-covariant`: the two-letter class at every order in $g$ is the $\partial_+\to\nabla_+$ completion of the $g^2$ density (BRST exact for real representations, two-letter words fixed by their two-field part) | — |
| C4 Renormalization freedom: fixed part (two-site density) versus choices | 4 | 4 | stage24 §2b; [stage25](stage25/README.md) refinement (letter-lowering counterterms are EOM-type) | — |

## D. All $Q_n$ from the original theory — 15 / 15

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| D1 Two loops from original-theory graphs (fan along $t,t'$ pointwise; kite $=0$) | 4 | 4 | stage24 §2c, §2e: `q2_fan.json`, `fan_paths.json` | — |
| D2 Letter structure $B_n$ for every $n$; closed formula for $Q_n$ | 4 | 4 | stage24 §2f: induction proof; exact checks to $n=5$ and $6$ | — |
| D3 Split-to-twisted step for all $n$, with every hypothesis an identity of the action | 4 | 4 | [Stage 42 split §§2–4](stage42/split/README.md) and [component checks](stage42/split/certificate.log). One complementary slot, mixed cycles of every length, both marks, graph-generated singular subtractions | Finite changes of prescription are handled separately in B3–B4. |
| D4 Standard gauge beyond one loop | 3 | 3 | [Stage 45](stage45/README.md), [family graphs and grouped coefficient formula](stage45/GAUGE.md), [two-loop path including both commutators](stage45/CUBIC.md), [arbitrary loop parallel edges](stage45/PARALLEL.md). | Finite components depend on the chosen source prescription. The four-gluon test is one topology. |

## E. Composite operators in a second scheme — 10 / 10

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| E1 $\delta\mathcal O$ and $s_1$ defined in DR–BMHV by the action principle; pole-level matching; finite mismatch $=s_1$ | 3 | 3 | stage25, `report/dr_composite.tex` (Def., Thm.) | — |
| E2 Explicit DR values equal the heat-kernel density | 3 | 3 | stage25 `letter_check.json`; stage26: pointwise density on $R_1$ for every derivative pattern (`density.json`), ghost letters to order 6, all matter pairs exactly (`mcompare.json`) | — |
| E3 Matter sector in DR ($\bar\phi\hat\psi_+$, superpotential) | 2 | 2 | stage26: adjoint multiplet (exact, all orders); [chiral](stage26/chiral/README.md): any $(\mathfrak g,\mathcal R,W,\bar W)$ with sterile partners, all 26 letter pairs equal eq. (`all-16-general`) network by network, exactly and symbolically in $\theta$ and the momenta (cell densities + integration by parts); the Konishi coefficient equals the literature normalization ([stage27](stage27/README.md) `konishi_norm.py`) | — |
| E4 Beyond one loop / antifield part / $g^3$ in DR | 2 | 2 | [Stage 44](stage44/README.md), [symbolic BMHV numerator and forests](stage44/FORESTS.md), [direct gaugino](stage44/ghost/gaugino.log) and [ghost, vector and dual checks](stage44/ghost/forest.log). Stage 26 for the two-letter covariant class. | Pure SYM three-to-two projection at two loops, with arbitrary plus jets. |

## F. Generality — 10 / 10

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| F1 Arbitrary matter representations with superpotential, manuscript normalization, all orders | 4 | 4 | [Stage 42 split §1](stage42/split/README.md) and [exact output](stage42/split/certificate.log). Chiral charge, contracted positive sector and arbitrary invariant matter tensors in Stage 23 normalization. [Polynomial BMHV calculation](stage42/eft/REDUCTION.md) | The physical equivalence requires anomaly cancellation and matched couplings. |
| F2 $\mathcal N=4$: full $\mathfrak{psl}(4\vert4)$ at one loop | 3 | 3 | [Stage 46](stage46/README.md), [one-loop action](stage46/ACTION.md), [closure](stage46/ALGEBRA.md), [radial adjoints](stage46/RADIAL.md), [W2 replay and Gram equations](stage46/MATRICES.md) | Flat interacting theory, rigid ghosts. Separated Gram coefficients through relative $g^2$. W2 uses $Q^\dagger=-S$ for its unbarred component. |
| F3 Beyond flat, perturbative, non-abelian scope | 3 | 3 | [Stage 48](stage48/README.md), [interacting Kähler correlators](stage48/KAHLER.md), [K3 and torus](stage48/CY.md), [compact Maxwell](stage48/MAXWELL.md), [ABJM magnetic lift](stage48/COMPACT.md) and [curved comparison](stage48/SEIFERT.md). | Protected ratios at all spectral cutoffs, saturated fluxes and compact rank-one ABJM. Non-Abelian ABJM in Stage 47 is local and perturbative. |

## G. Write-up and use of the results — 7 / 13

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| G1 One current manuscript with every result (Stages 22–25), compiled PDF equal to source | 5 | 3 | [Stage 71 build and coverage audit](stage71/README.md), [archived source](article_current/main.tex), [119-page PDF](article_current/main.pdf), [rebuild result](stage71/build.log). Central Stage 22–25 statements are integrated. | Detailed historical component and path certificates remain separate. The build checks document identity. |
| G2 The assumption of arXiv:2611.24160 (twisting commutes with quantization for composite operators) discharged by a cited theorem | 4 | 4 | [Joint theorem for Appendix B](stage43/APPENDIX_B.md), [superfield signs and differentiated rows](stage43/tests/appendix.log) | Applies in the stated matched scope. The separate preprint is unchanged. |
| G3 External check: posted preprint, referee, or independent reproduction | 4 | 0 | — | — |

## H. Reproducibility — 5 / 5

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| H1 Every stage reruns from its folder with documented commands and recorded outputs | 3 | 3 | [Stage 51](stage51/README.md), [Stage 60 commands](stage60/README.md), [786 comparisons](stage60/audit.log), [sign test](stage60/sign.log), [later stage checks](RESEARCH.md#3-inspect-one-coefficient) | Separate runs. The new combined historical command was not run to completion in one process. |
| H2 Key numbers confirmed by two independent engines or regulators | 2 | 2 | n4 "2E" rows; heat kernel versus DR–BMHV (stage25); stage12 versus stage24 | — |

## Totals

| area | weight | score |
|---|---|---|
| A Existence | 12 | 12 |
| B Comparison theorem | 20 | 20 |
| C $Q_1$, original theory | 15 | 15 |
| D All $Q_n$, original theory | 15 | 15 |
| E Second scheme | 10 | 10 |
| F Generality | 10 | 10 |
| G Write-up and use | 13 | 7 |
| H Reproducibility | 5 | 5 |
| **total** | **100** | **94** |

**History.** Stage 25 added E1 and E2 (5 points), and its EOM refinement completes the evidence for C4. Stage 26 added C3 (+1), E2 (+1), E3 (+1.5) and E4 (+1.5): every derivative pattern, all orders in $g$ for the two-letter class, the adjoint chiral multiplet in DR, and $Q_2$ on ${\rm tr}(\mathfrak f\mathfrak f\mathfrak f)$ at two loops. Stage 26/chiral added E3 (+0.5) and F1 (+0.5): $Q_1$ of the general $\mathcal N=1$ theory in DR for any $(\mathfrak g,\mathcal R,W,\bar W)$.

**Stage 42.** The original 28 entries sum to 71, including 9.5 in E. The old header said 70. The arithmetic correction adds no research credit. [Split component proof](stage42/split/README.md) adds 1 to D3 and 1.5 to F1. [Check the totals](stage42/score.py).

**[Stage 43](stage43/README.md).** A3, A4, B1, B3, B4 and G2 add 13. G1 and G3 require separate evidence.

**[Stage 44](stage44/README.md).** The two-loop calculation adds 0.5 to E4.

**[Stage 45](stage45/README.md).** D4 adds 1 for the two-loop transport and its local exact term.

**[Stage 46](stage46/README.md).** The adjoint and algebra calculation adds 1 to F2.

**[Stages 47](stage47/README.md) and [48](stage48/README.md).** F3 adds 3 for exact compact, curved and interacting sectors. The four-dimensional polynomial integral agrees with the holomorphic residue including critical values. The ABJM calculation treats compact rank one separately from flat perturbation theory at arbitrary ranks.

**Historical priorities after Stage 26.**
1. G1: merge Stages 24–25 into the monograph and rebuild the PDFs (+3.5).
2. B4 and B1: an all-source cancellation theorem, and removal of the relative-BRST assumption (up to +6).
3. E4: ghost-letter words and derivatives at two loops in DR (+0.5).
4. F1: rerun the $W\neq0$ charge argument in the manuscript normalization (+2).
5. G3: post the preprint (+4).

**[Stage 71](stage71/README.md).** The December 2 unified source and archived PDF postdate the November baseline. The rebuild reproduces all content objects. The partial G1 assessment rises from 1.5 to 3. G3 remains zero. No manuscript or publication change is involved.

**[Stage 60 replay](stage60/README.md), completed alongside Stage 91.** H1 adds 0.5 for the stage-by-stage comparisons. G1 remains 3 of 5 and G3 remains 0 of 4.
