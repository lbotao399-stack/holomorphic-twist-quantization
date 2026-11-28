# Score of this repository

**Current score: 76.5 / 100** (2026-11-28, with the Stage 28 DR evidence added; no new points assigned for incomplete two-loop or all-matter coverage).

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

## A. Existence of the quantization — 10 / 12

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| A1 All-order extended-BRST QME, compact semisimple $G$, vanishing cubic anomaly | 4 | 4 | [stage22](stage22/README.md), `physical-quantization-and-ghosts.tex` | — |
| A2 Rigid SUSY/translation ghosts as coefficients; restriction to $Q_-$ as a dg coefficient map | 3 | 3 | stage22 | — |
| A3 Regularized level for the action and for operators; locality of operator counterterms | 3 | 3 | [stage26/source_locality.md](stage26/source_locality.md): nilpotent-source renormalization, graph finiteness, naturality and local source recursion on the full coefficientwise finite-jet space; [294 exact checks](stage26/source_contact_jets.json) | — (formal local operators have finite jet order at each coefficient; unrestricted source cancellation is separately B4). |
| A4 Abelian factors, perturbative R-current anomalies | 2 | 0 | — | Declared outside scope (root README). |

## B. The comparison theorem — 18 / 20

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| B1 Classical local quasi-isomorphism lifts to a quantum one; BPS spectral pages | 6 | 4 | stage22 | It keeps the relative-BRST assumptions of App. B of arXiv:2611.24160 and the completed, $\hbar$-torsion-free module hypotheses. |
| B2 Physical Noether $Q_-$ identified on completed operators, before cohomology | 5 | 5 | [stage23](stage23/README.md), `physical-ward-identity.md`, `physical-shortcut-theorem.md` | — |
| B3 Coupling matching (marginal deformation complex, flavour action) | 4 | 4 | [stage27/flavour_matching.md](stage27/flavour_matching.md): full normalized local normalizer, constant-flavour quantum homotopy with mixed-wheel transgression, complete formal coefficient and stabilizer equations; [37 exact groups](stage27/flavour_matching.json), including all eleven cubic tensors through six orders | — in the existing massless marginal sector; the answer is the full formal flavour orbit, not independent canonical higher coefficients. |
| B4 All-source cancellation with an explicit contractible remainder at every order | 5 | 5 | [stage27/all_source_theorem.md](stage27/all_source_theorem.md): explicit finite local homotopy on every original polynomial jet, genuine formal source maps, all-contact Ward recursion and prescribed-comparison remainder at every order; [full-field identities](stage27/all_source_homotopy.json), [nonzero contacts at all loop orders](stage27/all_source_contacts.json), [source coherence and remainder](stage27/all_source_coherence.json) | — on the coefficientwise finite-jet total BV source complex. Raw contact graphs and remainders can be nonzero and are retained. The independent relative-BRST issue remains B1. |

## C. $Q_1$ from the original theory — 14 / 15

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| C1 All letter pairs (gauge and matter), manuscript action, two-site densities and closed traces | 5 | 5 | [stage24](stage24/README.md), `report/q1_report.pdf` | — |
| C2 Standard gauge and the gauge path; $s_1^{G_0}-s_1^{\rm split}=Q_{\rm lin}U_1$ | 3 | 3 | stage24, stage19, stage23 path proof | — |
| C3 Covariant completion at all orders in $g$ | 3 | 2 | stage24 §2d–2e: $g^2$ and $g^3$ direct; split-connection proposition; [stage26/report/dr_allorders.tex](stage26/report/dr_allorders.tex), `prop:bmhv-covariant`, gives the all-order two-letter class. [Stage 28](stage28/derivative_theorem.md) gives exact unrestricted field-output tensors for arbitrary ordered covariant derivative words through $g^2$, in an explicitly attainable finite antifield normalization | The fixed standard-gauge representative at all coupling orders and its full $s_0$-exact source/gauge-path correction $U_1$ are not determined by the two-letter class theorem or the new leading-coupling calculation. |
| C4 Renormalization freedom: fixed part (two-site density) versus choices | 4 | 4 | stage24 §2b; [stage25](stage25/README.md) refinement (letter-lowering counterterms are EOM-type) | — |

## D. All $Q_n$ from the original theory — 14 / 15

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| D1 Two loops from original-theory graphs (fan along $t,t'$ pointwise; kite $=0$) | 4 | 4 | stage24 §2c, §2e: `q2_fan.json`, `fan_paths.json` | — |
| D2 Letter structure $B_n$ for every $n$; closed formula for $Q_n$ | 4 | 4 | stage24 §2f: induction proof; exact checks to $n=5$ and $6$ | — |
| D3 Split-to-twisted step for all $n$, with every hypothesis an identity of the action | 4 | 4 | stage24 `split_facts.json`; [stage26/audit_contact_chains.md](stage26/audit_contact_chains.md): all-length original-field terminal proof, 720 ordinary and 160 marked pairings, complete auxiliary-field vertex census and three nonzero raw contact terms | — in the stated massless cubic, covariant-letter sector; arbitrary source endpoints remain B4. |
| D4 Standard gauge beyond one loop | 3 | 2 | stage24: two-loop fan in $\Pi G_0\Pi$ | The $s_0$-exact part of $s_2^{\rm std}$ needs $u_2$ and the two-loop path graphs. |

## E. Composite operators in a second scheme — 7.5 / 10

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| E1 $\delta\mathcal O$ and $s_1$ defined in DR–BMHV by the action principle; pole-level matching; finite mismatch $=s_1$ | 3 | 3 | stage25, `report/dr_composite.tex` (Def., Thm.) | — |
| E2 Explicit DR values equal the heat-kernel density | 3 | 2 | stage25 `letter_check.json`: 11 pure-SYM pairs, DR/HK $=1$; concurrent [pointwise density](stage26/density.json) and [adjoint generating functions](stage26/mcompare.json). [Stage 28 exact derivative density](stage28/derivative_density.json) and [independent denominator-Taylor replay](stage28/derivative_taylor_replay.json) remove the arithmetic and external-momentum specialization for the pure-SYM channels | Complete matter coverage and exact replay of the broader matter Feynman-parameter coefficients. The concurrent matter output still omits the declared gauge-output $\mathfrak f\mathfrak f$ matter-loop row and ghost–matter rows; its `dpost._real` reconstructs rational coefficients from floating-point contractions. |
| E3 Matter sector in DR ($\bar\phi\hat\psi_+$, superpotential) | 2 | 1.5 | [Stage 27 adjoint calculation](stage27/matter_konishi.md), [independent replay](stage27/matter_wick_replay.json), [heat-kernel comparison](stage27/matter_konishi_compare.json); concurrent partial adjoint $g\bar y$ evidence in [stage26/mcompare.json](stage26/mcompare.json). [Stage 28](stage28/chiral_recovery.md) computes the full complex-representation two-gaugino tensor and its separately evaluated ordinary-gauge source correction, with nonzero invariant cubic $W,\bar W$ allowed; [exact Clifford replay](stage28/chiral_recovery.json), [chiral SU(5) certificate](stage28/chiral_scope.json), and [all polynomial chiral sources with both matter indices open](stage28/chiral_generalized.md), including the nonzero ordinary source pole and explicit finite-source normalization | The other matter-pair outputs, complete nonzero-superpotential source matching, higher-coupling nonlinear source restoration and general antifield outputs remain uncomputed. The new complex-representation coefficient is a complete channel, not complete E3 coverage. |
| E4 Beyond one loop / antifield part / $g^3$ in DR | 2 | 1 | [Stage 26 order-$g^3$ audit](stage26/audit_dr_g3_f.md) and full original tensors; Stage 28 [complete cubic-source coefficient](stage28/two_loop_exact_result.md), [lossless 26,544-contraction audit](stage28/two_loop_exact_all.json.gz), [source/partner matching theorem](stage28/chiral_source_matching.md), full open counterterms and finite-restoring/action-breaking zeros. The [complete mixed coefficient](stage28/two_loop_mixed_result.md) adds all 19,536 original contractions, 872 exactly evaluated source orbits, twenty allowed Lorentz covariants, all 32 original spinor entries, a nonzero action-breaking family and [independent source/partner matching](stage28/chiral_mixed_source_matching.md). Both fresh no-checkpoint replays are byte-identical. The concurrent files remain preserved with the [denominator audit](stage28/chiral_forest_audit.md) | Other two-loop inputs and derivative words, higher coupling degrees, general antifield output and the joint Noether-current normalization. These results complete the specified two zero-derivative $g^3$ field coefficients, not the entire two-loop charge or all E4 requirements. |

## F. Generality — 6 / 10

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| F1 Arbitrary matter representations with superpotential, manuscript normalization, all orders | 4 | 4 | [stage26/superpotential_proof.md](stage26/superpotential_proof.md): literal 477-monomial action charge certificate, five exhaustive contraction tables, exact physical primitive and constructive local positive-charge contraction; [31 grouped checks](stage26/superpotential_charge.json) | — in the existing massless cubic-superpotential scope; linear terms/new vacua and unrestricted negative-charge sources are not included. |
| F2 $\mathcal N=4$: full $\mathfrak{psl}(4\vert4)$ at one loop | 3 | 2 | [n4](n4/README.md): $D_1$, $Q_1$, $K_1$, $\{Q,S\}$, $\{Q,\bar Q\}$ verified; [stage27/adjoint_ward.md](stage27/adjoint_ward.md) closes reflection and $K$-Ward steps conditionally, with [823 exact gates](stage27/adjoint_reflection.json) | A complete one-loop equivariant QME in the full superconformal ghost complex is still required by the new adjointness proof. Its conditional result receives no additional point. |
| F3 Beyond flat, perturbative, non-abelian scope | 3 | 0 | — | Outside the stated results. |

## G. Write-up and use of the results — 2.5 / 13

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| G1 One current manuscript with every result (Stages 22–25), compiled PDF equal to source | 5 | 1.5 | Monograph source is at Stage 23; stage24 report and the stage25 drop-in are separate. | Compiled PDFs are still Stage 22. Stages 24–25 are not merged, and the latest article is outside the repository. |
| G2 The assumption of arXiv:2611.24160 (twisting commutes with quantization for composite operators) discharged by a cited theorem | 4 | 1 | stated here (stage23 theorem) | Not yet carried into that paper or into a joint statement. |
| G3 External check: posted preprint, referee, or independent reproduction | 4 | 0 | — | — |

## H. Reproducibility — 4.5 / 5

| item | weight | score | evidence | missing |
|---|---|---|---|---|
| H1 Every stage reruns from its folder with documented commands and recorded outputs | 3 | 2.5 | per-stage scripts and JSON logs; stage25 rerun from scratch | Historical engines (Stages 12–21) fix some coefficients by the master equation rather than reading the action. |
| H2 Key numbers confirmed by two independent engines or regulators | 2 | 2 | n4 "2E" rows; heat kernel versus DR–BMHV (stage25); stage12 versus stage24 | — |

## Totals

| area | weight | score |
|---|---|---|
| A Existence | 12 | 10 |
| B Comparison theorem | 20 | 18 |
| C $Q_1$, original theory | 15 | 14 |
| D All $Q_n$, original theory | 15 | 14 |
| E Second scheme | 10 | 7.5 |
| F Generality | 10 | 6 |
| G Write-up and use | 13 | 2.5 |
| H Reproducibility | 5 | 4.5 |
| **total** | **100** | **76.5** |

**History.** Stage 25 added E1 and E2 (5 points), and its EOM refinement completes the evidence for C4.

Stage 26 adds A3 (+1), D3 (+1), E4 (+1), and F1 (+2): **65 to 70**. The evidence is in [stage26/README.md](stage26/README.md), with executable exact certificates and internal independent reviews. The original rubric weights and all G/H grades are unchanged. The extra current-triangle and finite current-allocation calculations receive no E2/E3 credit because the supersymmetric matter-composite matching remains open.

Stage 27 adds B3 (+1), B4 (+4), and E3 (+1): **70 to 76**, exceeding the requested target of 75. The evidence is in [stage27/README.md](stage27/README.md), including the full source-coherence proof and exact original-field calculations. The original weights and all G/H grades remain unchanged. The separate conditional $\mathcal N=4$ adjointness argument receives no additional F2 credit. [Independent internal review](stage27/independent_review.md) distinguishes the all-order proofs from finite certificates and records the corrections made during review; it is not counted as G3 external verification.

The concurrent Stage 26 contribution at `8db292afb4465e1941afc8cf608c0cc8eb96db1e` is retained in full, with its [original guide](stage26/dr_derivatives_README.md). Combining its partial adjoint superpotential calculation with Stage 27 raises E3 from 1 to 1.5: **76 to 76.5**. Overlapping E3/E4 evidence is not added twice. Its proposed C3 and E2 full grades are not adopted for the specific remaining gaps above. Its E subtotal was printed as 7.5 although its item grades summed to 8; the reconciled score is calculated from all 28 individual grades. The original source-comparison guide is also [preserved](stage26/source_comparison_README.md). Both guides record their respective historical results; this file and the integrated review give the current assessment.

The first Stage 28 checkpoint supplies exact all-word pure-SYM derivative amplitudes at the first nonzero coupling order, the recovered complex-representation matter source, a full finite-antifield normalization argument, and genuine two-loop integral and graph-family calculations. At that checkpoint the complete matter outputs and two-loop forest sum were still missing, so **76.5 remained 76.5**. The completed selected sums are recorded below. No original weight or G/H grade changes. The evidence and internal review are linked in [stage28/README.md](stage28/README.md).

The further exact two-loop evidence includes [one original graph with its complete source forest](stage28/two_loop_source_forest.md), the [full open vector/ghost and auxiliary-mass counterterms](stage28/chiral_open_gauge.md), the [ordinary bulk-cograph zero](stage28/two_loop_bulk_forests.md), and the [four-tensor local classification](stage28/derivative_forest_review.md). The graph's coefficients are \(19/864\) and \(1/96\) before its displayed Wick/colour factor. These are substantive completed calculations, but they are not the complete direct-source sum or full antifield completion required for the rest of E4.

The subsequent concurrent commit `c73b405ef38a0dd90b6e3d5e982b6d0fd74729f1` is also preserved, including every two-loop source and output file and its updated [original guide](stage26/dr_derivatives_README.md). Its proposed full E4 grade is not adopted: the exact open-momentum audit finds the denominator defect stated above, and at that checkpoint the full tensor source forest remained uncalculated. The later exact Stage 28 sums below incorporate that correction. This qualification concerns the certification scope; it does not assert that the particular numerical class coefficient is wrong.

**Largest gains available.**
1. G1: merge Stages 24–25 into the monograph and rebuild the PDFs (+3.5).
2. B1: remove the relative-BRST and completed-module assumptions (+2).
3. E2–E3: complete the remaining matter pairs, full source matching and exact superpotential-sector replay in DR (+1.5).
4. D4/E4: the standard-gauge two-loop remainder, further DR channels and antifield outputs (up to +2).
5. G3: post the preprint (+4).

The completed Stage 28 follow-up evaluates the full leading cubic-source two-loop sum, proves its source/partner matching, and extends the complex-matter result to every covariant polynomial source in the stated output channel. Its exact finite four-tensor vector is $i(1/384,271/3456,0,1/24)$ times the displayed original colour factors and $g^3/(16\pi^2)^2$. This replaces the earlier incomplete-sum status for that component. The original E4 still also requires the remaining inputs and general antifield/current data, so the numerical grade remains **76.5/100**. No G/H grade changes.

The next completed Stage 28 coefficient is the mixed
$\mathfrak f\mathfrak f\bar\lambda\to\bar\lambda\bar\lambda$
sum. Its six finite colour rows and all eight barred momentum
coefficients are calculated exactly; the twelve allowed undotted
coefficients vanish by a separate all-momentum theorem. Ordinary
source poles, evanescent source families and the mixed action/source
counterterm are included in its matching proof. A full 872-orbit fresh
replay and an independent reconstruction from individual graph records
agree exactly. This strengthens E4's existing partial credit without
claiming its remaining channels. The all-loop work also exposes and
preserves the independent multi-chain hatted-state data rather than
assigning a value from scalar normalization alone. The score remains
**76.5/100**, with the original weights and G/H grades unchanged.

The further Clifford implementation handles any finite number of
original fermion chains while retaining their connected state tensors.
The [remaining cubic-input audit](stage28/two_loop_remaining_obstruction.md)
also finds explicit nonzero rank-three numerator contributions for
$f\bar\lambda^2$ and $\bar\lambda^3$. It does not claim their complete
sums are nonzero. The source forests and compatible state continuation
must still be calculated or shown to cancel. These results specify
the remaining E4 work more precisely; they do not change its grade.
