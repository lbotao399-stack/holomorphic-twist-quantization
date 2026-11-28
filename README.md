# Does quantization commute with the holomorphic twist?

Four-dimensional supersymmetric gauge theory on flat space, perturbation theory, and heat-kernel BV quantization. This repository develops the physical-to-holomorphic comparison and its component calculations.

## Latest calculations: Stage 30

[Stage 30](stage30/README.md) derives the complete local one-loop gaugeless source map on the original open-flavour completed matter bilinears, with arbitrary linear, mass and cubic superpotential couplings. It retains the auxiliary outputs, the ultraviolet-finite source companions required by the full Ward identity, every Majorana transpose, and the continued nonlocal hatted kernels. The pure-Yukawa, mixed-Yukawa and mass-linear coefficients have explicit formulas for every finite ordered derivative word in their stated mass sectors.

The completed scalar and fermion-pair source maps are also calculated, including the full nonlocal auxiliary-antifield cancellations. The same packet calculates the complete one-loop pure-superpotential local bulk restoration, an original two-loop auxiliary amplitude with its full hatted subdivergence, and an original three-loop ordinary-source family with all proper self-energy forests. Further pure-gauge two-loop matching retains the coloured classical partner, antifields and finite open source tensors. The complete ordinary two-gaugino-source triangle into two hatted vectors is nonzero despite its zero pole; its all-epsilon kernel and open next-loop sewing tensor are explicit. The original gauge-dependent matter-source breakings include the required internal-ghost family. The full general-theory physical \(Q_1,Q_2,Q_3\), mixed gauge restoration and joint current normalization remain to be completed; each note states its calculated source and output coefficients.

The continuing Stage 30 calculation adds the completed-fermion-pair coefficient with arbitrary derivative words and two mass factors, including the nonzero two-antiholomorphic-mass term for unequal word lengths. It also derives a nonzero properly prepared ordinary two-loop open source pole, with mixed-momentum scalar residue 1/48, from all 1,152 original attachments, and evaluates the full bulk auxiliary/fermion gauge Ward identity with 55,552 open matrix entries. The finite source/partner/current recovery remains explicitly distinct from these ordinary amplitudes.

The [output-scope audit](stage30/q2_open_output_scope.md) corrects a broader reading of the preceding two-loop zeros: their final hatted output rows were closed against the fixed source state. Those contracted zeros remain valid but do not establish the unrestricted two-output tensor. The new source counterterm has a nonzero rank-three/open-rank-two/open-rank-one supersymmetry variation. The [direct open breaking calculation](stage30/q2_open_breaking_tensor.md) evaluates 102 original graphs for each of all eight dotted assignments and proves cancellation of its mixed-momentum pole with that source counterterm, using the full unreduced colour tensor. Separate original calculations retain both open output rows in the coloured partner and relevant antifield contacts. The physical finite recovery remains unresolved; the exact massive Taylor finite coefficient is recorded with its infrared-rearrangement scope.

The [original-propagator audit](stage30/q2_vector_propagator_correction.md) corrects the overall signs assigned to the new open two-loop source pole in the preceding commit. The scalar radial residue is still \(1/48\); with the original positive vector propagator, the ordinary source pole and its counterterm variation have prefactors \(-g^3/(48(16\pi^2)^2\epsilon)\) and \(-ig^3/(48(16\pi^2)^2\epsilon)\), respectively, multiplying the displayed mixed momentum and full tensors.

The original auxiliary-source graph calculation also supplies all five undifferentiated gaugeless bilinear inputs containing \(F\), retaining their ordinary poles and external auxiliaries. In the gauge sector, the calculated two-antifield triangle fixes the auxiliary-source correction at twice the relative field-source coefficient. The raw \(\bar\phi F\) term and both source variations cancel; the remaining bulk combination vanishes in an explicitly tested particular normalization. The interacting bulk identities still needed for a complete restored action are stated in the notes.

[Stage 29](stage29/README.md) supplies the preceding arbitrary-word leading gauge/matter coefficient, complete ordinary open Majorana source poles, cubic-source raw/proper-forest sums, and exact dimensional integral families. The original assessment tables and rubric are preserved.

## Stage 28 results

[Stage 28](stage28/README.md) calculates the pure-SYM one-loop field-output charge on the original two-letter sources through order \(g^2\), for every finite ordered word in \(D_{+\dot a}\), with complete original momentum, spinor and colour tensors. It also recovers the completed complex-representation matter source from two independent BMHV amplitudes: the raw supersymmetry triangle and its ordinary-gauge-restoring source correction. Arbitrary invariant cubic chiral couplings are allowed in this calculated two-gaugino coefficient. The finite antifield normalization is fixed by an explicit canonical change, and all one-site equation-of-motion terms are retained.

The [complete cubic-source two-loop calculation](stage28/two_loop_exact_result.md) evaluates all 26,544 original contractions for the zero-derivative \(\mathfrak f^3\to\bar\lambda V\) coefficient at \(g^3\). Its four-tensor coefficients are \(i(1/384,271/3456,0,1/24)\), with the six displayed original colour factors and the common \(g^3/(16\pi^2)^2\) normalization. The [complete mixed two-loop calculation](stage28/two_loop_mixed_result.md) adds all 19,536 original contractions for \(\mathfrak f\mathfrak f\bar\lambda\to\bar\lambda\bar\lambda\): six unreduced colour tensors, eight nonzero allowed barred covariants and an all-momentum proof that the twelve undotted covariants vanish. All original tensor entries remain. Both sums have fresh byte-identical replays, cancel all mass logarithms and have independently checked [cubic](stage28/chiral_source_matching.md) and [mixed](stage28/chiral_mixed_source_matching.md) source/partner matching in the declared normalization. The mixed action-breaking family is nonzero. The corrected engine retains both hatted terms omitted by the preserved concurrent denominator routine. Other two-loop inputs, derivative words, antifield outputs and the joint Noether-current normalization remain to be calculated.

The [nonlinear chiral-source calculation](stage28/chiral_generalized.md) opens both matter indices and computes the leading two-gaugino coefficient for every covariant polynomial source, including a nonzero-superpotential example with its additional cross contraction. The all-order local Ward recursion specifies the graph inputs required at every order; it does not assign uncomputed values. The [general Clifford contraction](stage28/chiral_many_chains.md) handles any finite number of original fermion chains and retains every connected external-state tensor. A normalized trace for each separate chain is not implied by the original scalar spinor normalization. The leading mixed two-loop family has its own exact cancellation proof for these extra tensors. An [explicit original-graph calculation](stage28/two_loop_remaining_obstruction.md) shows why that proof does not extend to the remaining two cubic inputs: two rank-three state words survive in their numerators. Their complete sums, a general continuation and source/contact normalization remain open. [Replay the certificates](stage28/run_all.py) and read the [internal audit](stage28/review.md). The score remains **76.5/100**, with no write-up points added.

## Previous score improvements: Stages 26–27

[Stage 27](stage27/README.md) determines the full formal flavour ambiguity of higher coupling coefficients, constructs the local comparison and explicit remainder for arbitrary original sources with every contact operation retained, and computes the completed adjoint matter source directly in BMHV dimensional regularization. These results raise [SCORE.md](SCORE.md) from **70 to 76**, exceeding the requested target of 75. The write-up and reproducibility grades are unchanged. The separate conditional N=4 adjointness calculation receives no additional point.

[Stage 26](stage26/README.md) supplied the preceding **65 to 70** improvement: unrestricted coefficientwise finite-jet source locality, the all-length exceptional contact-chain proof, manuscript-normalized chiral-superpotential independence, and complete nonzero order-$g^3$ BMHV field-strength–gaugino source channels.

The concurrent Stage 26 derivative and adjoint-matter contribution is also preserved. Its additional partial superpotential evidence brings the reconciled score to **76.5/100**, without counting overlapping results twice. [The integrated review](stage27/independent_review.md#concurrent-upstream-integration) records the remaining standard-gauge representative, missing-channel and exact-arithmetic requirements; [both original Stage 26 guides](stage26/README.md) remain available.

## Current monograph revision: Stage 23

The [Stage 23 guide](stage23/README.md) strengthens the comparison into a constructive calculation of the **original physical supercharge**. Ordinary source graphs determine the quantum operator matching; the local current Ward identity and quantum BRST reduction identify the resulting action with the normalized physical `Q_-`. The source now gives exact matching formulas through three loops and an independent component certificate in the author's action conventions. The [Stage 22 guide](stage22/README.md) records the preceding existence, locality and comparison repairs. Earlier broad claims must be read with these corrections.

This revision updates the English notes, scripts and LaTeX source. The compiled PDFs remain the Stage 22 versions.

| Material | Location |
|---|---|
| Current monograph source | [monograph/main.tex](monograph/main.tex), including the Stage 23 theorem and physical Ward construction |
| Constructive physical calculation theorem | [stage23/physical-shortcut-theorem.md](stage23/physical-shortcut-theorem.md) |
| Physical Noether charge, BRST reduction and source conventions | [stage23/physical-ward-identity.md](stage23/physical-ward-identity.md) |
| Direct physical action and complete-colour certificate | [stage23/manuscript_cubic_certificate.tex](stage23/manuscript_cubic_certificate.tex), [exact output](stage23/manuscript_cubic_source_colour.json) |
| Konishi triangle from the original component action | [stage23/manuscript_konishi.md](stage23/manuscript_konishi.md), [exact output](stage23/manuscript_konishi.json) |
| Whole-path one-loop comparison and full raw component witnesses | [stage23/standard-gauge-q1-path.md](stage23/standard-gauge-q1-path.md) |
| $Q_1$ on all letter pairs from the original action, both gauges: two-site density, closed traces, gauge-change primitive, renormalization degree and change (report) | [stage24/report/q1_report.pdf](stage24/report/q1_report.pdf), [stage24/README.md](stage24/README.md) |
| Composite operators in DR–BMHV: definition of $\delta\mathcal O$ and $s_1$ by the action principle, $s_1(f_{++}\bar\lambda)$ and $s_1(f_{++}f_{++})$, equality with the heat-kernel density on 11 pairs (drop-in subsection for the article) | [stage25/README.md](stage25/README.md), [stage25/report/dr_composite_standalone.pdf](stage25/report/dr_composite_standalone.pdf) |
| Original BMHV derivative and general-matter class calculations, including symbolic network-cell comparison for all derivative patterns | [stage26/README.md](stage26/README.md), [stage26/chiral/README.md](stage26/chiral/README.md) |
| Score of the repository against the final goal (rubric, current value, largest gains) | [SCORE.md](SCORE.md) |
| All-order source locality, superpotential contraction, all-length contact chains and exact order-$g^3$ BMHV tensors | [stage26/README.md](stage26/README.md), [replay all certificates](stage26/run_all.py) |
| BMHV derivative generating functions, pointwise Feynman-parameter density, the all-order two-letter class, and partial adjoint matter/superpotential comparisons | [stage26/dr_derivatives_README.md](stage26/dr_derivatives_README.md), [stage26/report/dr_allorders.tex](stage26/report/dr_allorders.tex); scope and arithmetic qualifications in [SCORE.md](SCORE.md) |
| Full formal flavour matching, arbitrary-source homotopy and contact remainder, and the completed matter source in BMHV | [stage27/README.md](stage27/README.md), [all-source theorem](stage27/all_source_theorem.md), [replay all certificates](stage27/run_all.py) |
| Exact arbitrary derivative words in BMHV; complex matter source restoration; open evanescent algebra and two-loop calculations | [stage28/README.md](stage28/README.md), [derivative theorem](stage28/derivative_theorem.md), [chiral source](stage28/chiral_recovery.md), [two-loop breaking graphs](stage28/two_loop_delta.md), [replay all certificates](stage28/run_all.py) |
| Previously compiled monograph | [monograph/main.pdf](monograph/main.pdf); the root [Proof of Holomorphic Twist.pdf](Proof%20of%20Holomorphic%20Twist.pdf) is the same Stage 22 PDF |
| Explicit split propagator and component Wick rules | [stage22/split-wick-rules.tex](stage22/split-wick-rules.tex), included in Chapter 4 |
| Full physical existence and other SUSY ghosts | [stage22/physical-quantization-and-ghosts.tex](stage22/physical-quantization-and-ghosts.tex) and [references/assumptions](stage22/physical-quantization-notes.md) |
| Source, quantum-exactness and formal-moduli repairs | [stage22/quantum-comparison-repairs.tex](stage22/quantum-comparison-repairs.tex) |
| Certificate scope and remaining identifications | [stage22/graph-comparison-status.tex](stage22/graph-comparison-status.tex) |
| Earlier modular paper and first write-up | `paper/`, `article/`; these remain historical versions |
| Derivations and machine checks | `stage1/` through `stage28/`; see [Layout](#layout) |
| Component one-loop diagrams | `stage20/feynarts/`, `stage20/q1-diagrams.html` |
| Three adjoint chiral multiplets | [stage21/The N=4 engine.md](stage21/The%20N%3D4%20engine.md) |
| N=4 SYM with all 62 superconformal ghosts at one loop: $Q_1,S_1,K_1,D_1$, their relations, the inner product $Q^\dagger=S$ | [`n4/`](n4/README.md): definitions, verified results, the gauge fixing and the exact engine carried over from the earlier programme, and new work on $Q^\dagger=S$ |

## The mathematical statements

### Full physical quantization

For a compact semisimple gauge group, vector and chiral multiplets, polynomial renormalizable couplings, and the flat-space perturbative assumptions stated in the theorem, the vanishing total symmetrized cubic gauge-anomaly trace allows an all-order physical quantization satisfying the **full extended BRST quantum master equation**. The proof combines power counting, local anomaly cohomology, and the all-order gauge-anomaly theorem of Maggiore–Piguet–Wolf and Brandt. It explicitly includes the counterterm induction and the MPW erratum concerning renormalized field transformations.

For the actual enhanced `N=4` couplings, full supersymmetry uses the separate algebraic-renormalization results of Baulieu–Bossard–Sorella and Baulieu–Bossard. The `N=1` cubic or quartic master equation does not impose the additional `N=4` coupling relation. A finite `N=1` auxiliary list is not an off-shell closure of all sixteen supercharges.

Rigid SUSY and translation ghosts are coefficient variables with a Chevalley–Eilenberg differential; they are not integrated fields and have no Wick propagators. Restriction to the nilpotent chosen supercharge is a differential graded coefficient map. This restriction preserves a quantization that has already satisfied the full Ward identities; it does not prove that an arbitrary fixed-supercharge quantization extends to all supersymmetries.

### Comparison and observables

The comparison uses field dressing, gauge transport and the finite-scale Gaussian BV pushforward. For compatible local source extensions on completed, `hbar`-torsion-free modules, the classical local quasi-isomorphism lifts to a quantum quasi-isomorphism and to isomorphisms of the BPS spectral-sequence pages. Coincident products require their contact-source renormalizations. The relative BRST assumptions of Appendix B of the author's [arXiv:2611.24160](https://arxiv.org/abs/2611.24160) are retained.

Stage 23 makes the construction operational: the comparison is first differentiated on the ordinary source action, without inserting an unknown composite Ward variation. A matched quantum cochain section gives an exact equality on completed original BV operators. Composing with the separately constructed quantum BRST transfer gives an equality for the physical Noether supercharge on physical operator classes, before taking supersymmetry cohomology. A prescribed original source basis retains its finite matching terms and, where present, the explicit contractible-sector remainder. The total-BV coefficients `s_n`, the physical coefficients `Q_n`, and the page differentials `d_n` are distinguished.

The massless marginal admissible deformation complex controls coupling matching. Its `H^0` is the **tangent quotient** of marginal antichiral superpotentials by flavour rotations. [Stage 27](stage27/flavour_matching.md) proves that the complete ambiguity is the full formal flavour orbit and supplies every coefficient and stabilizer equation, including noncommuting transformations. Higher coefficients are not independent canonical elements of the tangent quotient. If the relevant invariant `H^0` vanishes, one can choose the equivalent direct quantization with the original antichiral superpotential. Additional flavour or R-current Ward identities must be justified separately from full physical SUSY existence.

Classical exactness implies the existence of a quantum-exact completion. A specified completion has recursive obstruction classes, and need not be exact. The revised appendix gives the recursion and an explicit counterexample to the stronger former statement.

For finite smeared BPS-letter sources with arbitrary finite holomorphic derivatives, Wang’s graph theorem gives distributional UV convergence; the hypotheses are checked in [source-realization-note.tex](stage22/source-realization-note.tex). Stage 26 extends the local source construction to the entire coefficientwise finite-jet space, without a preselected finite preserved operator sector. Nilpotent-source renormalization, graph-count bounds and naturality include the source contact terms; shrinking-Gaussian estimates, cutoff dressing and local gauge-family renormalization prove locality at every formal coefficient. The recursive source inverse is realized by explicit local source terms and need not be the derivative of an ordinary bulk SP map. The relative-BRST comparison remains a separate hypothesis.

### Split Feynman rules

The acyclic momentum line is exactly

$$
\int_\varepsilon^L q^2h\,e^{-tq^2}\,dt
=h\big(e^{-\varepsilon q^2}-e^{-Lq^2}\big).
$$

It has no Green-function denominator, but at finite `L` it is a difference of two Gaussians, not a delta-supported line. The scale-`L` pushforward adds `h K_L`, leaving `h K_epsilon`; only the ultraviolet distributional limit is the contact contraction. This distinction matters in loop and composite-insertion calculations.

The new subsection gives the full Wick expansion, field/antifield signs, all three nonzero chiral contraction pairs in the manuscript convention, and an explicit `F`–`bar F` exchange. The original physical interaction vertices must be used until the acyclic contributions have been treated.

## What the new computations certify

Stage 27 constructs a finite local homotopy on every original polynomial jet, extends the comparison through genuine formal source maps, and gives a finite graph recursion for the full contractible remainder at every loop, coupling and source order. Nonzero negative-charge contacts, quantum homotopy corrections and source-contact operations are retained explicitly. The full formal flavour calculation checks all eleven three-adjoint cubic tensors through order six and proves the arbitrary-matter formal orbit statement. The independent matter calculation gives the completed adjoint Konishi two-gaugino coefficient in BMHV, with the original spinor indices, all connected topologies and the finite source prescription. See [stage27](stage27/README.md) for proofs, exact outputs, score boundaries and the independent internal review.

Stage 26 supplies three all-order proofs and a further exact regulator calculation. The manuscript charge census and local doublet contraction establish chiral-superpotential independence for arbitrary invariant cubic matter tensors. The complete auxiliary-field vertex list and zero ordinary split rows close the exceptional antichiral contact-chain argument at every length while retaining its three nonzero raw contact terms. Source renormalization is proved for every coefficientwise finite-jet insertion. The one-loop $g^3$ BMHV calculation retains the direct source variation, the action-breaking insertion, nonlinear sources, all original output components and the finite restoring prescription; both field-strength–gaugino channels are nonzero. The exact scripts, full outputs and independent internal reviews are in [stage26](stage26/README.md).

The direct Stage 23 action certificate uses exact `Q(i,sqrt(2))` coefficients and all eight loop/external momentum components independently. It reconstructs the action from its displayed densities, independently verifies all 40 quadratic variations, and passes **41 zero polynomial identities**: four cubic CME sectors, 21 projection identities, four marked bubble identities and 12 complete-colour bubble channels. Its 477 cubic monomials satisfy the contact-endpoint bound. The complete colour and representation-type arguments establish the stated finite identities for arbitrary matter representations at the specified values of `W`. Both source-confirmed transcription errors are retained as negative controls: their matter-CME residuals have 138 and 24 monomials before the final zero residual.

Stage 23 also proves the entire two-segment gauge-path comparison for all 16 letter pairs in the historical Stage 12 engine. It uses the exact degree bound from the two ordinary propagators, rather than inferring an identity from numerical gauge samples. The raw `b,b` answer is stored with all eight external momentum components, its retained projection and every homotopy primitive. These data exhibit the source-dependent terms that the projected holomorphic computation does not retain.

The independent Konishi triangle calculation uses the literal manuscript action and free propagators, with twelve symbolic momentum components and the full internal colour sum. It obtains the total-BV two-background coefficient `i sqrt(2) g^2/(32 pi^2)` multiplying `tr_R((partial_+ c) bar_lambda)`, and the free-cohomology coefficient `i sqrt(2) g^2/(16 pi^2)` multiplying `tr_R(bar_lambda bar_lambda)`. All 512 interval-sign identities and six direct Wick-factor comparisons pass; the power-divergent and `log(3/2)` coefficients vanish. The note retains the distinction between this computed contribution and the complete physical charge in a specified source/current prescription.

The preceding Stage 22 tests use exact Gaussian rationals and multivariate polynomials:

- Both the 40-coordinate and 72-coordinate cubic adjoint engines pass **22 zero polynomial identities**, including separate cubic CME identities, B-projection identities, and both placements of marked heat/contact and heat/holomorphic bubbles.
- The external bubble legs are unprojected. Formal markers keep gauge/matter and antichiral-superpotential couplings distinct.
- Holomorphic and single-B projection controls are nonzero. Standard-gauge bubble controls retain 18 field monomials in the one-adjoint engine and 22 in the three-adjoint engine.
- The manuscript chiral Wick check covers all 256 ordered coordinate pairs, including statistical parity signs.
- A direct reconstruction of both manuscript free multiplets checks the full momentum-dependent SDR, BV pairing, Dolbeault reduction and both gauge-path segments. The chiral homotopy family has exact polynomial certificates with eight momentum components, its parameter and three formal coupling markers.

The bulk graph-counting theorem is proved **under explicit vertex, colour, endpoint and marked-bubble hypotheses**. The classical quartic action is checked analytically for every representation: it has no acyclic propagator endpoints or BV tadpoles, and every projected quartic graph with at most one marked heat line vanishes. Stage 23 supplies the independent direct-action cubic and marked-bubble identities, including the representation-type proof for antichiral-superpotential bubbles at `W=0`. Arbitrary composite-source endpoint identities retain their separate scope. These stronger raw-graph claims are not inputs to the completed quantum-complex and BPS-page comparison.

There is a concrete difference between the original engine and manuscript homotopies: a diagonal entry of `h d0` is `1/2` in the engine and `2/3` in the manuscript. Diagonal field rescaling cannot identify them. Stage 22 verifies the manuscript free SDR and both gauge-path segments independently; Stage 23 now checks the stated cubic identities directly with that same manuscript contraction. Importing individual historical graph weights still requires their convention/source comparison.

## Existing calculations and limits

Stages 11–12 contain direct physical one-loop component calculations and the finite operator mixing on the tested letter pairs. Stages 16–20 contain the fan/Wick calculations, standard/split gauge comparisons and the Konishi decomposition. Stage 21 records 256 one-loop channels for three adjoint multiplets. The all-loop holomorphic kernels and fan classification are in the author's [arXiv:2611.24160](https://arxiv.org/abs/2611.24160); this repository studies their physical comparison and component realization.

The revised monograph distinguishes symbolic polynomial identities from exact evaluations at fixed rational momenta. It does not infer a universal graph identity from the latter. Stage 27's arbitrary-source theorem is proved by the local contraction, formal source coherence and renormalized graph identities; its finite certificates are separate checks. The scope remains perturbative flat space. Abelian gauge factors, curved backgrounds and nonperturbative anomalies are outside the completed results. Perturbative anomalous global R currents are also not automatically covered by the physical gauge-anomaly condition.

## Layout

| Folder | Note | Scripts |
|---|---|---|
| `stage1/` | `STAGE1.md` | `check_a.py`, `check_bc.py`, `controls.py` |
| `stage2/` | `Twist as specialization.md` | `check_ops.py`, `check_wz_loop.py` |
| `stage3/` | `Ultralocal pushforward.md`, `Wess-Zumino end to end.md` | `check_push.py`, `check_wz_chain.py` |
| `stage4/` | `Super Yang-Mills to holomorphic BF.md` | `check_sym.py` |
| `stage5/` | `Rigidity and anomaly matching.md` | `check_def.py` |
| `stage6/` | `Observables and the loop-corrected supercharge.md` | `check_letters.py`, `matter.py`, `konishi.py`, `integrate.py` |
| `stage7/` | `N=4 as an N=1 theory.md` | `check_n4.py`, `check_aux.py` |
| `stage8/` | `Regularized transfer.md` (statement), `Gauge paths.md` (H2), `Torsors and existence.md` (H3, H1), `Operators and sources.md` | `check_paths.py`, `check_homotopy.py` |
| `stage9/` | `Deformation cohomology with matter.md` | `hol.py` (engine), `check_S.py` |
| `stage10/` | `One-loop supercharge.md` | `wheel.py`, `dictionary.py`, `anomaly_check.py`, `tables.py` |
| `stage11/` | `Direct check of the Konishi coefficient.md` | `konishi_direct.py`, `integrate_direct.py`, `check_class.py`, `anomaly_species.py` |
| `stage12/` | `All entries, directly in the physical theory.md` | `phys.py` (engine), `integrals.py`, `entries.py` (modes `class`, `raw`, `deriv`), `compare.py` |
| `stage13/` | `Two steps written out.md` | `check_parametrix.py`, `check_gauge_piece.py` |
| `stage14/` | `Antibracket form of the one-loop rules.md` | `check_bracket_form.py` |
| `stage15/` | `Loop corrections to all orders and the covariant map.md` | `qops.py`, `qn.py` (operators), `check_nilpotency.py`, `bootstrap_Q2.py`, `moments_Q2.py`, `check_Qn.py`, `check_Qn_more.py`, `tables_Qn.py`, `kernel_h.py`, `linear_map.py` |
| `stage16/` | `Q_n from graphs.md`, `physical_tables.md`, `Comparison with arXiv 2611.24160.md` | `fan_wick.py`, `fan_wick_n3.py`, `fan_wick_n4.py` (exact Wick contraction of the fan), `kite_wick.py` (the other two-loop graph), `fan_measure.py` (Kirchhoff map and measure), `physical_Q.py`, `physical_tables.py` ($Q_n$ on covariant operators of the original theory), `phys_deriv_direct.py` (direct physical graphs, third-order derivatives), `compare_fan_kernel.py` (the published fan kernel against the flat measure on $R_n$) |
| `stage17/` | `Graphs of the original theory.md` | `covletters.py` (gaugino and gauge-field letters), `standard_gauge.py`, `split_gauge.py` (one loop, symbolic momenta), `connection.py`, `acyclic_loops.py` (structure of the split gauge), `fan_original.py`, `fan_original_letters.py`, `fan_original_coeff.py`, `kite_original.py` (fan and kite of the original theory at numerical momenta) |
| `stage18/` | `The bridge in the split gauge.md`, `Counterterms in the split gauge.md` | `contact_types.py`, `pairing_checks.py`, `contact_cases.py`, `symplectic_check.py` (the finite facts behind Theorem B); `counterterm_graphs.py`, `bubble_all_legs.py`, `triangle_all_legs.py`, `obstruction_components.py` (graphs with unprojected legs: counterterms and the one-loop obstruction) |
| `stage19/` | `Split gauge and standard gauge.md` | `gauge_path_classes.py` (one-loop classes of $Q_1$ at five points of the path standard gauge -> split gauge) |
| `stage20/` | `N=4 and the chiral superpotential.md` (W settled by the charge chi), `Konishi graphs.md`, `q1-diagrams.html` | `chiral_superpotential.py`, `wheels_with_W.py`, `w_balance.py`, `w_graph_check.py` (the chiral superpotential), `diagrams_psi_DDphib.py`, `konishi_amplitudes.py`, `konishi_engine_noderiv.py` (the one-loop graphs of Q_1 of tr psi_+ D D phib and of the Konishi operator, per graph), `feynarts/` (FeynArts models and drawings) |
| `stage21/` | `The N=4 engine.md` | `phys.py` (three adjoint chiral multiplets, W = tr Phi_1[Phi_2,Phi_3] and its conjugate, relative component coefficients constrained by the master equation), `common3.py`, `facts3.py` (charges, lines, the facts (T), (3), (B1), (B2)), `graphs3.py` (Q_1 on all 64 letter pairs, split gauge against holomorphic, W on/off/charged deleted), `w_loops3.py` (W loops with free legs) |
| `stage22/` | `README.md`, existence, source locality, split Wick and comparison repairs | Exact free-action, cubic-engine and contact checks; see the Stage 22 guide |
| `stage23/` | `README.md`, constructive physical calculation theorem, localized current identity, original-action Konishi coefficient | `manuscript_cubic.py`, `manuscript_konishi.py`, `standard_gauge_q1_path.py`, `check_ward_algebra.py` |
| `stage24/` | `README.md` (plan and step 1), `report/q1_report.pdf`: $Q_1$ on all pairs from the manuscript action in the standard and split gauge, two-site densities, closed traces, $s_1^{G_0}-s_1^{\rm split}=Q_{\rm lin}U_1$ | `q1_pairs.py`, `q1_density.py`, `run_all.py`, `run_density.py`, `q1_formula.py`, `q1_transport.py`, `q1_density_analyze.py`, `q1_tables.py` |
| `stage25/` | `README.md`, `report/dr_composite.tex` (drop-in for §2.2 of the article), `report/dr_composite_standalone.pdf`: BMHV DR, $\delta\mathcal O$, $s_1\mathcal O=\mathrm{LIM}\{[E_{\mathcal O}]\cdot\Gamma+[\Delta_0\otimes\mathcal O]\cdot\Gamma\}+\dots$, classes equal to the heat kernel | `bmhv.py` (engine), `model.py`, `run_s1.py`, `run_ct.py`, `letter_check.py`, `summary.py`, `test_*.py` |
| `stage26/` | [README.md](stage26/README.md): both original guides; all-order source locality and superpotential contraction; contact-chain proof; exact nonzero order-$g^3$ tensors; derivative and general-matter class calculations | `run_all.py`, `source_contact_jets.py`, `superpotential_charge.py`, `audit_contact_chains.py`, `dr_g3_engine.py`, `audit_dr_g3_f.py`; independent topology/current checks; `fp.py`, `dmodel.py`, `mmodel.py`, `mring.py`, `dcompare.py`, `mcompare.py`, `exact.py`; `chiral/smodel.py`, `chiral/ncell.py` |
| `stage27/` | [README.md](stage27/README.md): complete formal coupling ambiguity, arbitrary-source local homotopy and remainder, original completed matter source in BMHV | `run_all.py`, `flavour_matching.py`, `all_source_homotopy.py`, `all_source_contacts.py`, `all_source_coherence.py`, `matter_konishi_residue.py`; independent Clifford, topology and reflection checks |
| `stage28/` | [README.md](stage28/README.md): exact ordered derivative sources, complex matter restoration, full local recovery recursion and two-loop BMHV calculations | `run_all.py`, `derivative_reproduce.py`, `chiral_recovery.py`, `recovery_clifford.py`, `two_loop_masters.py`, `two_loop_delta.py`; finite-normalization and independent tensor audits |
| `stage29/` | [README.md](stage29/README.md): differentiated matter source matching, open gaugino source poles, complete raw rank-three local sums and exact dimensional forests | `run_all.py`, `chiral_derivative_matching.py`, `source_pole.py`, `high_rank_sum.py`, `high_rank_sum_moments.py`, `high_rank_kite.py`, `nested_forests.py` |
| `stage30/` | [README.md](stage30/README.md): off-shell superpotential source maps, arbitrary derivative words, full massive one-loop bulk restoration and original higher-loop source amplitudes | `run_all.py`, `chiral_source_scope.py`, `chiral_source_open.py`, `chiral_derivative_yukawa.py`, `chiral_derivative_mixed_mass.py`, `auxiliary_two_loop.py`, `q3_source_selfenergy.py` |
| `paper/` | earlier `main.pdf` (source `main.tex`, `sec1.tex`–`sec10.tex`, `appendix.tex`, `biblio.tex`) | |
| `article/` | previous version: `main.pdf` (source `main.tex`, `s1.tex`–`s9.tex`) | |

Each script runs from its own folder with `python3 <name>.py` (Python 3 with sympy) and writes a JSON log beside it. Engines: `stage1/bvlin.py` (free theories, symbolic momenta), `stage2/superpoly.py` (exact graded polynomials), `stage4/color.py` and `stage4/sym.py` (matrix-valued fields, master-equation solver), `stage6/ring.py` (polynomial coefficients). Conventions: Euclidean, two-component spinors, $\sigma^\mu=(\vec\sigma,i)$, weight $e^{I/\hbar}$; the historical engines constrain relative component coefficients from the master equation after fixing their kinetic and reference-vertex conventions. Independent gauge/superpotential couplings remain free; enhanced N=4 relations are an additional symmetry requirement. The direct Stage 22 free certificate instead reconstructs the literal manuscript action without fitting its coefficients.

The current physical calculation theorem and direct-action certificates are in [stage23/README.md](stage23/README.md); the preceding proof repairs are in [stage22/README.md](stage22/README.md).

### Running the code

Python 3 with sympy (used: Python 3.13, sympy 1.14); each script runs from its own folder, `python3 <name>.py`, and writes its JSON/log beside it. `stage20/feynarts/*.wl` need Mathematica (used: Wolfram 15) with FeynArts 3.12: `wolframscript -file konishi_draw.wl`. The documents build with pdfLaTeX (TeX Live 2025).



