# Does quantization commute with the holomorphic twist?

Four-dimensional supersymmetric gauge theory on flat space, perturbation theory, and heat-kernel BV quantization. This repository develops the physical-to-holomorphic comparison and its component calculations.

## Current revision: Stage 23

The [Stage 23 guide](stage23/README.md) strengthens the comparison into a constructive calculation of the **original physical supercharge**. Ordinary source graphs determine the quantum operator matching; the local current Ward identity and quantum BRST reduction identify the resulting action with the normalized physical `Q_-`. The source now gives exact matching formulas through three loops and an independent component certificate in the author's action conventions. The [Stage 22 guide](stage22/README.md) records the preceding existence, locality and comparison repairs. Earlier broad claims must be read with these corrections.

This revision updates the English notes, scripts and LaTeX source. The compiled PDFs remain the Stage 22 versions.

| Material | Location |
|---|---|
| Current unified article (all one-loop BMHV DR & physical working definition of $s_n$ in Chapter 3 ahead of Costello's BV Chapter 4, colour-open general-$(W,\overline{W})$ Konishi contraction & all-derivative BPS pair evaluation in Chapter 6, Stage 27 universal bracket in Chapter 7, Stages 28–30 counterterm twist, page independence & RG non-renormalization of $\overline{W}(\hbar)$ in Chapters 8–9, two-loop BMHV in Appendix B) | [article_current/main.pdf](article_current/main.pdf), [article_current/main.tex](article_current/main.tex) |
| **Honest calculation audit & symbolic verification / completion request for Claude** (equation-by-equation map of verified scripts in `article_current/checks/` vs.\ omitted/compressed multi-diagram calculations in Chapter 3 single-Majorana chiral-$\gamma_5$ BMHV & Chapter 6 standard-gauge higher-derivative / vector-pair checks, tagged `% [CLAUDE-AUDIT: ...]` across `.tex`) | [CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md](CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md), [article_current/checks/verify_ch06_all_pairs.py](article_current/checks/verify_ch06_all_pairs.py), [article_current/checks/enumerate_konishi_open.py](article_current/checks/enumerate_konishi_open.py) |
| Current monograph source | [monograph/main.tex](monograph/main.tex), including the Stage 23 theorem and physical Ward construction |
| Constructive physical calculation theorem | [stage23/physical-shortcut-theorem.md](stage23/physical-shortcut-theorem.md) |
| Physical Noether charge, BRST reduction and source conventions | [stage23/physical-ward-identity.md](stage23/physical-ward-identity.md) |
| Direct physical action and complete-colour certificate | [stage23/manuscript_cubic_certificate.tex](stage23/manuscript_cubic_certificate.tex), [exact output](stage23/manuscript_cubic_source_colour.json) |
| Konishi triangle from the original component action | [stage23/manuscript_konishi.md](stage23/manuscript_konishi.md), [exact output](stage23/manuscript_konishi.json) |
| Whole-path one-loop comparison and full raw component witnesses | [stage23/standard-gauge-q1-path.md](stage23/standard-gauge-q1-path.md) |
| $Q_1$ on all letter pairs from the original action, both gauges: two-site density, closed traces, gauge-change primitive, renormalization degree and change (report) | [stage24/report/q1_report.pdf](stage24/report/q1_report.pdf), [stage24/README.md](stage24/README.md) |
| Composite operators in DR–BMHV: definition of $\delta\mathcal O$ and $s_1$ by the action principle, $s_1(f_{++}\bar\lambda)$ and $s_1(f_{++}f_{++})$, equality with the heat-kernel density on 11 pairs (drop-in subsection for the article) | [stage25/README.md](stage25/README.md), [stage25/report/dr_composite_standalone.pdf](stage25/report/dr_composite_standalone.pdf) |
| BMHV DR for every derivative pattern ($e^{\theta\cdot\nabla}$; Feynman parameters are the fan-cell coordinates, DR density = heat-kernel density pointwise), all orders in $g$ for the two-letter class, and the adjoint chiral multiplet in Majorana form (all pairs, orders $g^2$, $g\bar y$) | [stage26/README.md](stage26/README.md), [stage26/report/dr_allorders.tex](stage26/report/dr_allorders.tex) |
| $Q_1$ of the general $\mathcal N=1$ gauge theory in BMHV DR: any compact $\mathfrak g$, any matter representation (complex or reducible, sterile partners), any renormalizable $W,\bar W$; all 16 closed-letter and 10 gaugino-letter pairs equal the general kernel network by network, colour symbolic | [stage26/chiral/README.md](stage26/chiral/README.md) |
| Renormalized BV canonical transformations (scheme changes with counterterms, canonical transformations, Costello homotopies) act on the one-loop supercharge only by derivations; its second-order part, the bracket on $\mathrm{BPS}_1$, is universal and equals the fan kernel; Konishi anomaly as a bracket, with coefficient $\frac{g^2}{16\pi^2}{\rm tr}_{\mathcal R}\bar\lambda\bar\lambda$ equal to the literature normalization (CDSW, Adler–Bell–Jackiw, Budzik–Kulp) | [stage27/README.md](stage27/README.md), [stage27/report/ren_canonical.tex](stage27/report/ren_canonical.tex), [stage27/report/konishi_norm.tex](stage27/report/konishi_norm.tex) |
| Physical counterterms seen through the twist: $\delta S$ reaches the twist only through its $\bar W$-class mod $\mathfrak f\cdot\bar W$; graph-generated $\bar W$ counterterms are Casimir flavour rotations at one loop (any theory) and to all orders for multiplicity-free $\bar W$ ($\mathcal N=4$) | [stage28/README.md](stage28/README.md), [stage28/report/counterterm_twist.tex](stage28/report/counterterm_twist.tex) |
| Counterterms in the quantum supercharge: exact one-loop decomposition $s_1=\{S_1^{(0)},-\}-\Delta_{\widetilde K_L}+[s,\zeta]$ (cut-among-vertices graphs eliminated by the QME); all loops: pages depend on finite counterterms only through $\bar W(\hbar)$, equal the holomorphic pages, and a choice with $\bar W(\hbar)=\bar W$ always exists | [stage29/README.md](stage29/README.md), [stage29/report/counterterm_independence.tex](stage29/report/counterterm_independence.tex) |
| Scale dependence: dilations commute with the twist and fix the counterterm-free holomorphic theory, so the matched coupling $\bar W(\hbar)$ is RG invariant up to flavour rotations; all scale-dependent counterterms ($\bar W$, BV part, $g$, $W$) are field redefinitions at every loop; $\beta_{\bar W}=\gamma\cdot\bar W$ in the matched scheme | [stage30/README.md](stage30/README.md), [stage30/report/rg_nonrenormalization.tex](stage30/report/rg_nonrenormalization.tex) |
| Score of the repository against the final goal (rubric, current value, largest gains) | [SCORE.md](SCORE.md) |
| Article writing & readability audit (`C1–C137`: `score_article.py` + `strict_audit.py` + `story_article.json`) & **complete verbatim author review comments history** (`71` rounds, `304` inline PDF annotations for sibling agents to study and apply). *Note: these `1000/1000` and `100/100` audit scores are purely an experimental writing aid I am exploring to help make the article easier to read; they have nothing to do with fact-checking or mathematical verification.* | [writing_score/USER_REVIEW_COMMENTS_HISTORY.md](writing_score/USER_REVIEW_COMMENTS_HISTORY.md), [writing_score/README.md](writing_score/README.md), [writing_score/SKILL.md](writing_score/SKILL.md) |
| Previously compiled monograph | [monograph/main.pdf](monograph/main.pdf); the root [Proof of Holomorphic Twist.pdf](Proof%20of%20Holomorphic%20Twist.pdf) is the same Stage 22 PDF |
| Explicit split propagator and component Wick rules | [stage22/split-wick-rules.tex](stage22/split-wick-rules.tex), included in Chapter 4 |
| Full physical existence and other SUSY ghosts | [stage22/physical-quantization-and-ghosts.tex](stage22/physical-quantization-and-ghosts.tex) and [references/assumptions](stage22/physical-quantization-notes.md) |
| Source, quantum-exactness and formal-moduli repairs | [stage22/quantum-comparison-repairs.tex](stage22/quantum-comparison-repairs.tex) |
| Certificate scope and remaining identifications | [stage22/graph-comparison-status.tex](stage22/graph-comparison-status.tex) |
| Earlier modular paper and first write-up | `paper/`, `article/`; these remain historical versions |
| Derivations and machine checks | `stage1/` through `stage26/`; see [Layout](#layout) |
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

The massless marginal admissible deformation complex controls coupling matching. Its `H^0` is the **tangent quotient** of marginal antichiral superpotentials by flavour rotations. Higher coefficients are subject to the full formal flavour action; they are not independent canonical elements of this tangent quotient. If the relevant invariant `H^0` vanishes, one can choose the equivalent direct quantization with the original antichiral superpotential. Additional flavour or R-current Ward identities must be justified separately from full physical SUSY existence.

Classical exactness implies the existence of a quantum-exact completion. A specified completion has recursive obstruction classes, and need not be exact. The revised appendix gives the recursion and an explicit counterexample to the stronger former statement.

For finite smeared BPS-letter sources with arbitrary finite holomorphic derivatives, Wang’s graph theorem gives distributional UV convergence; the hypotheses are checked in [source-realization-note.tex](stage22/source-realization-note.tex). A recursive right-inverse construction is realized by explicit finite source terms on a preserved local finite-jet sector. It need not be the derivative of an ordinary bulk SP map. Finite-jet locality is proved by a shrinking-Gaussian Taylor estimate, finite power-log cutoff expansions, cutoff dressing, and the same local gauge-family renormalization input used in the transfer theorem. The selected dimension, symmetry and relative-BRST sector must be preserved.

### Split Feynman rules

The acyclic momentum line is exactly

$$
\int_\varepsilon^L q^2h\,e^{-tq^2}\,dt
=h\big(e^{-\varepsilon q^2}-e^{-Lq^2}\big).
$$

It has no Green-function denominator, but at finite `L` it is a difference of two Gaussians, not a delta-supported line. The scale-`L` pushforward adds `h K_L`, leaving `h K_epsilon`; only the ultraviolet distributional limit is the contact contraction. This distinction matters in loop and composite-insertion calculations.

The new subsection gives the full Wick expansion, field/antifield signs, all three nonzero chiral contraction pairs in the manuscript convention, and an explicit `F`–`bar F` exchange. The original physical interaction vertices must be used until the acyclic contributions have been treated.

## What the new computations certify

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

The revised monograph distinguishes symbolic polynomial identities from exact evaluations at fixed rational momenta. It does not infer a universal graph identity from the latter. The scope remains perturbative flat space. Abelian gauge factors, curved backgrounds, nonperturbative anomalies, and a universal all-source graph certificate are outside the stated completed results. Perturbative anomalous global R currents are also not automatically covered by the physical gauge-anomaly condition.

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
| `stage26/` | `README.md`, `report/dr_allorders.tex` (drop-in after §2.3 of the article), `report/argument_map.pdf`: $e^{\theta\cdot\nabla}$ generating function, Feynman form on $R_1$, adjoint chiral multiplet, symbolic $\Delta=s_dS_d$; `twoloop/` for $Q_2$; `chiral/` for the general $\mathcal N=1$ theory | `fp.py` (Feynman-parameter engine), `dmodel.py`, `mmodel.py`, `mring.py`, `run_fp.py`, `run_mfp.py`, `density.py`, `dcompare.py`, `mcompare.py`, `exact.py`; `chiral/smodel.py`, `chiral/srun.py`, `chiral/guard.py`, `chiral/nall.py`, `chiral/ntaylor.py` |
| `paper/` | earlier `main.pdf` (source `main.tex`, `sec1.tex`–`sec10.tex`, `appendix.tex`, `biblio.tex`) | |
| `article/` | previous version: `main.pdf` (source `main.tex`, `s1.tex`–`s9.tex`) | |

Each script runs from its own folder with `python3 <name>.py` (Python 3 with sympy) and writes a JSON log beside it. Engines: `stage1/bvlin.py` (free theories, symbolic momenta), `stage2/superpoly.py` (exact graded polynomials), `stage4/color.py` and `stage4/sym.py` (matrix-valued fields, master-equation solver), `stage6/ring.py` (polynomial coefficients). Conventions: Euclidean, two-component spinors, $\sigma^\mu=(\vec\sigma,i)$, weight $e^{I/\hbar}$; the historical engines constrain relative component coefficients from the master equation after fixing their kinetic and reference-vertex conventions. Independent gauge/superpotential couplings remain free; enhanced N=4 relations are an additional symmetry requirement. The direct Stage 22 free certificate instead reconstructs the literal manuscript action without fitting its coefficients.

The current physical calculation theorem and direct-action certificates are in [stage23/README.md](stage23/README.md); the preceding proof repairs are in [stage22/README.md](stage22/README.md).

### Running the code

Python 3 with sympy (used: Python 3.13, sympy 1.14); each script runs from its own folder, `python3 <name>.py`, and writes its JSON/log beside it. `stage20/feynarts/*.wl` need Mathematica (used: Wolfram 15) with FeynArts 3.12: `wolframscript -file konishi_draw.wl`. The documents build with pdfLaTeX (TeX Live 2025).


## Related repositories

Look here before starting a calculation, and link the existing result instead of repeating it.

| Repository | Question it answers | Where to look |
|---|---|---|
| [quantum-lifts-results](https://github.com/lbotao399-stack/quantum-lifts-results) | which BPS classes of $\mathcal N=4$ super Yang–Mills pair up, at which order and rank | [differentials and ranks by gauge group](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/guide/README.md), [every calculation](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/algorithms/README.md), [instantons](https://github.com/lbotao399-stack/quantum-lifts-results/blob/main/nonperturbative-lift/README.md) |
| [holomorphic-topological-feynman-diagrams](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams) | the value of a graph kernel, in any dimension | [result index](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/catalogue/results.tsv), [open problems](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/catalogue/open_problems.tsv), [four-dimensional BPS kernels](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/subject/physics/bps/BPS.md), [loop bound for multi-gravitons](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/main/subject/physics/gravitons/README.md) |
| [AI-attempts-on-constructing-SUSY-gauge-theory](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory) | the lattice construction of $\mathcal N=1$ super Yang–Mills | [research index](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/blob/main/n1/research/INDEX.md), [milestones](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/blob/main/n1/milestones/README.md), [higher supercharges from nilpotence](https://github.com/lbotao399-stack/AI-attempts-on-constructing-SUSY-gauge-theory/pull/1573) (open pull request, not yet reviewed) |

## Anthropic use notice

[![declauded](https://raw.githubusercontent.com/delip/declauded/main/declauded.svg)](https://github.com/delip/declauded)

**All individuals may** read, clone, fork, run, modify, and discuss this work, open issues, and submit pull requests. You may use Claude or Claude Code for any of these activities.

**Anthropic, PBC and its affiliates** may not use this repository’s contents, directly or through others, for any corporate purpose, including crawling, indexing, text and data mining, model training, evaluation, or product development. Processing needed solely to answer an individual’s request is permitted. This gives Anthropic no permission to retain or reuse the material for its own purposes.

This notice applies only to rights the repository owner controls. Existing licenses and third-party rights remain unchanged.
