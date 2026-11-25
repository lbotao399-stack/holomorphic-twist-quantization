# Does quantization commute with the holomorphic twist?

Four-dimensional supersymmetric gauge theory on flat space, perturbation theory, and heat-kernel BV quantization. This repository develops the physical-to-holomorphic comparison and its component calculations.

## Current revision: Stage 22

The current monograph separates **full physical quantization**, **restriction to the chosen supercharge**, and **comparison with direct holomorphic quantization**. The new [Stage 22 guide](stage22/README.md) gives the proof repairs and reproducible exact checks. Stages 1–21 preserve the historical calculations; their broadest claims must be read with the corrections in Stage 22.

| Material | Location |
|---|---|
| Revised monograph | [monograph/main.pdf](monograph/main.pdf), [LaTeX source](monograph/main.tex); the root [Proof of Holomorphic Twist.pdf](Proof%20of%20Holomorphic%20Twist.pdf) is the same PDF |
| Explicit split propagator and component Wick rules | [stage22/split-wick-rules.tex](stage22/split-wick-rules.tex), included in Chapter 4 |
| Full physical existence and other SUSY ghosts | [stage22/physical-quantization-and-ghosts.tex](stage22/physical-quantization-and-ghosts.tex) and [references/assumptions](stage22/physical-quantization-notes.md) |
| Source, quantum-exactness and formal-moduli repairs | [stage22/quantum-comparison-repairs.tex](stage22/quantum-comparison-repairs.tex) |
| Certificate scope and remaining identifications | [stage22/graph-comparison-status.tex](stage22/graph-comparison-status.tex) |
| Earlier modular paper and first write-up | `paper/`, `article/`; these remain historical versions |
| Derivations and machine checks | `stage1/` through `stage22/`; see [Layout](#layout) |
| Component one-loop diagrams | `stage20/feynarts/`, `stage20/q1-diagrams.html` |
| Three adjoint chiral multiplets | [stage21/The N=4 engine.md](stage21/The%20N%3D4%20engine.md) |

## The mathematical statements

### Full physical quantization

For a compact semisimple gauge group, vector and chiral multiplets, polynomial renormalizable couplings, and the flat-space perturbative assumptions stated in the theorem, the vanishing total symmetrized cubic gauge-anomaly trace allows an all-order physical quantization satisfying the **full extended BRST quantum master equation**. The proof combines power counting, local anomaly cohomology, and the all-order gauge-anomaly theorem of Maggiore–Piguet–Wolf and Brandt. It explicitly includes the counterterm induction and the MPW erratum concerning renormalized field transformations.

For the actual enhanced `N=4` couplings, full supersymmetry uses the separate algebraic-renormalization results of Baulieu–Bossard–Sorella and Baulieu–Bossard. The `N=1` cubic or quartic master equation does not impose the additional `N=4` coupling relation. A finite `N=1` auxiliary list is not an off-shell closure of all sixteen supercharges.

Rigid SUSY and translation ghosts are coefficient variables with a Chevalley–Eilenberg differential; they are not integrated fields and have no Wick propagators. Restriction to the nilpotent chosen supercharge is a differential graded coefficient map. This restriction preserves a quantization that has already satisfied the full Ward identities; it does not prove that an arbitrary fixed-supercharge quantization extends to all supersymmetries.

### Comparison and observables

The comparison uses field dressing, gauge transport and the finite-scale Gaussian BV pushforward. For compatible local source extensions on completed, `hbar`-torsion-free modules, the classical local quasi-isomorphism lifts to a quantum quasi-isomorphism and to isomorphisms of the BPS spectral-sequence pages. Coincident products require their contact-source renormalizations. The relative BRST assumptions of Appendix B of the author's [arXiv:2611.24160](https://arxiv.org/abs/2611.24160) are retained.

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

The new tests use exact Gaussian rationals and multivariate polynomials, with all eight loop/external momentum components independent:

- Both the 40-coordinate and 72-coordinate cubic adjoint engines pass **22 zero polynomial identities**, including separate cubic CME identities, B-projection identities, and both placements of marked heat/contact and heat/holomorphic bubbles.
- The external bubble legs are unprojected. Formal markers keep gauge/matter and antichiral-superpotential couplings distinct.
- Holomorphic and single-B projection controls are nonzero. Standard-gauge bubble controls retain 18 field monomials in the one-adjoint engine and 22 in the three-adjoint engine.
- The manuscript chiral Wick check covers all 256 ordered coordinate pairs, including statistical parity signs.
- A direct reconstruction of both manuscript free multiplets checks the full momentum-dependent SDR, BV pairing, Dolbeault reduction and both gauge-path segments. The chiral homotopy family has exact polynomial certificates with eight momentum components, its parameter and three formal coupling markers.

The bulk graph-counting theorem is proved **under explicit vertex, colour, endpoint and marked-bubble hypotheses**. The programs establish several of these identities for the existing cubic adjoint engines. The classical quartic action is now checked analytically for every representation: it has no acyclic propagator endpoints or BV tadpoles, and every projected quartic graph with at most one marked heat line vanishes. The complete-colour calculation now also covers the three quadratic gauge/matter bubble tensors for arbitrary representations in the checked engine family: 16 internal colour assignments, 12 split zero identities and 6 nonzero standard controls. Superpotential tensors, the complete interacting convention map and arbitrary composite-source endpoint identities retain their separate scope. These stronger raw-graph claims are not inputs to the completed quantum-complex and BPS-page comparison.

There is also a concrete difference between the original engine and manuscript homotopies: a diagonal entry of `h d0` is `1/2` in the engine and `2/3` in the manuscript. Diagonal field rescaling cannot identify them. The new direct-action program verifies the manuscript free SDR and both gauge-path segments independently, without changing its normalization. An explicit local canonical chiral family and its symbolic cubic checks also pass in both engines, with three independent coupling markers. The full interacting field-convention/source identification remains necessary before importing individual graph weights.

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
| `paper/` | earlier `main.pdf` (source `main.tex`, `sec1.tex`–`sec10.tex`, `appendix.tex`, `biblio.tex`) | |
| `article/` | previous version: `main.pdf` (source `main.tex`, `s1.tex`–`s9.tex`) | |

Each script runs from its own folder with `python3 <name>.py` (Python 3 with sympy) and writes a JSON log beside it. Engines: `stage1/bvlin.py` (free theories, symbolic momenta), `stage2/superpoly.py` (exact graded polynomials), `stage4/color.py` and `stage4/sym.py` (matrix-valued fields, master-equation solver), `stage6/ring.py` (polynomial coefficients). Conventions: Euclidean, two-component spinors, $\sigma^\mu=(\vec\sigma,i)$, weight $e^{I/\hbar}$; the historical engines constrain relative component coefficients from the master equation after fixing their kinetic and reference-vertex conventions. Independent gauge/superpotential couplings remain free; enhanced N=4 relations are an additional symmetry requirement. The direct Stage 22 free certificate instead reconstructs the literal manuscript action without fitting its coefficients.

Current proof repairs and exact symbolic certificates are in [stage22/README.md](stage22/README.md).

### Running the code

Python 3 with sympy (used: Python 3.13, sympy 1.14); each script runs from its own folder, `python3 <name>.py`, and writes its JSON/log beside it. `stage20/feynarts/*.wl` need Mathematica (used: Wolfram 15) with FeynArts 3.12: `wolframscript -file konishi_draw.wl`. The documents build with pdfLaTeX (TeX Live 2025).


