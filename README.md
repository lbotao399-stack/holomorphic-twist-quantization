# Does quantization commute with the holomorphic twist?

Four-dimensional $\mathcal N=1$ off-shell supersymmetric gauge theory on flat space, perturbation theory, Costello's heat-kernel BV formalism. One commuting chiral supersymmetry ghost $\xi_0$; twisting means setting $\xi=\xi_0$.

## Contents

| What | Where |
|---|---|
| Monograph, the current write-up: *Renormalized Perturbative Quantization and the Four-Dimensional Holomorphic Twist* | [`monograph/main.pdf`](monograph/main.pdf) (source `monograph/main.tex`); the same PDF as [`Proof of Holomorphic Twist.pdf`](Proof%20of%20Holomorphic%20Twist.pdf) |
| Paper, modular LaTeX sources (previous version) | `paper/` (`main.tex`, `sec*.tex`, `appendix.tex`, `biblio.tex`) |
| First write-up | `article/`, [`Quantization commutes with the holomorphic twist.pdf`](Quantization%20commutes%20with%20the%20holomorphic%20twist.pdf) |
| Derivations and machine checks, in the order they were done | `stage1/` … `stage21/`. Each folder has a note (`.md`) stating what was shown and how, the scripts that check it, and their JSON/log output. Index: [Layout](#layout) |
| One-loop graphs of the original theory for the Konishi-type operator, drawn with FeynArts | `stage20/feynarts/` (models, scripts, PDF/SVG/PNG), page `stage20/q1-diagrams.html` |
| The N=4 matter content (three adjoint chiral multiplets, $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$) | `stage21/` |

The monograph and the paper cite scripts by their paths (`stageN/...`), so the folders keep the names they had while the work was done.

## Answer

Yes, perturbatively. The monograph [`Proof of Holomorphic Twist.pdf`](Proof%20of%20Holomorphic%20Twist.pdf) (source `monograph/main.tex`; the earlier modular source is in `paper/`) is the self-contained account. It is written in the notation of Costello and Costello–Gwilliam, with a parallel formulation in Euclidean BV-pAQFT, a review chapter that fixes all notation, twelve figures, and full proofs. The earlier write-up [`article/main.pdf`](article/main.pdf) (also `Quantization commutes with the holomorphic twist.pdf`) is kept as the previous version: the stage notes and scripts use its notation, and Appendix A of the paper gives the correspondence. Stages 8–10 remove the three hypotheses of Stage 5, state the result for a general gauge group, matter representation and superpotential, settle the remaining hypothesis (S), and derive the one-loop supercharge; Stages 11–12 check it by direct loop computations in the physical theory, first on the Konishi operator and then on every entry:

- **Transfer.** There is a map $\tau$ from quantizations of the physical theory at $\xi_0$ to quantizations of the holomorphic theory, built from explicit operators at every scale and at finite cutoff, which is a weak homotopy equivalence and matches obstructions. It holds over any base ring, hence with sources for local operators.
- **Existence.** A quantization at $\xi_0$ of the physical theory exists to all orders if and only if the symmetrized cubic trace over the matter representation vanishes. This is an all-order statement from a one-loop computation.
- **Comparison.** "Quantize then twist" is homotopic to the direct, counterterm-free, one-loop-exact holomorphic quantization, up to classes in $H^0$ of the admissible holomorphic deformation complex. Stage 9 computes it with matter: $H^0$ is the space of marginal antichiral superpotentials modulo flavour rotations of $\bar W$. It is zero for pure super Yang–Mills and for $\mathcal N=4$ with its $SU(3)$ symmetry, so there the two agree exactly; otherwise they agree up to a formal redefinition of the antichiral couplings.
- **One-loop supercharge.** Stage 10 computes $Q_1$ on all pairs of letters of the holomorphic theory in closed form and carries it to the physical letters $\bar\phi,\psi_1,\bar\lambda,F^{2,0}$ with the inverse of the transfer. The Konishi anomaly is the simplest instance.
- **Direct check.** Stage 11 computes $Q_1(\bar\phi\psi_1)$ in the physical theory itself, with all component fields and the cutoff. The graphs give the ghost–gaugino term $\tfrac{i g^2}{16\pi^2}\operatorname{tr}_{\mathcal R}(\partial_ac\,\bar\lambda_{\dot a})$, which equals $\tfrac{g^2}{8\pi^2}\epsilon^{\dot\alpha\dot\beta}\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot\alpha}\bar\lambda_{\dot\beta})$ plus an exact term with an explicit primitive: the value derived through the transfer, with the same sign. The check also corrected two factors of two in earlier cross-checks (below); no theorem changed.
- **All entries.** Stage 12 computes every entry of the table of $Q_1^{\rm phys}$ in the full physical theory (dynamical gauge multiplet, adjoint matter, superpotential, all fields and antifields, symbolic momenta), with up to two derivatives on the letters. Each raw answer has up to 34 components and depends on the regulator through $\log\tfrac32$; each satisfies its Ward identity exactly and reduces to the table entry by an explicit finite counterterm. All sixteen agree with the table derived through the transfer.

- **All loop orders and covariant operators (Stage 15, Section 10 of the paper).** $Q_n$ is defined in the renormalized physical theory by the Ward identity for composite operators; in an adapted operator-mixing scheme the classical twist map intertwines it with the holomorphic $Q_n$ for every $n$. The transfer sets the holomorphic gauge connection to zero exactly, so covariant derivatives become ordinary ones; no physical graph with such a gauge-field leg was computed directly. $[Q_0,Q_1]=0$ holds exactly and $Q_1^2\neq0$, which forces a unique two-loop term (coefficient $1/24$). A closed formula for the planar $Q_n$, an integral over totally non-negative pairs of points of a simplex, passes nilpotency tests through five loops; in Stage 15 it was a conjecture for $n\ge2$ (Conjecture 10.9 of the paper); it is a theorem of Li–Liu–Chang, arXiv:2611.24160, re-derived in Stage 16 and compared with their kernel there.
- **$Q_n$ from graphs (Stage 16; not in the PDF).** For a cubic interaction the only graphs that contribute to $Q_n$ are the fan graphs (operator joined to $n+1$ cubic vertices in a chain); this and the flat measure on the region $R_n$ follow for all $n$ from the operatope representation of Budzik–Gaiotto–Kulp–Wu–Yu (arXiv:2207.14321: one form in $\bar x/t$ for the heat kernel and the propagator, Laman conditions, flat measure on the region of Kirchhoff currents), restated at the scale $L$; the method is theirs, and the fan kernel and the classification are in Li–Liu–Chang, arXiv:2611.24160; `stage16/compare_fan_kernel.py` shows their current-division density is the Jacobian of the barycentric coordinates of the output points, so the two kernels are equal ([comparison](stage16/Comparison%20with%20arXiv%202611.24160.md)). What this stage adds: the one-step inverse Kirchhoff map and the component checks. The letter structure $B_n$ and its sign are confirmed by exact Wick contraction in components for $n=1,2,3$ on all words and all positions of the heat kernel, and for $n=4$ on 17 words; the other two-loop graph vanishes identically. Through the exact map this gives $Q_1,Q_2,Q_3$ on gauge-covariant operators of the original theory with covariant derivatives (tables in `stage16/physical_tables.md`). Direct graphs of the original theory now cover derivative orders 0–3 at one loop and two external legs; no graph of the original theory with a gauge-field leg from a covariant derivative, and none at two loops, was evaluated directly.
- **The bridge for every $Q_n$ (Stage 18; not in the PDF).** In the split gauge every graph of $Q_n$ of the original theory, with bare vertices, cohomology external legs and an operator in $\bar\phi,\bar\lambda,\psi_1+\bar F^+,f_{12}+\lambda_2^+$ with covariant derivatives to all orders in $g$, equals the holomorphic graph of $\iota_\infty^*O$, for every $n$. The proof is a case analysis resting on finite machine checks; the key one is that no term of the cubic vertex has two legs on which a contact line can end. Counterterms (`Counterterms in the split gauge.md`): taken as singular parts, they vanish when all their legs, or all but one, are on cohomology or contact inputs, so the effective interaction and the renormalized operators restricted to cohomology are exactly holomorphic, and the bridge holds with them. A counting of $b$/$\beta$-type letters (each holomorphic vertex carries one, each holomorphic line uses one, acyclic structures carry none) shows that every graph with an acyclic leg or line is a tree. So in the split gauge the original theory needs no counterterms and no finite corrections at any loop, every loop graph is holomorphic, and the bridge is unconditional at every loop.
- **Graphs of the original theory (Stage 17; not in the PDF).** With the 40-coordinate vertices of the original theory. Standard gauge, one loop: triangles with the gaugino field as operator letter agree with the holomorphic ones (20 pairs, derivative order $\le2$); every two-letter-to-one-letter graph vanishes identically, also with the gauge field $A_a$ of a covariant derivative as a letter (64 pairs), so $Q_1$ on gauge-covariant words is the formula to leading order in the fields; triangles with $A_a$ as a letter are not zero and depend on the regulator, and the box graphs they combine with were not computed. Split gauge ($G=\iota\bar\partial^*p+q^2h'$, every field still on every line): $A_a$ has no propagator and its antifield occurs only in $A_a^+[A_a,c]$, so a graph with a letter $A_a$ vanishes or keeps an external $A_a$, at every loop order; the cubic vertex maps cohomology fields to cohomology fields; closed loops of contact lines with two and three vertices vanish; at one loop all 64 pairs give the holomorphic triangle with no regulator dependence; the fan of the original theory at one loop (16 + 48 words) and at two loops (64 words of closed letters, 192 words with one gaugino or gauge-field letter, every position of the heat kernel) has, pointwise in the loop momenta, the numerator of the holomorphic fan, with coefficient $B_2$ on the 13 words where it was compared and the same 20 non-zero words; the other two-loop graph vanishes. Not evaluated: standard-gauge graphs with three or more external legs or two loops; the fan of the original theory beyond two loops.

- **Split gauge and standard gauge (Stage 19; not in the PDF).** The two gauges are joined by an explicit path of gauge-fixing operators; quantizations lift along it (Theorem thm:path), so $Q_n$ in the two gauges differ by an explicit conjugation and their classes agree. One-loop check: the classes of $Q_1$ are the same at five points of the path.
- **The Konishi graphs and the chiral superpotential (Stage 20; not in the PDF).** For $Q_1\operatorname{tr}(\psi_+D_{+(\dot a}D_{+\dot b)}\bar\phi)$ and the Konishi operator $\operatorname{tr}\psi_+\bar\phi$ exactly four graphs of the original theory are non-zero; FeynArts generates and draws them. Each graph's amplitude is the flat integral over one of the three triangles that the centroid cuts from the region $0\le x\le y\le1$ (Konishi shares $\tfrac16,\tfrac16,\tfrac13,\tfrac13$). The chiral superpotential $W$ is settled by a charge $\chi=\#\phi+\#\psi_2-\#\phi^+-\#\psi_2^+$: vertices have $\chi\ge0$, $W$ terms $\chi=2$, split-gauge lines are neutral, so $W$ never reaches $Q_n$ on cohomology, at any loop.
- **N=4 (Stage 21; not in the PDF).** A three-flavour engine with $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$ and its conjugate, couplings from the master equation. The facts behind the bridge and the charge argument hold term by term; $Q_1$ on all 64 letter pairs and four derivative patterns agrees with the holomorphic theory with $W$ on, off, or with every charged term deleted; one-loop $W$ graphs with free legs vanish identically.

For the Wess–Zumino model the statement is proved with explicit regularized homotopies. A one-loop test with nonlinear supersymmetry passes exactly.

## What is claimed

For a renormalizable off-shell $\mathcal N=1$ gauge theory with semisimple gauge algebra, $R$-charges in $(0,2)$ and vanishing cubic anomaly, to all orders in $\hbar$ and relative to the cited theorems of Costello, Costello–Gwilliam, Williams and Wang:

- every quantization of the physical theory compatible with the supercharge, defined with a cutoff and all its counterterms, is carried by an explicit transfer, at every finite scale and finite cutoff, to a quantization of the holomorphic twist;
- that quantization is homotopic to the direct, counterterm-free one, with $\bar W$ replaced by $\bar W(\hbar)$: a finite renormalization of the antichiral couplings along $\mathrm{Marg}/\mathfrak f\cdot\bar W$, absent for pure super Yang–Mills, for $\mathcal N=4$ with its flavour symmetry and whenever the flavour orbit of $\bar W$ is open;
- the same holds with sources, so the complexes of local operators with their loop filtrations are quasi-isomorphic.

"Homotopic" means equal up to a BV-exact term at every scale, which is the equality appropriate to renormalized theories.

The two steps that were only argued in a few lines are written out in full in Stage 13: the locality of the pushed-forward family, proved by a support argument in the parametrix form of the definition of a theory, and the pure-gauge part of the deformation cohomology for a general semisimple algebra, which is the rigidity of semisimple Lie algebras (Whitehead's lemma). The first proof also gives the compatibility of the pushforward with supports and with the factorization product.

Not part of the claim, or resting on citation:

- the compatibility with the factorization product for the change of gauge rests on the cited construction of Costello–Gwilliam for families of theories;
- the cited foundations include the equivalence of the heat-kernel and parametrix formulations of a theory;
- nothing nonperturbative; no Abelian gauge factors; no curved backgrounds;
- the proof has not been checked by a second reader.

## The chain

| Step | Map | Nature | Where |
|---|---|---|---|
| 1 | Lorenz–Feynman gauge → half-supersymmetric gauge $\Psi_\xi=c'(\partial\!\cdot\!V+iD)$ | path of gauge fixing operators; path lifting proved | Stages 1, 8 |
| 2 | twist = specialization: $J^{\rm tw}[L]=\Upsilon_L(I[L](\xi_0)-q)$ | exact at each scale | Stage 2 |
| 3 | physical → split gauge, through the block-diagonal intermediate | two straight paths; explicit homotopy at finite cutoff | Stages 1, 8 |
| 4 | ultralocal pushforward $Z_{\rm hol}[L]=R\,e^{\hbar\kappa_L\partial_{h'}}Z[L]$ | exact at each scale | Stage 3 |
| 5 | classical limit is holomorphic BF | proved | Stage 4 |
| 6 | uniqueness: $H^{-1}=H^0=0$ | computed | Stage 5 |
| 7 | observables: filtered quasi-isomorphisms | proved up to the cited step | Stage 6 |

## What is proved, computed, cited, assumed

**Proved, with every identity machine-checked exactly**

- the gauge $\Psi_\xi$ commutes with the linear chiral supercharge; ordinary Lorenz gauge does not;
- the dressing theorem and the pushforward theorem;
- the splitting of the twisted complexes into Dolbeault complexes plus constant unit pairs, compatible with the BV pairing, with constant contracting homotopy;
- the physical gauge fixing operator compressed to the minimal part is $\bar\partial^*$;
- the reduced classical theory is holomorphic BF (symmetry argument for all arities, computation through arity four); for $\mathcal N=4$ in $\mathcal N=1$ form it is BF plus three adjoint $\beta\gamma$ systems with the antichiral superpotential;
- for the Wess–Zumino model, $I[L]=\bar W+Q_sX[L]$ at every scale, and the Wilsonian superpotential statement as a corollary.

**Computed**

- the symmetric marginal deformation complex of holomorphic BF: $H^{-1}=H^0=0$, the action is exact, and $H^1$ without $B$ legs is spanned by one completed anomaly cocycle;
- the one-loop anomaly of a charged chiral multiplet, both ways: $4X/16\pi^2$ on each side, difference zero; the consistent $(c,V,V)$ anomaly is one third of it and equals the standard $\tfrac1{24\pi^2}\epsilon\operatorname{tr}(c\,dV\,dV)$ of *Chiral anomaly*;
- the one-loop supercharge on the Konishi operator, in the physical theory and in the holomorphic theory: equal, and equal to the value derived through the transfer (Stage 11);
- every entry of the table of $Q_1$, in the physical theory with a dynamical gauge multiplet and in the holomorphic theory, with up to two derivatives on the letters: equal, and equal to the table derived through the transfer (Stage 12).

**Cited**

- Costello, *Renormalization and effective field theory*, and Costello–Gwilliam II: existence of local counterterms for a scheme; the obstruction is local and closed; lifts form a torsor. The fibration over gauge fixing operators is no longer cited: Stage 8 proves the path lifting that is used;
- Williams, *Renormalization for holomorphic field theories*, Theorem 3.4 and Proposition 4.4;
- Wang, *Feynman graph integrals on $\mathbb C^d$* (arXiv:2401.08113), for finiteness beyond one loop when sources are present;
- Brandt's classification of anomaly candidates, for equivariance in $\xi$ only;
- the identification of the twisted $\mathcal N=4$ theory with holomorphic Chern–Simons theory on $\mathbb C^{2|3}$.

**The former hypotheses H1–H3 (Stage 8)**

- (H2) proved: the paths are families over the interval with an explicit primitive for the derivative of the propagator; the homotopy formula holds at finite cutoff and is machine-checked; path lifting follows by an explicit induction.
- (H3) proved: the pushforward and the dressing act on obstructions and deformations by the classical elimination map, which is a quasi-isomorphism.
- (H1) at $\xi_0$: proved, if and only if the cubic matter trace vanishes. Equivariance in $\xi$ (polynomial dependence, Lorentz invariance): proved for semisimple gauge algebras when $(\operatorname{Sym}^3\mathfrak g^*)^{\mathfrak g}=0$ (your *Semisimple induction*, transported to the new gauge) or when (S) holds; it uses Brandt's classification.

**Hypothesis (S) (Stage 9)**

- Settled: for semisimple gauge algebras and $R$-charges in $(0,2)$, $H^0=\mathrm{Marg}/\mathfrak f\cdot\bar W$ and $H^{-1}$ is the stabilizer of $\bar W$ in the flavour algebra. Proved by a filtration argument and computed by machine in eleven cases with matrix-valued fields.

**Still assumed**

- The foundations cited below.

## Limits

- Perturbative only. Instantons, the $U(1)_R$ anomaly as a nonperturbative effect, and fortuity are outside.
- Flat space, constant coefficients. Nothing is said about curved backgrounds.
- One supercharge. For $\mathcal N=4$ only the supercharges of an $\mathcal N=1$ subalgebra are covered; the other twelve and the superconformal ghosts are not.
- The deformation cohomology with matter is computed for matrix-valued fields and single-trace functionals; the general semisimple case rests on a filtration argument. Abelian factors add charge deformations and are excluded.
- $Q_1$ of the physical theory is derived through the transfer and confirmed by direct one-loop computation for every entry, for matrix-valued fields with one adjoint multiplet, planar part, up to two derivatives on the letters. Other algebras and representations change only colour factors. Its normalization is tied to the standard chiral anomaly, not to a superspace convention. $Q_2$ is not computed.
- The counterterms along the gauge paths exist by Costello's theorem; they are not computed. The transfer is explicit at finite cutoff; the limit is by induction on the order.
- No specific physical counterterm was computed together with its primitive in the twisted complex.
- $H^1$ with $B$ legs is not computed; it concerns existence at higher orders.
- Loop computations with a dynamical gauge field exist at one loop only (Stage 12). Stages 6 and 11 have a background vector multiplet.
- Corrections to the supercharge on composite operators were computed directly in the physical theory at the bilinear level only (two external legs); the terms with more legs, which complete them covariantly, were not.
- The locality of the pushed-forward family and its compatibility with the factorization product are proved in Stage 13; for the change of gauge the factorization structure is cited.
- The $(c,V,V)$ anomaly is $1/24\pi^2$, as in *Chiral anomaly*. The first version of Stage 6 gave $1/12\pi^2$: it summed the six orderings of each wheel, which counts every graph twice (corrected in Stage 11). The cross-check `stage10/anomaly_check.py` had a compensating factor: its loop carried two flavours. The translation of $\Psi_\xi$ to Weinberg's four-component conventions is not done.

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
| `stage21/` | `The N=4 engine.md` | `phys.py` (three adjoint chiral multiplets, W = tr Phi_1[Phi_2,Phi_3] and its conjugate, couplings from the master equation), `common3.py`, `facts3.py` (charges, lines, the facts (T), (3), (B1), (B2)), `graphs3.py` (Q_1 on all 64 letter pairs, split gauge against holomorphic, W on/off/charged deleted), `w_loops3.py` (W loops with free legs) |
| `paper/` | `main.pdf` = `Proof of Holomorphic Twist.pdf` (source `main.tex`, `sec1.tex`–`sec10.tex`, `appendix.tex`, `biblio.tex`) | |
| `article/` | previous version: `main.pdf` (source `main.tex`, `s1.tex`–`s9.tex`) | |

Each script runs from its own folder with `python3 <name>.py` (Python 3 with sympy) and writes a JSON log beside it. Engines: `stage1/bvlin.py` (free theories, symbolic momenta), `stage2/superpoly.py` (exact graded polynomials), `stage4/color.py` and `stage4/sym.py` (matrix-valued fields, master-equation solver), `stage6/ring.py` (polynomial coefficients). Conventions: Euclidean, two-component spinors, $\sigma^\mu=(\vec\sigma,i)$, weight $e^{I/\hbar}$; all supersymmetry and coupling coefficients are solved from the master equation, none is assumed.

### Running the code

Python 3 with sympy (used: Python 3.13, sympy 1.14); each script runs from its own folder, `python3 <name>.py`, and writes its JSON/log beside it. `stage20/feynarts/*.wl` need Mathematica (used: Wolfram 15) with FeynArts 3.12: `wolframscript -file konishi_draw.wl`. The documents build with pdfLaTeX (TeX Live 2025).

