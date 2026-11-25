# Physical quantization and full rigid ghosts: proof audit

## Result and scope

`physical-quantization-and-ghosts.tex` adds an independent route to physical existence:

1. Ordinary component power counting bounds bulk counterterm densities by dimension four.
2. The quantum action principle makes the next master-equation obstruction local and closed in the **full** extended BRST complex.
3. For a semisimple gauge algebra, vector/chiral multiplets and constant couplings, the full N=1 anomaly classification leaves only supersymmetric completions of the consistent gauge anomaly.
4. Adler–Bardeen sets their coefficients to zero at every order if the one-loop cubic matter trace vanishes.
5. A finite local counterterm cancels the remaining exact obstruction. The displayed bracket expansion fixes its sign and order.
6. Restriction to one nilpotent supercharge is a differential-algebra map and commutes with Wick contraction, subtraction and the quantum master equation.

This replaces the earlier inference from Brandt's result to an unproved injectivity statement for the **chiral-ghost-only** complex. The existence theorem uses established physical renormalization results as inputs; it is not claimed as a new independent proof of those literature theorems. Its purpose is to make the hypotheses and the physical starting point of this repository's comparison theorem explicit.

The setting is local formal perturbation theory on flat space around the trivial vacuum, with the cubic superpotentials in the monograph. General higher-degree superpotentials require the effective-field-theory counterterm space and are not covered by the power-counting-renormalizable statement. No background supergravity or spacetime-dependent gauge coupling is introduced. Additional current Ward identities need their own anomaly analysis.

## Primary sources checked

| Source | Precise material used |
| --- | --- |
| [Maggiore–Piguet–Wolf, hep-th/9507045 v2](https://arxiv.org/pdf/hep-th/9507045) | Table 1: engineering dimensions. Section 3.1: stability. Section 3.2: supersymmetric Adler–Bardeen anomaly. Section 5: all-order cancellation from one-loop cancellation after setting global ghosts to zero. **Erratum, printed pp. 27–28:** component wave-function factors and linear supersymmetry transformations can renormalize in Wess–Zumino gauge. |
| [Brandt, hep-th/0212070 v2](https://arxiv.org/pdf/hep-th/0212070) | Section 7(g),(m), Eq. (7.8): semisimple/no-linear-multiplet full N=1 anomaly classification. Section 9(a): auxiliary-field formulation. Section 10: extension to superpotentials and other invariant Lagrangians. This is a full super-Poincaré BRST result, not a computation of the smaller chiral-only complex. |
| [Baulieu–Bossard–Sorella, hep-th/0605164 v2](https://arxiv.org/pdf/hep-th/0605164) | Sections 3.1–3.2: absence of N=4 anomaly and stability using a sufficiently large off-shell supersymmetry subalgebra; the physical N=4 coupling relations are required. |
| [Baulieu–Bossard, hep-th/0609189 v2](https://arxiv.org/pdf/hep-th/0609189) | Section 2.1, Eq. (7): full-spinor supersymmetry source action including quadratic source terms for on-shell closure. Section 2.2: physical and BRST-exact composite sources. Section 3.2, Eq. (20): quantum-action-principle locality and explicit order-by-order symmetry restoration. |
| [Intriligator–Wecht, hep-th/0304128 v3](https://arxiv.org/pdf/hep-th/0304128) | Sections 2.1–2.2, Eqs. (2.10)–(2.12): mixed R/flavour–gauge anomalies, fermion charges and the distinction from background-current 't Hooft anomalies. |
| [Li–Liu–Chang, arXiv:2611.24160](https://arxiv.org/abs/2611.24160) | Appendix B's own ghost `epsilon`, decomposition into `D_k`, and distinction between a renormalized physical BRST/supercharge complex and the independently quantized holomorphic model. The locally checked source is the author's `All-loop-holomorphic-kernels/main.tex`. |

## Full N=4 versus the current component engine

The N=1 presentation with three adjoint chirals proves the four manifest supersymmetries. Full N=4 existence uses the separate N=4 literature result. The finite N=1 auxiliary list does not close all sixteen supercharges off shell; full BV needs the corresponding higher-antifield terms or a valid shadow-field construction. The 72-coordinate fixed-supercharge engine is not a machine verification of all those Ward identities.

The N=4 theorem concerns the actual N=4 action. A general N=1 cubic superpotential with free `y,ybar` is not constrained to the N=4 Yukawa/gauge relation merely by its N=1 classical master equation.

The sixteen supercharges here are Poincaré supercharges. Appendix B of the author's paper needs gauge ghost number and Lorentz `J_L`, not the conformal `S` supercharges or a local R-current Ward identity. This supplies the required restricted differential, subject to Appendix B's relative-BRST and bounded-filtration hypotheses. No full background superconformal Ward problem is being claimed.

For the actual N=4 charges `r_i=2/3`, the mixed R–gauge-squared trace is exactly `[1+3(2/3−1)] tr_ad(t_A t_B)=0`. The corresponding SU(3) trace is `tr_fl(m) tr_ad(t_A t_B)=0` because `m` is traceless. The cubic R 't Hooft trace is nevertheless `d_g[1+3(−1/3)^3]=(8/9)d_g`, so one must not say that every background R anomaly vanishes. In pure N=1 SYM the mixed R–gauge-squared trace instead remains `tr_ad(t_A t_B)`, a nonzero tensor. Its vanishing admissible deformation space is therefore conditional on that specified complex; it does not automatically construct an anomaly-free local R-current identity. Power-counting weight with permitted logarithms is distinct from exact scale invariance.

## Why the other rigid ghosts can be restricted

The constant rigid ghosts are external coefficients, not dynamical Faddeev–Popov fields. A Feynman graph cannot contract away a discarded rigid-ghost factor. Before restriction the generalized QME includes the coefficient algebra's Chevalley–Eilenberg differential; after restriction to a single nilpotent generator this differential vanishes. This proves restriction of an already symmetry-restored full theory.

It does **not** prove that every restricted quantization extends to a full one, nor that the same arbitrary finite counterterm choice obeys the additional supersymmetries. It also does not erase the higher `D_k` in Appendix B or replace the operator-mixing comparison theorem.

## Composite insertions

A source for an operator of dimension `Delta` has dimension `4-Delta`. At source order `k`, the accompanying local polynomial has dimension at most `4+k(Delta-4)`. Thus a fixed dimension and a fixed source order give a finite problem. Arbitrarily many operators of unbounded dimension do not have a single finite mixing matrix. One must allow the sources and BRST-exact operators required by the Ward identities. Existence of the bulk theory does not assert that every classical BPS composite has a closed quantum lift.

## Bibliography additions

```tex
\bibitem{BBS2006} L.~Baulieu, G.~Bossard, and S.~P.~Sorella,
\emph{Finiteness properties of the $N=4$ super-Yang--Mills theory in supersymmetric gauge},
Nucl.\ Phys.\ B \textbf{753} (2006), 252--272,
arXiv:hep-th/0605164 (v2).

\bibitem{BB2006} L.~Baulieu and G.~Bossard,
\emph{Supersymmetric renormalization prescription in $N=4$ super-Yang--Mills theory},
Phys.\ Lett.\ B \textbf{643} (2006), 294--302,
arXiv:hep-th/0609189 (v2).

\bibitem{IW2003} K.~Intriligator and B.~Wecht,
\emph{The exact superconformal R-symmetry maximizes $a$},
Nucl.\ Phys.\ B \textbf{667} (2003), 183--200,
arXiv:hep-th/0304128 (v3).
```
