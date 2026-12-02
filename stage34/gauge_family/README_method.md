## Method (how the covariant family is computed)

**Family.** Exactly the article's family (ch05 `eq:Psi-t-def`, `prop:gauge`; identical in the author's live
`sec3_action_gauges.tex`):
`Psi_sigma = -c'_A (d.V^A + i sigma D^A + (1/2)(1 - sigma^2) kappa^{AB} B'_B)`, sigma in [0,1],
`Q^GF_cov(0) = Q_LF`, `Q^GF_cov(1) = Q_std`; the standard gauge is the engines' G0 (checked: G_sigma at sigma=1 equals
stage24 G0 entry by entry) and it is the start of the t-path to the split gauge.

**Coordinates.** The engines work in coordinates shifted by Psi_1 (antifields `phi^dd -> phi^dd + d Psi_1/d phi`).
This is a sigma-independent canonical transformation, the letters `c, phibar, psihat_+, fhat` contain no shifted
antifield, so they are the same functions in both coordinate systems. In these coordinates (`sigma_free.py`, all exact):
* the untwisted free differential M_0 and all vertices of S_int(xi_0) are sigma-independent;
* `G_sigma := T^-1 (q^2 K_0(sigma)^-1) T` (T = antifield shift from Psi_sigma- to Psi_1-coordinates) obeys
  `[M_0, G_sigma] = q^2`, `G_sigma^2 = 0`, BV self-adjointness, `G_1 = G0`;
* `d_susy` (matrix `Delta = M - M_0`) is a two-point vertex of the interaction (article ch05 Feynman rules of the
  family), because `[Delta, G_sigma] = (sigma - 1) X != 0`; chains `G Delta G Delta G = 0`, so a line carries at most
  one insertion; matter lines never carry one (`G Delta G = 0` on the chiral block).
* The only sigma-dependent lines that touch a vertex or a letter are (Figure in `gauge_family.tex`):
  (a) `<V_mu D>_sigma = sigma <V_mu D>_1`; (b) a new line `<c D^dd> = i(1 - sigma) D_{eps,L}`;
  (c) the insertion line `c -> [d_susy vertex D^dd (d_- lbar)] -> lambda_+`, `G Delta G = -i(sigma-1) q^2` on (c, lambda_+^dd),
  with two proper times. All other entries of `G_sigma - G0` pair with `c'^dd` or `B'^dd`, which occur in no vertex
  and no letter.

**Graphs.** `graphs(sigma) = graphs(1) + delta(sigma)`; graphs(1) are the stage31 standard-gauge runs
(`stage31/oneloop/out/op_*.json, s0ct_*.json, step0_bubbles_matter.json`, or `out/base/` for the gaugino pairs, made
with the unchanged stage31 scripts); `delta` = all graphs with at least one `dG = G_sigma - G0` line (class D) plus all
graphs with d_susy insertions (class I, lines G_sigma, the cut on any sub-line). Same modes, colours (gl(2) double
line, traced operator, outputs E01 at p1 = b, E10 at p2 = c), weights and sign rules as stage31 (validated:
`sigma_engine.check_chain_vs_triangle`, `check_dsusy_vertex`; `op_sigma.py --fullcheck`: triangle(G_sigma) -
triangle(G0) = sum of the dG combinations, exact). sigma is a symbol (engine ring slot 15), so every result is an exact
polynomial in sigma.

**Cohomology with local primitives (`holo_exact.py`).** The stage31 test `Pi Pi O = 0` is sufficient but not necessary
for M-exactness: `Pi Pi O = iota*(t)` with t a D_H-closed functional on the holomorphic complex, and t may be
D_H-exact with a polynomial primitive. D_H = z_1 A_1 + z_2 A_2 is linear in the antiholomorphic momenta on two free
exterior modules; the Koszul homotopy `h = sum B^v_i d/dz_i(v)` gives `t = P_0 t + D_H(r(L) h t)`, with P_0 t the
cohomology class. Every use returns the exact identity `O = M F + iota*(class)` with F local.

**Evaluation.** On every relevant entry `G_sigma = G0 + (sigma - 1) E` with E sigma-free (lines (a), (b)), so each
graph is expanded in the lines that carry E: the chains are evaluated without the symbol sigma and multiplied by
`(sigma - 1)^k` (k = number of E-lines); the term with no E-line is the stage31 graph (class D) or cancels in the
sum over cut placements (class I; `--checkzero` verifies this on the Konishi pair). The bulk run used the direct
G_sigma chains; the operator and (s_0 O)^CT runs use the expansion (identical results on the Konishi pair; memoization
checked separately on tr(c phibar)). Open chains are memoized per colour configuration.
