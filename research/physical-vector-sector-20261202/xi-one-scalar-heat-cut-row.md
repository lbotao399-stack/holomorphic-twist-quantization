# Same scalar source: complete class-(a) finite-scale Costello cut row

Use the same \(O=\tfrac12\Lambda^T C\Lambda\), one external \(V_\mu^b(p)\), one external \(\Lambda^d(q)\), and one power of the physical supersymmetry ghost as in [the BMHV row](xi-one-complete-dr-row.md). Here take the manuscript's **chosen chiral rigid generator**, embedded in the full four-component fields; do not project the vector polarization or gaugino momentum. Use the canonical, unsplit standard BV gauge \(Q^{\rm GF}_{\rm std}=Q^{\rm GF}_{\rm cov}(1)\) from current Chapter 3's action and gauge conventions (`QGF-cov-explicit` and the standard-propagator table in `sec3_action_gauges.tex`). Its free ordinary propagators and \(K_L\) are those with \(H=-\partial^2\). The equations below use the ordinary finite-scale Stage 29 dressed \(K_L\) cut and the order of limits UV propagator cutoff \(\epsilon\downarrow0\) at fixed \(L>0\), then local jet (or \(L\downarrow0\) after extracting the coefficient).

In this gauge the quadratic supersymmetry terms are **already in the free differential** \(Q(t)=Q_{\rm BV}+t\,\delta_\xi\). Its \(t\)-linear part commutes with \(Q^{\rm GF}_{\rm std}\); neither \(P(0,L)\) nor \(K_L\) varies with \(t\). The gauge fermion's choice is chiral-compatible, \(-\int c'(\partial V+iD)\), not an independent \(\xi\)-dependent interaction. Graphs with those free quadratic terms cannot be added again as ordinary two-valent vertices. A different bookkeeping split or an arbitrary four-component rigid parameter requires its own regulator/flow check.

## Closed class-(a) graph census in this gauge

At the stated external degrees, two ordinary cubic vertices dress the two marked source legs, with one \(\xi\)-linear original BV interaction and one ordinary \(\xi^0\) interaction. A formal nilpotent-base alternative could organize the quadratic \(\xi\) piece as an interaction, but it would require its own identified scale-flow and source transport instead of mixing the two organizations. The one marked \(\tfrac12\Lambda^T C\Lambda\) operator has two fermionic endpoints. The two nonvanishing attachments are:

1. The ordinary \(V\Lambda\Lambda\) interaction supplies external \(\Lambda\), and the nonlinear \(\Lambda^\ddagger\xi[V,V]\) term supplies external \(V\). The interiors are the fermion, vector, and canonical \(\Lambda\)–\(\Lambda^\ddagger\) cut. See [nonlinear antifield cut](xi-one-scalar-nonlinear-cut.md).
2. The ordinary \(\Lambda^\ddagger[c,\Lambda]\) interaction supplies external \(\Lambda\), and the cubic \(D^\ddagger\xi[V,\Lambda]\) term supplies external \(V\). The internal ghost–antifield covariance is nonzero: \(\langle c D^\ddagger\rangle=-i\,\mathcal D_{0,L}\) in the pinned unshifted gauge. The other internal line is an ordinary gaugino, and the cut is canonical \(\Lambda\)–\(\Lambda^\ddagger\). See [ghost–auxiliary cut](xi-one-scalar-ghost-cut.md).

If the cut were between the two ordinary interactions, both would need ordinary gaugino propagator endpoints toward \(O\); the remaining canonical pairings are incompatible in this field slice. No single quartic of the requisite \(\xi^1\) and endpoint content exists here. A diagram with a bridge from \(O\) to the bulk is not a class-(a) diagram. In the Stage 29 formula such graphs are reorganized by the renormalized QME, not added to the marked cut census.

## Exact finite local sum

Set \(J_b=1/6\), \(J_a=\frac12\log(4/3)+1/12\), \(P=\not p\), \(Q=\not q\), \(B=\bar\gamma_\mu\). In units of \(g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\), with exterior \(\bar\xi,\Lambda^d\) suppressed, the nonlinear antifield attachment is \(-B(J_bP+J_aQ)-2(J_bp_\mu+J_aq_\mu)I\). The ghost–auxiliary attachment is \(-B(J_aP+J_bQ)\). Therefore the **sum of the finite-scale class-(a) local jets** is
\[
  -\frac{g^2\operatorname{tr}_{\rm ad}(T^bT^d)}{(4\pi)^2}
     \bar\xi\!\left[(J_a+J_b)\bar\gamma_\mu(\not p+\not q)
                    +2(J_b p_\mu+J_a q_\mu)I\right]\!\Lambda^d.
\]
Both graphs have exact finite-\(L\) parameter integrals and no small-\(L\) power or logarithmic term in this row. The alternate \(\check K=K_\epsilon-K_0\) direct source identity uses different graph representatives; a local value of that kernel is not another graph to add to the finite-\(L\) sum.

This is \(-\Delta_{\widetilde K_L}O\) in the Stage 29 class-(a) language, **not** the full heat-kernel \(s_1 O\). At finite \(L\) the exact decomposition also contains the pulled-back one-loop bulk action bracket \(\{S_1^{(0)},O\}\) and the source conjugation \([s,\zeta_L]O\). The present [ordinary scalar input map](scalar-source-input-matching.md) fixes one piece of that latter source comparison, not the separate map on \(s_0O\). Only after these remaining local terms and field/gauge coordinates are matched can this row be compared to the BMHV result. There is no asserted failure of equality of the renormalized Ward operators.

[Independent sign replay and the full finite conversion to the direct UV cut at arbitrary source momentum](scalar-cut-prescription-conversion.md).
