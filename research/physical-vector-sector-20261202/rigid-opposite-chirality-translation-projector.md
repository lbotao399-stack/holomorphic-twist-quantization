# Opposite-chirality transverse translation Ward projector

Use pure semisimple SYM in the common standard gauge, retaining \(D,B'\). The rigid parameters \(\xi_+,\xi_-\) are independently labeled commuting spinors of opposite physical chirality, not integrated quantum variables. This note gives a null result for a **bare BMHV insertion** and an independent projected test of the finite mixed-rigid algebra. It does not use the one-chiral heat gauge to assert a two-chiral heat identity.

## 1. No positive bare BMHV insertion in \(V^\ddagger,V\) at two rigid ghosts

Use the [displayed pure BMHV master defect](../../article_current/sec2_primer.tex). Its one-rigid-ghost term is cubic \(\Lambda^3\). Its two-rigid-ghost terms are \(\Lambda^\ddagger\nabla\Lambda\) and \(D^\ddagger\Lambda\Lambda\), with their displayed spin tensors. In this enumeration expand all rigid coefficients explicitly around the zero-rigid-ghost ordinary covariance.

* In a primitive one-loop \(V^\ddagger,V\) graph, the one-ghost \(\Lambda^3\) insertion would need another ordinary one-ghost vertex or quadratic insertion. It has no slot for either exterior field, however. Its three slots would all have to be internal, impossible in a bridgeless one-loop cycle. This remains true even if a gauge-dependent quadratic rigid vertex is treated as an insertion.
* For the two-ghost \(D^\ddagger\Lambda\Lambda\) insertion the same slot argument applies. Replacing \(D^\ddagger\) by its shifted antighost term in the common gauge does not create a vector or vector-antifield slot.
* In \(\Lambda^\ddagger\nabla\Lambda\) the covariant part can carry an exterior \(V\), but then \(\Lambda^\ddagger\) must be internally contracted. The ordinary zero-rigid-ghost gauge covariance has no gaugino-antifield endpoint. The derivative bilinear has the same obstruction. The gauge fermion does not shift \(\Lambda^\ddagger\).

Thus the positive bare primitive **BMHV** insertion in the stated exterior row is zero before doing an integral. This excludes neither reducible graphs nor effects of independently chosen finite counterterms. At this rigid order it is important to use the full defect, not solely its one-ghost field-only projection.

## 2. The diagonal transverse test of the mixed algebra

Let a physical vector wave have momentum \(p\), unit polarization \(e\), \(p\cdot e=0\), and write \(P=\bar\gamma\cdot p,\ E=\bar\gamma\cdot e\). Project the output vector on the same \(e\). Choose the mixed-ghost vector bilinear \(\bar\xi_+P\xi_-\ne0\). The compensating gauge term in the algebra is longitudinal and is killed by the output polarization. Local two-antifield terms containing \(V^\ddagger\) and \(D^\ddagger\) or \(B'^\ddagger\) multiply the auxiliary or multiplier equation. Those equations have zero projection at \(D=B'=0,\ p\cdot e=0\) in the tree coordinates. Local terms with \(V^\ddagger V^\ddagger\) and two rigid ghosts are beyond dimension four; their coefficient cannot enter this renormalizable projection. Projecting these exterior slots is not equivalent to eliminating the auxiliary field elsewhere.

In the conventions \(s_\xi V_\mu=-i\bar\xi\bar\gamma_\mu\Lambda\), \(s_\xi\Lambda|_{\rm lin.curv.}=-S^{\alpha\beta}\xi F_{\alpha\beta}\), \(S^{\alpha\beta}=-i[\bar\gamma^\alpha,\bar\gamma^\beta]/4\), the latter coefficient on incoming momentum \(p\) is \(-[P,E]\xi/2\). Thus the two ordered compositions on the repeated polarization have spin factor
\[
 \tfrac i2\bar\xi_+ E[P,E]\xi_-=-i\bar\xi_+P\xi_-,
 \qquad
 \tfrac i2\bar\xi_- E[P,E]\xi_+=-i\bar\xi_-P\xi_+.
\]
Indeed \(EPE=-P\), \(E^2=1\); no rank-three Clifford piece survives. The two numbers are equal by symmetry of \(C\bar\gamma^\mu\) and the commuting ghosts. This fixes the relative sign and weight of the two compositions. No relation between the *one-loop* chiral coefficients is assumed here.

Let \(x_\pm\) and \(y_\pm\) be the first-order relative shifts of the \(s_{\xi_\pm}V\) and physical linear-curvature \(s_{\xi_\pm}\Lambda\) coefficients, respectively, in the same coordinates. Let \(z\) be the relative shift of the full translation term in this comparison, including both the \(a^\mu\partial_\mu V\) coefficient and the variation of the odd translation ghost \(a^\mu\) into the rigid bilinear. The transverse mixed-rigid Ward residual is then
\[
 \frac{x_++y_-+x_-+y_+}{2}-z.
\]
In a fully restored normalization this vanishes. A common first-order rescaling of both rigid spinors contributes twice its relative shift to the left composition. A convention for only one chiral spinor is not a calculation of \(z\) or of the opposite-chirality map.

The [one-chiral canonical calculation](rigid-quadratic-canonical-normalization.md) was performed where its rigid action commutes with the chosen gauge-fixing differential. For the present mixed comparison, the other chirality, its change in the heat-gauge commutator, and the translation normalization must be treated independently. In particular the bare BMHV insertion zero provides no value for a two-ghost Costello cutoff defect. Gaugino and auxiliary algebra projections remain open.
