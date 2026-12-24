# Evanescent output-basis conversion for the scalar Ward comparison

> **Update:** The direct evanescent subtotal below already contains the mixed-index counterpart of the [second nonlinear-curvature bubble](scalar-source-second-curvature-bubble.md). The ordinary full-output matching must include that bubble, without adding its evanescent subtotal again.

There are two distinct dimensionally continued versions of the **same four-dimensional** classical output \(s_0O\) for \(O=\Lambda^TC\Lambda/2\).

* \(F_{\rm full,d}\) uses the full vector curvature and the full Majorana chain. This is the literal output insertion used in [the ordinary curvature matching](scalar-output-remaining-ordinary.md).
* \(P_d\) keeps barred curvature indices in the continuation of this output, and keeps the same auxiliary term. This is the prescribed output continuation in [the BMHV Ward row](xi-one-complete-dr-row.md).

The classical identity at order \(\xi\) is \(F_{\rm full,d}-P_d=E_O=\{S_d,O_d\}_d-P_d\). It holds before integration, with the same classical output after \(d\to4\). It does not permit replacing one **renormalized** marked insertion by the other. Their difference in the ordinary amputated \(V_\mu(p)\Lambda(q)\) entry is the three selected direct \(E_O\) graph contributions with their evanescent numerators. The finite coefficient (with two physical exterior fields and fixed tree coordinates) is
\[
 A_{\mathrm{DR}}(F_{\rm full,d})-A_{\mathrm{DR}}(P_d)
 =\frac{g^2c_{bd}}{(4\pi)^2}
    \bar\xi\left[-\frac54[B,P]-\frac12 BQ\right]\Lambda^d ,
\]
with \(B=\bar\gamma_\mu,\ P=\not p,\ Q=\not q,\ c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\). Here \(A\) denotes the ordinary one-loop amputated source functional, with uniform pole subtraction and no extra finite redefinition. The formula is the direct subtotal only: the bulk Fierz insertion is **not** a difference of ordinary source representatives. The [bare gauge audit](scalar-ward-evanescents-common-gauge.md) shows that this subtotal stays unchanged in the full-\(d\) standard gauge. The mixed auxiliary marked graphs are identical for the two continuations, since the \(D\) term cancels already in \(E_O\).

Consequently, to compare the ordinary heat output with the barred-BMHV output stipulated in the direct Ward convention, use
\[
 (A_{\rm heat}-A_{\rm DR}[P_d])
  =(A_{\rm heat}-A_{\rm DR}[F_{\rm full,d}])
    +(A_{\rm DR}[F_{\rm full,d}]-A_{\rm DR}[P_d]).
\]
The first term on the right has already been computed at \(L=\infty\) in a common gauge; the last finite tensor above must be added to it with the displayed plus sign. Its sign is reversed when this output-source correction enters \(-Z_1(s_0O)\) in the operator commutator. If one instead reorganizes the BMHV Ward splitting around \(F_{\rm full,d}\) itself, the explicit classical evanescent remainder \(\{S_d,O_d\}-F_{\rm full,d}\) is zero on this component, and the corresponding finite effect lives in the marked-output normalization. Do not count the same primitive graph twice while switching conventions. This conversion leaves untouched the independent bulk-defect contribution and does not finish the Ward comparison.
