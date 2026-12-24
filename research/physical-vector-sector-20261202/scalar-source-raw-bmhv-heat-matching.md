# Scalar source: finite ordinary matching closes the raw BMHV/heat difference

Use the pure-SYM \(\xi g^2 V_\mu^b(p)\Lambda^d(q)\) coefficient of \(O=\Lambda^TC\Lambda/2\), fixed classical BV coordinates, and the common standard gauge for ordinary graph matching. Keep all physical momenta off shell. In this note all polynomials multiply \(G\bar\xi\) on the left and \(\Lambda^d\) on the right, where \(G=g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\). Set \(B=\bar\gamma_\mu,\ P=\not p,\ Q=\not q,\ R=P+Q\), \(Y=q_\mu I+BR/2\), \(K=\gamma_E+1+\log2\), and \(H=\gamma_E+1+\log3\).

The ordinary entries below are finite heat-minus-BMHV graph differences at \(L=\infty\) with the same declared subtractions; the limit is taken at nonexceptional momentum. We compare their **local difference polynomial** with the residual-cut calculations, not an \(L=\infty\) massless Taylor integral and not a finite-\(L\) effective action.

## Four independently fixed ordinary terms

1. **Bulk Hamiltonian bracket.** The corrected ordinary A0 and B0 graphs have bare relative tensors \(-3[B,P]/4\) and \(BP/2\) multiplying the same scalar bubble. Their finite difference is \(-K(-3[B,P]/4+BP/2)\), by the [ordered bulk derivation](rigid-transverse-ward-b0-correction.md). This is the ordinary bulk graph comparison, without independent finite restoring terms.
2. **Physical input.** The [matched ordinary input](scalar-source-input-matching.md) in fixed classical fields is \(\mathfrak c(2-4H)O\), \(\mathfrak c=g^2 C_A/(4\pi)^2\). Applying \(s_0\) and using \(s_0O|_{\xi V\Lambda}=-[B,P]/2\) and \(\mathfrak c\delta_{bd}=-G\) gives \((1-2H)[B,P]\).
3. **Antifield input.** The [ordinary marked antifield input](scalar-source-finite-scale-ordinary.md#2-a-separate-incoming-antifield-entry) and its [free BV variation](scalar-source-antifield-eom-scale-check.md#the-incoming-antifield-term-does-feed-the-off-shell-physical-row) give \(-H BQ\). This entry is not part of the external field normalization and is not on-shell zero in this calculation.
4. **Outgoing source.** First match full-dimensional curvature. Add the [curvature](scalar-output-remaining-ordinary.md#3-combined-curvature-output-at-fixed-tree-fields), [auxiliary](scalar-output-auxiliary-common-gauge.md), and [second bubble](scalar-source-second-curvature-bubble.md#3-addendum-to-the-ordinary-infinite-scale-bmhv-matching) results. For the four triangles, the \(H\) term is \(-H U_3\), \(U_3=(-4p_\mu+q_\mu)I+9 BP/2+3 BQ/2\), and the rational remainders are
\[
 \left(\frac1{12}p_\mu I+\frac5{12}BP+\frac23q_\mu I+\frac{17}{24}BQ\right)
 +\left(\frac14p_\mu I+\frac38BQ-\frac{BP-BQ+3q_\mu I}{6}\right).
\]
The two bubble terms are \(3K[B,P]/4\) and \(K(q_\mu I+BQ/2)-BQ\). Next convert to the barred BMHV representative by adding the [ordinary DR output basis difference](scalar-output-evanescent-basis-conversion.md), \(-5[B,P]/4-BQ/2\). This already includes the mixed-index \(+BQ\) contribution of the second bubble. The total heat-minus-barred-DR ordinary output is consequently
\[
 -H U_3 + \frac34 K[B,P]+K(q_\mu I+BQ/2)
   +\frac{17}{6}p_\mu I-\frac94 BP+\frac16q_\mu I-\frac14 BQ .
\]
It must be **subtracted** in the commutator.

Combining these four entries cancels the \(3K[B,P]/4\) terms. The remaining \(K\) term is \(-K Y\); the \(H\) term is \(H(U_3-2[B,P]-BQ)=H Y\). Including the rational terms, the ordinary bulk-plus-source difference is
\[
 (H-K)Y-\frac{29}{6}p_\mu I+\frac{17}{4}BP-\frac16q_\mu I+\frac14 BQ .
\tag{1}
\]

## Independent residual-cut calculation

From the [finite-scale sewing and direct-UV heat cut](scalar-source-second-curvature-bubble.md#2-off-shell-first-jet-scale-cancellation-and-conversion-to-the-direct-cut), the raw heat polynomial is
\[
 \mathcal S_{\rm heat}=\log(3/2)Y-\frac13p_\mu I-\frac16q_\mu I-\frac14 BR .
\]
The BMHV residual from the [separately integrated direct source and bulk Fierz insertions](xi-one-complete-dr-row.md), with no added \(\xi^1\) local finite contact in this raw comparison, is
\[
 \mathcal S_{\rm DR}=-\frac94[B,P]-\frac12 BQ .
\]
The barred-source evanescent subtotal and the independent bulk Fierz defect are both retained in this second computation. Subtraction and use of \([B,P]=2BP-2p_\mu I\) give **exactly (1)**, coefficient by coefficient in the four-dimensional space spanned by \(p_\mu I,q_\mu I,BP,BQ\).

This closes a raw, off-shell cross-regulator check for one scalar-source jet: the entire difference of the two residual polynomials is reproduced by the independently computed finite bulk graph and ordinary input/output matching terms. It does not assert equality of the untransported polynomials. The separately chosen restoring actions, common canonical field and coupling normalization, and normalized source-pair representatives still have to be implemented as such for a comparison of the full quantum complexes. No general composite-operator \(s_1\), opposite-chirality Ward closure, matter contribution, or \(Q_2\) is inferred.
