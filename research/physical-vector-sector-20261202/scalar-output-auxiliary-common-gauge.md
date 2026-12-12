# Common-standard-gauge finite matching of the mixed auxiliary source

Here both regulators use \(\Psi_{1,d}\) or its four-dimensional specialization, as in [the common-gauge construction](bmhv-standard-gauge-antifield-bubble.md). Use the same tree coordinates and literal \(d\)-dimensional Majorana continuation for the classical output \(F_O=s_0 O\) of \(O=\frac12\Lambda^TC_d\Lambda\). Put \(B=\bar\gamma_\mu,\ P=\not p,\ Q=\not q,\ R=\not r,\ r=p+q,\ c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\). The pure-SYM graph at issue is the \(g^2\xi V_\mu^b(p)\Lambda^d(q)\) output of the marked \(\bar\xi\gamma_5\Lambda D\) term. Keep \(\bar\xi\gamma_5=\chi\bar\xi\); the commuting standard-gauge ghost has \(\chi=+1\). The following general \(\sigma\) factor only describes the mixed endpoint with the free rigid-ghost-zero covariance of the ordinary source map.

In BMHV at this gauge, the bosonic shear is in full \(d\) dimensions, hence \(D(\ell)V_n(-\ell)=-\sigma\ell_n/\ell^2\). Both mixed diagrams are present, with the same contracted Clifford numerators as in [the separate finite-scale heat computation](scalar-output-remaining-ordinary.md#2-auxiliary-mixed-endpoint-graphs-in-finite-scale-costello). For the matter-free graph in this output degree no other BRST auxiliary attachment has admissible exterior slots. Strip \(-\sigma\chi\) from the source, and \(g^2c_{bd}\bar\xi(\cdot)\Lambda^d\) from both diagrams. The first diagram has the three-vector vertex; the other has two gaugino–gluon vertices. Their reduced odd numerators at zero external momenta are \(B\not\ell-\ell_\mu I\) and \(2\ell_\mu I-B\not\ell\), respectively. The shifted edges are \((r,p)\) and \((r,q)\). Their exact angular first-jet polynomials in \(d\) follow from the ordered Clifford contractions in the linked note:
\[
\begin{aligned}
 U_{D,V}(d)&=(-1+2/d)p_\mu I-BP/d
       +(2-4/d)r_\mu I+(-1+3/d)BR,\\
 U_{D,F}(d)&=(-2+4/d)r_\mu I+(1-2/d)BR+(-1+2/d)BQ.
\end{aligned}
\]
Thus \(U_D(d)=(-1+2/d)p_\mu I+(-1+3/d)BQ\), using \(R=P+Q\). In particular \(U_D(4)=-p_\mu I/2-BQ/4\), with \(2\partial_d U_D(4)=-p_\mu I/4-3BQ/8\). In four dimensions the evanescent residue of the dimensionally continued graphs therefore supplies a nontrivial finite term.

At \(L=\infty\), the undifferentiated heat profile of each original three-line graph gives the radial shift \(-\gamma_E-1-\log3\) times its \(U(4)\) relative to uniform four-dimensional \(\overline{\rm MS}\). The proof uses the common IR mask and high-momentum Taylor subtraction of [the curvature triangle](scalar-output-curvature-triangle.md#finite-difference), with the same nonexceptional external momenta. In addition the derivative of each shifted edge contributes \(2\varepsilon\ell\cdot p_i\) times \(e^{-3\varepsilon\ell^2}\). Combining with the odd numerators above gives \([B(P+R)-(p+r)_\mu I]/6\) from the three-vector diagram and \([2(r+q)_\mu I-B(R+Q)]/6\) from the other. Their sum is \((BP-BQ+3q_\mu I)/6\). This term is missed by replacing the original line profiles after doing a numerator cancellation. It is an infinite-\(L\) matching term, not an additional finite-\(L\) graph.

Thus the finite heat-minus-BMHV auxiliary marked-source entry in the common gauge, in units \((4\pi)^{-2}\) and with \(g^2c_{bd}\bar\xi(\cdot)\Lambda^d\) understood, is
\[
 -\sigma\chi\left[
 -(\gamma_E+1+\log3)U_D(4)
 -\frac14 p_\mu I-\frac38 BQ
 +\frac16\big(BP-BQ+3q_\mu I\big)
 \right].
\]
This can be added to the [curvature-only ordinary output difference](scalar-output-remaining-ordinary.md#3-combined-curvature-output-at-fixed-tree-fields) at fixed tree fields and \(L=\infty\). In the common gauge this exhausts the ordinary amputated source entry on the two physical exterior fields at this degree. Treat it as a source-map entry, not a regulator-independent value of the Ward operator. The complete BV operator comparison still requires the finite field/dual-antifield and restoring-action normalizations, the direct canonically transported Ward action, and the operator map on other exterior fields.
