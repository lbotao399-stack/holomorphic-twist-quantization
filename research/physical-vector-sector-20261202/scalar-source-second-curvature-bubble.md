# The second nonlinear curvature bubble cancels the scalar-source scale residual

Work in the same untwisted pure-SYM channel, \(O=\frac12\Lambda^TC\Lambda\) and the chosen chiral ghost in standard gauge, with unrestricted off-shell \(V_\mu^b(p)\Lambda^d(q)\) and \(r=p+q\). Let \(B=\bar\gamma_\mu,\ P=\not p,\ Q=\not q,\ G=g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\). The [old scale diagnostic](scalar-source-antifield-eom-scale-check.md) left \(-q_\mu I-BQ/2\) in \(G\) units. It is canceled by an **ordinary outgoing marked graph** that the earlier five-graph ordinary output census omitted. No source term was fitted to that residual.

## 1. Two different bubbles for the nonlinear curvature source

Write the cubic part of \(s_0O\) as
\[
 g (T^c)^{ae}\bar\xi S^{MN}\Lambda^a V_M^c V_N^e,\qquad
 S^{MN}=-i[\gamma^M,\gamma^N]/4 .
\]
Both assignments below have one ordinary cubic vertex and two parallel ordinary edges.

* Exterior \(\Lambda\) on the marked source, exterior \(V\) on \(V^3\): the two edges are vectors with combined momentum \(p\). This is the known ordinary A0 counterpart \(-3[B,P]I^R(L,p)/4\) after stripping \(g^2\operatorname{tr}(T^bT^d)\).
* **Exterior \(V\) on the marked source, exterior \(\Lambda\) on \(V\Lambda\Lambda\):** the two edges are one vector and one gaugino with combined momentum \(q\), not \(p\) or \(r\). This is topologically the ordinary full-curvature counterpart of the [already known evanescent mixed-index graph](xi-one-evanescent.md), not another insertion of its evanescent coefficient.

For the second assignment either vector slot at the marked vertex carries \(V_\mu^b(p)\). Simultaneous spin and color antisymmetry give equal contributions, hence \(2g(T^b)^{ae}\bar\xi S^{\mu n}\Lambda^a V_n^e V_\mu^b\). The ordinary vertex with one external gaugino is the full linearization of its Majorana quadratic; the two odd placements cancel its \(1/2\). With the gaugino momentum \(k\) entering the source, use the ordered ordinary Wick segment \(-P_F Cg\gamma_n T^e=+ig\not k\gamma_n T^e\) times its scalar propagator. The two parallel lines are distinguishable. The color sum is
\[
 \sum_{a,e}(T^b)^{ae}(T^e)^{ad}=\operatorname{tr}_{\rm ad}(T^bT^d).
\]
There is no closed fermion-loop sign. The spin chain in \(d\) full Clifford dimensions is
\[
 2i\sum_n S^{\mu n}\not k\gamma_n
   =\frac12\left(B\sum_n\gamma_n\not k\gamma_n-\sum_n\gamma_n B\not k\gamma_n\right)
   =(3-d)B\not k-2k_\mu I .
\]
The last step uses \(\sum_n\gamma_n\not k\gamma_n=(2-d)\not k\) and \(\sum_n\gamma_n B\not k\gamma_n=(d-4)B\not k+4k_\mu I\). The ordinary scalar profiles are equal and invariant under \(k\mapsto q-k\), so \(\not k,k_\mu\) average to \(Q/2,q_\mu/2\) in either regulator. Define
\[
 U_b(d)=\tfrac{3-d}{2}BQ-q_\mu I,\qquad X=q_\mu I+\tfrac12 BQ,\qquad U_b(4)=-X.
\]
Thus the whole finite-scale heat graph, with the usual \(I^R\) including \((4\pi)^{-2}\), is
\[
 g^2\operatorname{tr}_{\rm ad}(T^bT^d)\bar\xi\,U_b(4)\,\Lambda^d\,I^R(L,q).
\]
Its first jet is \(-G\,\bar\xi X\Lambda^d\,\mathcal L_2\), \(\mathcal L_2=\log(L\mu^2)-\log4\). The \(p\) dependence disappears from the loop only because the exterior vector is a spectator at the source. The [exact two-edge scalar formula](scalar-source-shell-benchmark.md) checks the upper derivative at arbitrary nonzero \(q\).

The ordinary physical two-exterior-field census now has four triangles (two curvature and two auxiliary) and **two** bubbles. At the cubic curvature source the two stated assignments exhaust the bridgeless two-edge slots that can connect to one ordinary cubic vertex. An internal \(\Lambda\) cannot reach a pure three-vector vertex; a ghost vertex cannot consume both required ordinary source endpoints and leave a physical exterior slot. A marked self-contraction of the curvature tensor kills the symmetric covariance. For the bilinear part of the source the usual triangles and the absence of a suitable gaugino quartic are unchanged.

## 2. Off-shell first-jet scale cancellation and conversion to the direct cut

The A0 action graph and its \(I^R(L,p)\) outgoing counterpart still cancel. Let \(\mathcal L_3=\log(L\mu^2)-\log8\) and \(R=P+Q\). The earlier ordinary terms after that cancellation were, in units \(G\) with the exterior spinors stripped,
\[
 \tfrac12 BP\mathcal L_2-\left(q_\mu I+\tfrac12 BR\right)\mathcal L_3.
\]
The new marked graph enters with a **minus**, as part of \(-\zeta_L(s_0O)\). Adding \(+X\mathcal L_2\) gives
\[
 \left(q_\mu I+\tfrac12 BR\right)(\mathcal L_2-\mathcal L_3)
 = \frac{\log2}{2}(BR+2q_\mu I).
\]
This locks both independent \(q\)-dependent coefficients, not just the transverse or integrated-source projection. The local first-jet scale derivative is exactly zero after including the new primitive. The ordinary remainder is also precisely the **negative** of the previously computed [finite-scale minus direct-UV raw cut](scalar-cut-prescription-conversion.md). Therefore the sum of the canonical finite-scale A+B cut, ordinary bulk graphs and the ordinary input/output commutator equals the direct-UV A+B cut at this local first jet:
\[
 -\frac{p_\mu}{3}I
   +\left(\log(3/2)-\frac16\right)q_\mu I
   +\left(\frac{\log(3/2)}2-\frac14\right)BR .
\]
This is a graph-level equality in the stated pure-SYM coefficient, with the same singular subtraction convention and **before independent finite local action/source choices**. It is not equality of the full finite-momentum functions, a derivation on other insertions, or a completed BMHV-to-Costello Ward-operator match.

## 3. Addendum to the ordinary infinite-scale BMHV matching

Use \(d=4-2\epsilon\) and \(q^2>0\) before taking \(L=\infty\). Since \(U_b(4-2\epsilon)=U_b(4)+\epsilon BQ\), the uniform four-dimensional \(\overline{\mathrm{MS}}\) full-dimensional output graph has an extra \(+BQ\) from the dimensional numerator multiplying the pole. The heat-minus-full-BMHV ordinary output difference of this graph is
\[
 -K\,U_b(4)-BQ,\qquad K=\gamma_E+1+\log2,
\]
in \(G\) units. Add this to the older **five-graph** ordinary output difference at fixed tree fields. In going from the full-dimensional to the barred BMHV output representative, this graph's contribution to \(A_{\rm DR}(F_{\rm full,d})-A_{\rm DR}(P_d)\) is \(+BQ\), which cancels its displayed \(-BQ\). This \(+BQ\) is **already included** in the [direct evanescent subtotal](scalar-output-evanescent-basis-conversion.md) and should not be added a second time. In the commutator the ordinary outgoing normalization continues to enter with the minus sign. No change is implied for the independent BMHV bulk Fierz graph or a finite restoring action.
