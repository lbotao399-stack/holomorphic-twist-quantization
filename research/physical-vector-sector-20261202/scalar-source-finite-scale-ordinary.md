# Finite-scale ordinary scalar-source entries, including an antifield source

> **Update:** The ordinary output sum below omits the [second nonlinear-curvature bubble](scalar-source-second-curvature-bubble.md). Add its ordinary entry at the same finite scale. The incoming antifield graph and the four triangle contributions are unchanged.

Consider the same pure-SYM operator \(O=\frac12\Lambda^TC\Lambda\) as in the [scalar Ward row](xi-one-scalar-heat-cut-row.md), in the canonical standard gauge and at the chosen chiral rigid ghost. Take heat edges \(P(\varepsilon,L)\) **before** numerator cancellation. Define \(p,q\) to be exterior vector and gaugino momenta in the physical-output row, \(r=p+q,\ B=\gamma_\mu,\ P=\not p,\ Q=\not q\), \(G=g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\), and \(\mathfrak c=g^2C_A/(4\pi)^2\). Use fixed fields and minimal cutoff subtraction at scale \(\mu\). Define \(\mathcal L_2=\log(L\mu^2)-\log4\), \(\mathcal L_3=\log(L\mu^2)-\log8\). These are local Taylor coefficients at **fixed finite** \(L\), not Taylor coefficients of the unregulated massless functions at \(p=q=0\).

## 1. Physical outgoing source at finite \(L\)

With \(u=\ell^2\) write \(h(u)=e^{-\varepsilon u}-e^{-Lu}\). The two curvature triangles and the two auxiliary triangles each carry three original line profiles. At first order in the external momenta, the undifferentiated profiles give \(\int_0^\infty h^3\,du/u\). Each Taylor derivative on an original profile instead gives a constant angular tensor times \(\int_0^\infty h^2h'\,du=\frac13[h^3]_0^\infty=0\). The angular tensor is independent of \(u\): the reduced zero-momentum numerator is linear in \(\ell\), and differentiating one profile supplies a further linear factor. This is the same endpoint cancellation as for the [auxiliary graphs](scalar-output-remaining-ordinary.md#2-auxiliary-mixed-endpoint-graphs-in-finite-scale-costello), and applies to **both curvature triangles** as well. In particular it is not appropriate to add the derivative-of-profile finite constant computed at infinite upper time to this jet.

The identities \(\int_0^\infty (e^{-au}-e^{-bu})\,du/u=\log(b/a)\) and the binomial expansion give
\[
 \int_0^\infty h^2\,\frac{du}{u}=\log\frac{(L+\varepsilon)^2}{4L\varepsilon},\qquad
 \int_0^\infty h^3\,\frac{du}{u}=\log\frac{L(L+2\varepsilon)^3}{\varepsilon(2L+\varepsilon)^3}.
\]
Subtracting \(\log(1/(\varepsilon\mu^2))\) gives \(\mathcal L_2,\mathcal L_3\) in the UV limit. The sum of the four angular tensors in \(d=4\) is
\[
 U_3=
 \underbrace{-\tfrac92 p_\mu I+q_\mu I+\tfrac92 BP+\tfrac54 BQ}_{\text{two curvature triangles}}
 +\underbrace{\tfrac12p_\mu I+\tfrac14 BQ}_{\text{two auxiliary triangles at }\sigma=\chi=1}.
\]
Consequently the complete ordinary **physical exterior** \(V\Lambda\) local jet of the classical output insertion is
\[
 A_L(s_0 O)\big|_{\xi V\Lambda}
 =G\,\bar\xi\left[
       \mathcal L_3\big((-4p_\mu+q_\mu) I+\tfrac92 BP+\tfrac32 BQ\big)
       -\tfrac34\mathcal L_2[B,P]\right]\Lambda .
\]
The two-edge term has an exact first-order numerator and is the [nonlinear-curvature output bubble](xi-one-scalar-heat-bulk.md#2-a-separate-ordinary-output-source-graph-and-its-finite-regulator-difference). It cancels the A0 action bubble inside the \(\{S_1^{(0)},O\}-\zeta_L(s_0O)\) combination at the ordinary-graph level, including at finite \(\varepsilon,L\), with the gaugino a spectator. The local input \(O\to\Lambda\Lambda\) graph similarly gives \(4\mathfrak c\,\mathcal L_3 O\): its reduced zero-derivative integrand has three original profiles and spin coefficient 4 from the [scalar input calculation](scalar-source-input-matching.md), independently of how the arbitrary input momentum is divided between its legs before the zeroth jet.

For an explicit endpoint check, setting \(L=\infty\) first changes \(\int h^2h'\,du\) from \(0\) to \(-1/3\). In the same \(G\)-normalization the four resulting angular terms are
\[
 \frac{-7(p+r)_\mu I+B(P+\not r)}6,\quad
 \frac{-2(r+q)_\mu I-B(\not r+Q)}6,\quad
 -\frac{B(P+\not r)-(p+r)_\mu I}{6},\quad
 -\frac{2(r+q)_\mu I-B(\not r+Q)}6 .
\]
Their sum is \(-(16p_\mu+14q_\mu)I/6\). These are solely the original-profile derivatives, not the whole flow-scale difference: the undifferentiated radial terms also differ, and the infinite-scale finite-momentum nonlocal remainder cannot be recovered by Taylor expanding under its massless integral. This distinction is needed when combining the finite-\(L\) cut with any BMHV comparison normalized at nonexceptional momentum.

## 2. A separate incoming antifield entry

The ordinary input transport on \(O\) is **not** exhausted by its \(\Lambda\Lambda\) coefficient. Keep one exterior gaugino antifield \(\theta=\Lambda^\ddagger\) and one exterior vector, at order \(\xi g^2\). There is a 1PI triangle: \(\theta\) comes from \(\Lambda^\ddagger c\Lambda\), \(V\) from the cubic rigid \(D^\ddagger V\Lambda\), and the physical marked \(O\) splits the gaugino path between the two vertices. The canonical cut is absent. There is no quartic of the requisite degree; the alternative exterior \(\theta\) at \(\Lambda^\ddagger\xi[V,V]\) has no gaugino edge to \(O\). A diagram with both \(O\) legs contracted at the insertion produces an odd momentum trace and vanishes, and a single ordinary bridge is not this 1PI entry.

For the sign, use the [ordered ordinary Schur term](rigid-transverse-ward-b0-correction.md#recompute-b0-before-taking-the-bracket-with-the-scalar-source) \(+ig^2\theta_y\Lambda_y(\bar\xi B\Lambda_z)\) with color factor \(\operatorname{tr}_{\rm ad}(T^bT^a)\) after the internal contractions. Coupling \(+\tau O\) to the Euclidean action varies the ordered covariance by \(-P_F(C\tau)P_F\). This is one insertion, not two orientations with a factor \(1/2\), since the two choices at the Majorana quadratic cancel its half. In the ordered \((y,x),(x,z)\) fermion edges with Fourier momenta \(a,b\), the derivative numerator is
\[
 -(-i\not a C^{-1})C(-i\not b C^{-1})=\not a\not b C^{-1}.
\]
At the zeroth jet set \(a=b=\ell\), and \(C^{-1}(\bar\xi B)^T=B\xi\). Thus the local marked **action** coefficient, with the order \(\theta V\) and before free BV variation, is
\[
 +i\frac{g^2\operatorname{tr}_{\rm ad}(T^bT^a)}{(4\pi)^2}\,
    \mathcal L_3\,\theta^a B\xi\, V_\mu^b .
\]
No reduction of the number of scalar profiles is made in the heat integral. The same DR \(d\)-dimensional zeroth-jet numerator reduces by \(\not\ell^2=\ell^2\) with no factor of \(d-4\). In the ordinary infinite-\(L\) heat–BMHV comparison this graph therefore has the scalar finite difference \(-(\gamma_E+1+\log3)\) in place of \(\mathcal L_3\); a common infrared mask on the UV Taylor term suffices because there are no exterior derivatives on this graph at its superficial degree. The marked action coefficient is not the coefficient of the \(s_0\)-commutator: the free BV variation of the exterior antifield can feed a physical gaugino equation-of-motion tensor. This term must be kept for arbitrary \(q\), even though it would vanish in an on-shell test.

This gives ordinary local entries and a concrete missing sector of the source transport. It does not fix their independent finite source-pair counterterms, carry the common Ward differential from finite \(L\) to the BMHV scheme, or solve the complete scalar-source comparison.
