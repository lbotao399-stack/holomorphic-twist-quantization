# Scalar Ward output: remaining ordinary amputated source graphs

> **Update:** The ordinary curvature sum below is missing the [second nonlinear-curvature bubble](scalar-source-second-curvature-bubble.md), with the exterior vector at the source. The triangle coefficients below are unchanged.

Pure \(\mathcal N=1\) SYM, \(O=\tfrac12\Lambda^T C\Lambda\); one-loop \(\xi g^2\) part of the marked ordinary \(F_O=s_0O\) vertex with physical exterior \(V_\mu^b(p)\Lambda^d(q)\). Let \(r=p+q\), \(B=\gamma_\mu\), \(P=\not p\), \(Q=\not q\), \(R=\not r\), and \(c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\), with \(T^b_{ad}=-f_{abd}\). Unless displayed otherwise, coefficients below are matrices between the exterior \(\bar\xi,\Lambda^d\) and have an overall \(g^2c_{bd}\). This completes the ordinary amputated physical output graph list in the selected field row, **not** the antifield/EOM completion or finite canonical gauge/field map.

The tree output for this component comprises \(F_O=\bar\xi S^{MN}\Lambda^a F_{MN}^a+\bar\xi\gamma_5\Lambda^a D^a\). The ordinary derivative-curvature \(V^3,V\Lambda\Lambda\) graph and the nonlinear-curvature \(V^3\) bubble were [previously computed](scalar-output-curvature-triangle.md). For the remaining derivative-curvature triangle the source vector reaches the vertex carrying the exterior gaugino, so the two internal fermion edges have a definite order. In a local amputated bridgeless triangle neither exterior leg is at the bilinear source. When the marked vector is replaced by \(D\), the only new ordinary source endpoint that reaches a vertex in this pure-SYM row is the mixed \(D,V\) covariance. Joining a marked gaugino to a BRST \(c\Lambda\Lambda^\ddagger\) instead leaves a gaugino antifield or an unmatched ghost; it cannot supply the two stated exterior fields. A single ordinary quartic cannot join the gaugino source: the only pure physical quartic contains four vectors. Source self-contractions do not leave this field and ghost degree. This is a count of the 1PI ordinary source graphs, not the full list in the transported BV differential.

## 1. Linear curvature and two ordinary gaugino–gluon vertices

Let \(\ell\) be the vector momentum going into the source, \(A=\not\ell\), \(k=r-\ell\) the gaugino momentum reaching it, and \(j=q-\ell=k-p\) the gaugino momentum between the ordinary vertices. As in the [other curvature triangle](scalar-output-curvature-triangle.md), the derivative source contributes \([A,\gamma_n]/2\). Each step along the open gaugino path has Wick factor \(+i g\not k\gamma_\rho T^e\) (with the momentum of its own edge), from \(-P_F C\gamma_\rho gT^e\). For the two ordered steps the phases give \(i^2=-1\). The color contraction is
\[
 \sum_{a,h}(T^b)^{ah}(T^a)^{hd}
   =\sum_{a,h} f_{ahb}f_{ahd}=-c_{bd}.
\]
Together the signs give \(+c_{bd}\). The two copies of the ordinary vertex are canceled by the expansion \(1/2!\), with which carries the external vector determined; the two slots in each Majorana quadratic give its full skew cross term. The stripped graph is exactly
\[
 \int\frac{d^d\ell}{(2\pi)^d}
 \frac{\frac12\sum_n[A,\gamma_n](R-A)B(Q-A)\gamma_n}
      {\ell^2(r-\ell)^2(q-\ell)^2}.
\]
For heat replace \(d\) by four and give each *original* edge its own \([\varepsilon,L]\) factor.

The odd limiting numerator after division by \(\ell^2\) is
\[
 N_{\rm odd}=-2\ell_\mu I+(3-d)BA.
\]
In fact \([A,\gamma_n]A/2=\ell_n A-\ell^2\gamma_n\), so it reduces to \(AB-\sum_n\gamma_n BA\gamma_n\). The angular first derivative with respect to \(r\) in the numerator is
\(-\frac1{2d}\sum_{i,n}[\gamma_i,\gamma_n]RB\gamma_i\gamma_n\).
On a Clifford grade \(m\), \(\sum_i\gamma_i X_m\gamma_i=(-1)^m(d-2m)X_m\); this follows by splitting \(\gamma_i\) among the \(m\) indices in the blade and its complement. Applying the identity twice and using \(\gamma_i\gamma_n=2\delta_{in}-\gamma_n\gamma_i\) gives the two eigenvalues \(d-1\) and \((d-4)^2/d-1\), on the scalar and grade-two parts of \(RB\). Thus the explicit \(r\) derivative is \((8-16/d)r_\mu I+(d-9+16/d)RB\). The explicit \(q\) derivative follows from
\[
 -\frac{1}{2\ell^2}\sum_n[A,\gamma_n]ABQ\gamma_n
   =\sum_n\gamma_n BQ\gamma_n-ABQA/\ell^2.
\]
Its angular mean is \((1-1/d)((d-4)BQ+4q_\mu I)\). Denominator derivatives multiply \(N_{\rm odd}\) by \(2\ell\cdot(r+q)/\ell^2\). The sum of those two contributions is \(2[-2(r+q)_\mu I+(3-d)B(R+Q)]/d\). Combining yields the dimension-dependent first-jet coefficient
\[
 U_2(d)=(2d-10+12/d)r_\mu I+(-d+7-10/d)BR
       +(4-8/d)q_\mu I+(d-7+10/d)BQ .
\]
At four dimensions \(U_2(4)=r_\mu I+\tfrac12 BR+2q_\mu I-\tfrac12 BQ\); its dimension derivative is \(\tfrac54 r_\mu I-\tfrac38 BR+\tfrac12 q_\mu I+\tfrac38 BQ\).

The heat-minus-BMHV calculation at \(L=\infty\) follows from the common masked UV Taylor subtraction explained for the other triangle. The undifferentiated three-edge heat profile shifts the radial finite constant by \(-(\gamma_E+1+\log3)\) relative to uniform four-dimensional \(\overline{\rm MS}\). The evanescent piece of the DR residue changes the difference by \(2\partial_d U_2(4)\). The first derivative of the heat profile contributes \([-2(r+q)_\mu I-B(R+Q)]/6\), since one differentiates \(e^{-\varepsilon(\ell^2+(r-\ell)^2+(q-\ell)^2)}\) into \(2\varepsilon\,\ell\cdot(r+q)e^{-3\varepsilon\ell^2}\). The exact difference in units \((4\pi)^{-2}\) is therefore
\[
 -(\gamma_E+1+\log3)U_2(4)
  +\frac{13}6r_\mu I-\frac{11}{12}BR+\frac23q_\mu I+\frac7{12}BQ .
\]

## 2. Auxiliary mixed-endpoint graphs in finite-scale Costello

Write \(\bar\xi\gamma_5=\chi\bar\xi\); \(\chi\) is the eigenvalue of the chosen exterior chiral ghost in this row. There is no use of a spinor equation of motion. The ordinary Lorenz-gauge BMHV auxiliary source has no such attachments because its \(D,V\) propagator vanishes. In covariant heat gauge \(\sigma\), \(\langle D(\ell)V_n(-\ell)\rangle=-\sigma\ell_n\mathcal D(\ell)\) replaces the derivative-curvature numerator \([A,\gamma_n]/2\) by \(-\sigma\chi\ell_n\) with the same momentum assignment and scalar weight. This follows directly from the propagator, not elimination of \(D\). Strip \(-\sigma\chi\) for the next two computations.

* At the ordinary \(V^3,V\Lambda\Lambda\) graph the numerator is \(\ell_n(R-A)\gamma_m W_{nm\mu}\) and the shifted edges carry \(r,p\). At zero exterior momenta \(\ell_n W_{nm\mu}=\ell^2\delta_{m\mu}-\ell_m\ell_\mu\), so \(N_{\rm odd}=BA-\ell_\mu I\). The explicit \(p\)-derivative of \(W\) averages to \(-p_\mu I+(2PB-BP)/d\), from \(-A(\ell_m p_\mu-2(\ell\cdot p)\delta_{m\mu}+\ell_\mu p_m)\gamma_m/\ell^2\). The explicit \(r\) derivative gives \((1-1/d)RB\). Adding the average from denominator differentiation \(2[B(P+R)-(p+r)_\mu I]/d\) gives
\[
 U_{D,V}(d)=(-1+2/d)p_\mu I-BP/d+(2-4/d)r_\mu I+(-1+3/d)BR.
\]
* At the two \(V\Lambda\Lambda\) graph the numerator is \((R-A)B(Q-A)A\); the shifted edges carry \(r,q\). At zero the reduced odd numerator is \(AB=2\ell_\mu I-BA\). The explicit \(r\) derivative gives \(-RB\); the explicit \(q\) derivative averages to \(-[(d-4)BQ+4q_\mu I]/d\). Adding \(2[2(r+q)_\mu I-B(R+Q)]/d\) from the denominators gives
\[
 U_{D,F}(d)=(-2+4/d)r_\mu I+(1-2/d)BR+(-1+2/d)BQ.
\]

For either graph put \(u=\ell^2\), \(h(u)=e^{-\varepsilon u}-e^{-Lu}\). At zero momenta the three scalar profiles multiply to \(h^3\). For each differentiated shifted edge the extra radial integral is proportional to \(\int_0^\infty h^2 h'\,du=0\), since \(h(0)=h(\infty)=0\) at fixed finite \(L\). Keeping both endpoints is essential: \(L=\infty\) would instead give \(-1/3\). Therefore the exact local jet at finite regulators is \(U_{D,V}(4)\) or \(U_{D,F}(4)\), times
\[
 \frac{1}{(4\pi)^2}\int_0^\infty\frac{du}{u}h^3
 =\frac{1}{(4\pi)^2}\log\!\frac{L(2\varepsilon+L)^3}
                                     {\varepsilon(\varepsilon+2L)^3}.
\]
Expansion of \(h^3\) and \(\int du\,(e^{-a u}-e^{-b u})/u=\log(b/a)\) give the equality. Removing \(\log(1/(\varepsilon\mu^2))\) and taking \(\varepsilon\to0\) gives \(\log(L\mu^2)-\log8\). At four dimensions the sum of the two tensor coefficients is \(-\frac12p_\mu I-\frac14 BQ\), because \(R=P+Q\). Restoring \(-\sigma\chi\), the selected finite-scale mixed auxiliary output-source entry is
\[
 \frac{g^2c_{bd}\sigma\chi}{(4\pi)^2}
  \big(\log(L\mu^2)-\log8\big)
  \bar\xi\big(\tfrac12p_\mu I+\tfrac14 BQ\big)\Lambda^d.
\]
This polynomial contains both a longitudinal term and a gaugino-EOM spin structure. It is absent at \(\sigma=0\); its presence at \(\sigma=1\) does not by itself prove what the explicit BV gauge transport does to it.

## 3. Combined curvature output at fixed tree fields

Adding the two triangle differences at \(L=\infty\) and the nonlinear-curvature bubble, in units \((4\pi)^{-2}\) and with the common exterior contractions still stripped, gives
\[
\begin{aligned}
 &-(\gamma_E+1+\log3)\big(-\tfrac92p_\mu I+q_\mu I+\tfrac92 BP+\tfrac54 BQ\big)\\
 &\quad+\tfrac34(\gamma_E+1+\log2)[B,P]
    +\tfrac1{12}p_\mu I+\tfrac5{12}BP+\tfrac23q_\mu I+\tfrac{17}{24}BQ .
\end{aligned}
\]
This compares **only curvature and only ordinary amputated output** in the two prescriptions. The finite-\(L\) auxiliary result is not to be added to this infinite-\(L\) expression. A full Ward comparison still needs BRST/antifield completions, external field and gauge transport, the finite normalizations of bulk and both sources, and the direct Ward and heat-cut contributions in a common convention. In particular no equality of \(s_1\) or \(Q_1\) follows from this marked-source calculation alone.

The companion exact Clifford-blade checker evaluates all six angular entries at dimensions \(4\) to \(8\), using independent vectors for \(p,r,q\) before setting \(r=p+q\), and verifies the open-chain color sign in \(SU(2)\). The analytic Clifford identities above give the dimension continuation.
