# Direct sterile-partner BMHV breaking in the \(c\Lambda\Lambda\) row

Compute the **positive** bare gauge master-equation insertion in the source-free one-loop \(c^b(p)\Lambda^a(q)\Lambda^c(-p-q)\) row of massless chiral matter. There is no composite mark and the rigid ghosts are zero. The two gauginos are four-component Majorana fields, the matter fermion and its sterile partner are the \((\Psi,Z)\) pair of [the manuscript](../../article_current/sec3_dr_oneloop.tex), and \(D,B'\) are retained in the common gauge. Use generic physical momenta before extracting UV residues. This is an independent finite gauge-breaking computation, not a use of the earlier ordinary vertex or of a fitted Ward identity.

Use the ordered \(\Lambda^a,\Lambda^c\) skew Hessian of the [ordinary matter calculation](matter-vector-gaugino-cubic-matching.md). Denote the Hermitian representation generators by \(t^b\) (\([t^a,t^b]=if_{abj}t^j\)), and put
\[
 \mathcal T=t^b P_L-(t^b)^T P_R,\quad
 \widetilde{\mathcal T}=C_d^{-1}\mathcal T^T C_d=(t^b)^T P_L-t^b P_R,\quad
 C_o=\operatorname{tr}(t^a t^b t^c),\quad C_r=\operatorname{tr}(t^c t^b t^a).
\]
The transpose defining \(\widetilde{\mathcal T}\) includes the flavor transposition. A physical slash flips chirality, so \(\bar{\not r}\widetilde{\mathcal T}=-\mathcal T\bar{\not r}\). A hatted slash preserves chirality. Below the external ghost is ordered on the left of the Majorana bilinear. One may first replace it with an even gauge test parameter \(\omega^b\); reinstating the odd marker on the left gives the ordinary odd BRST variation with no additional moving-through-a-gaugino sign.

## 1. The signed off-diagonal gauge-breaking vertex

The free sterile-pair skew Hessian has diagonal derivative \(C_d i\bar{\not k}\) and off-diagonal derivative \(C_d i\hat{\not k}\). The barred covariant action and the physical couplings are gauge invariant; \(s_g\Psi=i g\,c^b\mathcal T\Psi\), \(s_g Z=0\). To compute the varying hat block, vary the quadratic form by \(R^T A+A R\), \(R=\operatorname{diag}(ig\,\omega^b\mathcal T,0)\), with the gauge parameter local. Here \(T\) in \(R^T\) denotes the integrated transpose, not a representation generator. If \(r\) and \(s\) are the outgoing row and incoming column fermion momenta (\(r-s=p\), \(\hat r=\hat s\)), then, omitting \(\omega^b\), the two entries are
\[
 A_\Delta^{\Psi Z}(r,s)=-g C_d\widetilde{\mathcal T}\,\hat{\not s},\qquad
 A_\Delta^{Z\Psi}(r,s)=-g C_d\hat{\not r}\,\mathcal T.
\]
The first is \(R^T A\) and the second \(A R\), so the minus follows from the two factors \(i\). Both entries belong to the **same** skew Hessian of the varying action; do not add a second copy of the Majorana half. They are the momentum-space version of the two equivalent terms combined in the manuscript's \(\Delta_{\mathrm{BRST}}\). The standard gauge shear is on pure gauge/nonminimal slots and does not change this field-only mixing.

The \(\Delta\) vertex has no vector-multiplet fermion slot. In a primitive one-loop diagram the exterior ghost must be at the defect; otherwise all three of its slots would be internal. The two exterior gauginos each require a distinct ordinary gauge Yukawa vertex. Their scalar slots close with an ordinary complex-scalar covariance and their fermion slots meet the two ends of the defect, one by \(\Psi\Psi\) and one by \(\Psi Z\). There is no sterile ordinary interaction, no matter-antifield endpoint, and no competing scalar-current graph for this defect. This exhausts the primitive at this field degree, leaving no dependence on auxiliary-field elimination or a choice of exterior gaugino polarization.

## 2. Sum both mixed paths before the integral

At zero ghost and rigid coefficients use
\[
 P_{\Psi\Psi}(r)=-i\bar{\not r}C_d^{-1}/r^2,\qquad
 P_{\Psi Z}(r)=P_{Z\Psi}(r)=-i\hat{\not r}C_d^{-1}/r^2.
\]
The first derivative of the integrated covariance with a positive insertion in the action is \(-P A_\Delta P\). In its \(\Psi\Psi\) block the two paths give, with the ghost removed,
\[
 \begin{aligned}
 (-P A_\Delta P)_{\Psi\Psi}(r,s)
   &=-\frac{g\,\hat k^2}{r^2s^2}
     (\bar{\not r}\widetilde{\mathcal T}+\mathcal T\bar{\not s})C_d^{-1}\\
   &=+\frac{g\,\hat k^2}{r^2s^2}\mathcal T\not p\,C_d^{-1},\qquad
        \hat k=\hat r=\hat s.
 \end{aligned}
\]
The factors in each path are \(-(-i)(-g)(-i)=-g\) before the gamma simplification. In particular the would-be loop-momentum derivative cancels *before* the UV expansion. Replacing each \(\Psi Z\) block by zero would give no defect and would miss the finite term. The sign is for the derivative of the Euclidean effective **action** with respect to the even action insertion or with an odd left marker, not for a right-ordered composite Ward variation.

In the gaugino Schur Hessian \(U P_{\Psi\Psi} U^T\) with \(U=C_dY\) one has \(U^T=-Y^T C_d\). Thus the explicit numerator in the \(r=k,\ s=k-p\) routing is
\[
 -2 g^3\, C_d\not p\,(C_o P_R-C_r P_L)\,\hat k^2
\]
over \(k^2(k-p)^2(k+q)^2\), in the external \(a,c\) order. Here the two Yukawa pairings \(Y_L^a,Y_R^c\) and \(Y_R^a,Y_L^c\) each provide \(2g^2\); the latter gets the opposite right-generator sign from \(\mathcal T\), giving \(-C_r P_L\). The scalar orientation is as in the ordinary fermion-current triangle. There is one ordinary Schur Hessian, with the two exterior Majorana placements accounted for by its skew transpose, not a closed fermion trace or an extra loop minus.

## 3. Finite residue and the projected restoring term

Combine the three denominators by Schwinger or simplex parameters with a physical shift of \(k\); the hat numerator is unchanged by the shift. Let \(\Delta_x>0\) denote its usual positive mass square in the simplex interior. At \(d=4-2\eta\), use the full-dimensional angular weight \(h/d\), \(h=d-4\). Integration of \(\partial_{k_M}(k_M/(k^2+\Delta_x)^2)\) gives
\[
 \int\frac{d^d k}{(2\pi)^d}\frac{\hat k^2}{(k^2+\Delta_x)^3}
   =\frac{h}{4}
      \int\frac{d^d k}{(2\pi)^d}\frac1{(k^2+\Delta_x)^2}
   \ \longrightarrow\ -\frac{1}{2(4\pi)^2}.
\]
The simplex volume \(1/2\) cancels the Feynman prefactor \(2\); the finite \(\Delta_x\)-dependent parts of the double denominator are killed by \(h\). At nonexceptional momenta the simplex boundary does not introduce an IR pole; equivalently one can subtract the UV jet with a common positive IR mask. No on-shell gaugino equation was used. Multiplying the explicit numerator therefore gives the independent **positive insertion**,
\[
 \Gamma[\Delta_{\rm BRST}]_{c\Lambda\Lambda}^{\rm local}
 \ \text{in ordered Hessian units}\ :\
 \frac{\hbar g^3}{(4\pi)^2}c^b(p)\,C_d\not p\,
      (C_oP_R-C_rP_L).
\]
Order the ghost at the left of the action bilinear in this formula. In an anomaly-free sum of chiral multiplets the symmetric trace \(C_o+C_r=\operatorname{tr}(t^a\{t^b,t^c\})\) is zero. The remaining color tensor is \((C_o-C_r)/2=-i\mathcal G^b_{ac}/2\), where \(\mathcal G^b_{ac}=-f_{bcj}\operatorname{tr}(t^a t^j)\) is the ordinary covariant commutator tensor.

A projected restoring representative, keeping the other kinetic/antifield conventions fixed, has ordered matter cubic Hessian
\[
 \delta A_{V\Lambda\Lambda}^{\rm DR}
    =-\frac{\hbar g^3}{2(4\pi)^2}
       C_d\bar\gamma_\mu\,\mathcal G^b_{ac}\,V_\mu^b .
\]
The corresponding action is \(\frac12\Lambda^T\delta A\,\Lambda\). Since \(s_g V_\mu=-\partial_\mu c+\dots\), its gauge variation in this row gives \(+i\hbar g^3 C_d\not p\mathcal G^b_{ac}/[2(4\pi)^2]\), precisely opposite the direct insertion. Thus the independent defect explains the finite \(+\tfrac12\) BMHV ordinary vertex contribution in the sterile prescription, not a change of the physical supercharge. In an ordinary real vectorlike Majorana continuation there is no sterile gauge-mixing defect and the corresponding finite half cancels within the ordinary vertex. This paper's real and sterile prescriptions agree on this projected condition only after their own finite normalizations.

The finite \(\log(3/2)\) difference between the two- and three-edge heat integrals is not a DR hat contribution and is not canceled by this DR counterterm. The full heat Ward breaking, other field degrees including nonminimal and matter-exterior sectors, and the map relating their renormalized \(Q_1\)'s remain separate.

[The independent original-edge heat subtraction](heat-matter-gauge-breaking-gaugino.md) subsequently isolates the projected local coefficient, without claiming the full finite-scale heat Ward identity.
