# Exterior matter Majorana Ward defect at \(\hbar g^3\)

Compute the positive source-free sterile-partner BMHV defect with one exterior gauge ghost and two physical matter Majorana fermions, keeping the ordinary vector multiplet and the nonminimal sector off shell. In the Abelian zero-superpotential control this exhausts the BMHV one-loop gauge breaking in the indicated row. In the same Abelian control, independently compute both heat-cutoff diagram families. Their individual profile-boundary terms are nonzero and cancel only in the sum.

Let \(\Psi,Z\) be the physical and sterile spinors, and \(C_d\) their charge-conjugation matrix. Normalize the gauge generators \(t^a\) as in the [matter current calculation](matter-vector-gaugino-cubic-matching.md); write \(T^a=t^aP_L-(t^a)^TP_R\) with \(P_L,P_R\) the chiral projectors. Thus the vector interaction Hessian in a fixed vector field is \(igC_d\bar\gamma_\mu T^a V_\mu^a\), and the exterior transformation is \(s_gV_\mu^a=-\partial_\mu c^a+\cdots\). The gauge algebra sum uses an orthonormal vector basis; one gauge coupling \(g\) is displayed. Work at physical nonexceptional Euclidean momenta \(p,q,-p-q\), with the ghost of momentum \(p\) at the left of the exterior bilinear. The expansion has no rigid ghosts. Set the superpotential to zero for the complete row; the calculation of the coefficient of \(g^3\) itself does not involve superpotential vertices.

## 1. Incidence

The Abelian field-only ordinary two-point self-energy of \(\Psi\) has two primitive bubbles: internal matter fermion plus vector, or internal scalar plus gaugino from two gauge Yukawa vertices. There is no four-leg fermion seagull, nor a \(\Psi\Psi D\) or \(\Psi\Psi B'\) vertex. In the ordinary cubic Ward graphs the gauge current splits the matter fermion in the first bubble or the scalar in the second. In particular the scalar in the second bubble is charged even though the Abelian gaugino is neutral. The external variation of each bubble is also required. At zero rigid ghosts the Abelian Faddeev–Popov operator is field independent, \(D\) is neutral, and neither the mixed \(VD\) nor the \(VB'\) covariance introduces a new \(\Psi\) interaction. The Abelian matter antifield vertex has no one-loop primitive at exterior \(\Psi^\ddagger,\Psi,c\): with \(c\) exterior it has just one internal field leg, and there is no interacting antighost end if \(c\) is internal. This uses the gauge-fixed coordinates, or the equivalent unshifted rules with the linear gauge fermion; antifield and ghost variations have not been set to zero in the classical Ward identity.

For the direct BMHV breaking use the [off-diagonal sterile insertion](sterile-matter-gauge-breaking-gaugino.md), the only source-free gauge defect in the prescribed classical continuation. In a primitive one-loop 1PI ring each vertex has two internal slots, so its ghost is exterior. Each of the remaining two vertices has to take one exterior \(\Psi\) and one interior matter-fermion end to receive the cut. Of the two ordinary bubbles, only the gauge-current bubble meets this condition. The gauge Yukawa has an interior gaugino and scalar when \(\Psi\) is exterior, so it cannot feed the sterile cut. There is no higher-valent replacement at this degree. Both \(D\) and \(B'\) remain in the Gaussian; in the surviving graph the vector line joins two matter currents directly. The direct \(g^3\) insertion extends to non-Abelian generators with the same incidence argument; this statement is not an incidence claim about ordinary non-Abelian antifield vertices.

## 2. Direct BMHV numerator and residue

Write \(r-s=p\) for the active fermion line. The sum of the two paths in the physical covariance with the bare positive breaking inserted is
\[
 P_\Delta(r,s)=\frac{g\,\hat k^2}{r^2s^2}T^b\not p\,C_d^{-1},\qquad
 \hat k=\hat r=\hat s .
\]
For one current with internal vector \(V_\mu^a\), the block connecting exterior to integrated spinor is \(U_\mu^a=ig C_d\bar\gamma_\mu T^a\). It satisfies \((U_\mu^a)^T=-U_\mu^a\): \(C_d^T=-C_d\), \(C_d^{-1}\bar\gamma_\mu^T C_d=-\bar\gamma_\mu\), and chirality flip gives \(\widetilde T^a\bar\gamma_\mu=-\bar\gamma_\mu T^a\) for \(\widetilde T^a=C_d^{-1}(T^a)^TC_d\). The Hessian derivative in the exterior Schur complement \(+UPU^T\) is therefore \(+U P_\Delta U^T\). The action has the exterior Majorana half; the ordered Hessian has no additional half or closed-spinor-loop sign. Contract the vector with \(\delta_{\mu\nu}\) in the common standard gauge. Two barred matrices \(\not p\bar\gamma_\mu\) preserve chirality, so the numerator is
\[
 \begin{aligned}
  &+g^3\hat k^2 C_d\sum_{\mu=1}^4
      \bar\gamma_\mu \not p\,\bar\gamma_\mu
       \sum_a T^aT^bT^a\\
  &\hspace{4em}=-2g^3\hat k^2 C_d\not p\,\mathscr T^b,\qquad
     \mathscr T^b=\sum_a T^aT^bT^a .
 \end{aligned}
\]
Only four vector directions couple, whereas the vector denominator and loop integration are \(d\)-dimensional. The right-handed color tensor is minus the transpose of the left-handed color tensor because the product is a palindrome.

An independent Abelian sign check is useful. Set \(T^b=e_i(P_L-P_R)\) in a charge eigenstate. The pure-gauge ordinary split response is \(+g(\bar s^2\bar{\not r}-\bar r^2\bar{\not s})T^b C_d^{-1}/(r^2s^2)\). The endpoint transformation of the *regulated-in-dimensions* free physical covariance is the same expression with \(s^2,r^2\) in the numerator. Their difference is \(-g\hat k^2\not p\,T^b C_d^{-1}/(r^2s^2)\), exactly \(P_\Delta\), since \(T^b\) anticommutes with the physical slash. This check uses the actual hatted denominator, not a strictly barred one.

The spectator denominator is \((k+q)^2\) for \(r=k,s=k-p\). Feynman-parameter shifts are barred. With \(d=4-2\eta\), the angular factor and radial integration by parts give
\[
 \int\frac{d^d k}{(2\pi)^d}
       \frac{\hat k^2}{k^2(k-p)^2(k+q)^2}
   \xrightarrow{\eta\to0}-\frac{1}{2(4\pi)^2}.
\]
Indeed after shifting, the full-dimensional angular factor is \((d-4)/d\), and \(\int k^2/(k^2+\Delta)^3=(d/4)\int 1/(k^2+\Delta)^2\). The factor 2 from three parameters cancels the simplex area \(1/2\). The physical nonexceptional momenta prevent additional infrared poles. Thus the positive local insertion, in ordered Hessian units, is
\[
  +\frac{\hbar g^3}{(4\pi)^2} c^b C_d\not p\,\mathscr T^b.
\]
Under \(s_g V=-\partial c\) the following restoring Hessian has the opposite sign in this row:
\[
 \delta A^{\rm DR}_{V\Psi\Psi}
   =-\frac{i\hbar g^3}{(4\pi)^2} C_d\bar\gamma_\mu\mathscr T^b V_\mu^b .
\]
It is a shift of the cubic action holding other coordinates fixed, not a determination of the one-loop supercharge. In an Abelian theory \(\mathscr T^b=e_i^3(P_L-P_R)\) on flavor \(i\); \(\sum_i e_i^3=0\) cancels the pure gauge anomaly, **not** this flavor-diagonal Ward breaking. For a simple group, the left block can also be written \((C_R-C_A/2)t^b\) on an irreducible representation: expand \(\sum_a[t^a,[t^a,t^b]]=C_A t^b\) and use \(\sum_a(t^a)^2=C_R\). This is only the one-ghost two-fermion projection and does not assert the nonlinear non-Abelian Slavnov–Taylor identities.

## 3. Heat gauge-current family

For the Abelian gauge-current family only, use \(S=\not k/u\), \(G=1/u\), \(u=k^2\), and \(h=e^{-\varepsilon u}-e^{-Lu}\). The true split response is the unregulated endpoint difference multiplied by two split profiles; its neutral vector spectator supplies the third. The endpoint reference uses the derivative of \(h S\) with only \(hG\) on the vector spectator. It cancels the exterior transformations of this same bubble exactly by invariance of the two vector-current vertices. No scalar-profile derivative has been inserted here, since the spectator is neutral and there is no scalar in this family.

For a physical index \(\mu\), the derivative of the unprofiled spin numerator is \(\partial_\mu S=\gamma_\mu/u-2 k_\mu\not k/u^2\). Summing the spectator vector indices gives \(\sum_\nu\gamma_\nu \partial_\mu S\,\gamma_\nu=-2\partial_\mu S\); the same factor multiplies the derivative of the profile. In four dimensions \(\langle\partial_\mu S\rangle=\gamma_\mu/(2u)\) and \(\langle2k_\mu h'(u)S\rangle=h'(u)\gamma_\mu/2\). The ordered Schur phase is the ordinary \(ig^3 C_d\); the unprofiled gauge-current vertex has angular coefficient 1 after this factor and \(T^b(T^a)^2\) are removed. Hence the normalized raw defect, after stripping \(\hbar g^3 c C_d\not p\,\mathscr T/(4\pi)^2\), is
\[
 J_F(\varepsilon,L)=\int_0^\infty(h^3-h^2)\frac{du}{u}
                      -\int_0^\infty h h'\,du .
\]
This time the profile derivative contributes. At fixed nonexceptional momenta, removing both cutoffs gives \(J_F=\log(2/3)+1/2\). For example take \(L=\infty\), so the second integral is \([h^2/2]_0^\infty=-1/2\). The remainder after taking the first ghost jet on \(|k|>M>2(|p|+|q|)\) is bounded by \(C|k|^{-5}\) and vanishes by domination when both profiles are removed; the exact bounded-region response difference vanishes at fixed generic momenta. On the tail one can also take \(\varepsilon\downarrow0\) then \(L\uparrow\infty\): the exponential lower-profile terms vanish there, and \(-\int_{M^2}^\infty h h'\,du=h(M^2)^2/2\to1/2\). At finite \(L\) in a zero-momentum Taylor expansion the boundary term instead vanishes at both ends and \(\lim_{\varepsilon\downarrow0}J_F=-\log2\). The finite-\(L\) Taylor value is not the local coefficient at nonzero transfer.

## 4. Heat scalar current in the gauge-Yukawa family

For one Abelian flavor of charge \(e_i\), put \(J=P_L-P_R\). The mixed quadratic begins as \(\Lambda^T C_d Y\Psi\), with \(Y_L=-i\sqrt2 g e_i\,\bar\phi P_L\) and \(Y_R=+i\sqrt2 g e_i\,\phi P_R\). Reversing the two odd spinors replaces the mixed matrix by \(-(C_dY)^T=Y^TC_d=C_d\widetilde Y\); in this one-flavor basis \(\widetilde Y=Y\). With \(P_\Lambda=-i S C_d^{-1}\), its matter Schur Hessian is \(+i C_d \widetilde Y\,S\,Y\). Both cross terms supply \(2g^2e_i^2\) with the chirality read off at the right. For \(Y_L\) on the left, take gaugino momentum \(k\) with phase \(e^{ik(x-z)}\), and scalar phases pointing from \(\bar\phi(x)\) toward \(\phi(z)\) in the sense \(\langle\phi(z)\bar\phi(x)\rangle\) with \(e^{ik(z-x)}\) at the jet. The scalar inverse derivative on the split line is \(-G(2g e_i k_\mu)G\), multiplying \(P_R\) with the negative sign. For \(Y_R\) on the left the scalar contraction is reversed, so the scalar current momentum changes to \(-k\), giving \(P_L\) with the positive sign. Thus the entire ordinary scalar-current spin jet in the exterior Hessian is
\[
 i g^3 e_i^3 C_d\,\frac{4k_\mu\not k}{u^3}\,J
 \quad \xrightarrow{\text{angular average}}\quad
 i g^3 e_i^3 C_d\,\frac{\gamma_\mu}{u^2}\,J .
\]
All three original-edge profiles remain. In particular this family has the same unit sign and pole normalization as the gauge-current family.

The gaugino spectator is neutral. For a pure gauge vector the unregulated scalar response is its endpoint difference, so the same finite-momentum subtraction as in section 3 applies to \(G\) instead of \(S\). The reference cancels the exterior transformation of the gauge-Yukawa bubble by invariance of the two Yukawa endpoints. In the first jet it changes the active derivative \(-\partial_\mu G=2k_\mu/u^2\) to \(-\partial_\mu(hG)=2k_\mu(h/u^2-h'/u)\). With the spectator profile \(h\) the reference multiplies the unit angular coefficient by \(h^2-u h h'\), whereas the actual split response multiplies it by \(h^3\). Hence
\[
 J_S(\varepsilon,L)=\int_0^\infty(h^3-h^2)\frac{du}{u}
                        +\int_0^\infty h h'\,du .
\]
At fixed nonexceptional momenta the identical tail estimates used for the first family give \(J_S=\log(2/3)-1/2\). At finite \(L\) in the Taylor order this is again \(-\log 2\) after \(\varepsilon\downarrow0\). Their radial derivative terms cancel after angular averaging and before taking limits; the sum at generic momentum is \(J_F+J_S=2\log(2/3)\). The projected restoring heat Hessian is consequently
\[
 \delta A^{\rm HK}_{V\Psi_i\Psi_i}
    =+\frac{2i\hbar g^3 e_i^3}{(4\pi)^2}\log(3/2)\,
       C_d\gamma_\mu J V_\mu
\]
in the same fixed coordinates as section 2. The opposite sign from the local raw variation follows by \(V_\mu\mapsto-ip_\mu c\). This closes the projected, source-free gauge Ward row for Abelian massless matter without a superpotential in the two regulators. The finite-scale BV cut completion, non-Abelian ordinary heat rows and the rigid-SUSY/composite operator sectors are outside these calculations.

[Replay](replay-exterior-matter-gauge-breaking.js): exact Clifford numerators, endpoint difference with symbolic hat norm, and independent radial checks.
