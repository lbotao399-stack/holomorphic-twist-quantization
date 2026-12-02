# Matter-induced quadratic Ward terms in the off-shell vector multiplet

Continue the [massless chiral-multiplet vector Hessian](matter-chiral-vector-polarization.md). Keep one-loop \(g^2\) terms linear in the chosen chiral rigid ghost, with no external matter backgrounds and with \(B'\) retained in the same standard gauge in both regulators. The continuation of the matter action and Yukawa couplings is [the pinned single-Majorana prescription](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/14c6324fd47eb53421a2ee3a1301967c72af5dd9/article_current/sec3_dr_oneloop.tex). Write
\[
 T^{ab}=\operatorname{tr}(t^a t^b),\quad
 X^{ab}=\operatorname{tr}(t^a(t^b)^T),\quad
 K=\gamma_E+1+\log2 .
\]
The Hermitian matter generators \(t^a\) and their transposes use the same reference frame as the matter-fermion computation. Define \(I_{11}\) to be the common scalar two-edge loop, including its factor \((4\pi)^{-2}\). We report **only the chiral-multiplet increment** to each vector-multiplet coefficient.

## 1. Matter scalar loops in \(DD\) and \(VD\)

The matter scalar kinetic operator has \(M_D=g D^a t^a\) by the displayed Euclidean action. Its complex scalar determinant is \(+\operatorname{Tr}\log M\). Expansion with two \(M_D\) insertions gives \(-\frac12\operatorname{Tr}(M_0^{-1}M_D M_0^{-1}M_D)\), so the \(DD\) Hessian is \(-g^2 T^{ab}I_{11}(p)\). With one \(D\) and one external vector the scalar determinant has the ordinary single vector vertex whose momentum numerator is proportional to \(2k-p\). In either regulator the two original edge profiles, masses zero, are symmetric in \(k\leftrightarrow p-k\); the mixed \(VD\) kernel is therefore exactly zero. There is no \(D^2\bar\phi\phi\) or \(VD\bar\phi\phi\) contact, and no matter fermion has an ordinary \(D\Psi\Psi\) vertex. The [two-edge relative shift](scalar-source-shell-benchmark.md) is \(-K/(4\pi)^2\), so the \(DD\) Hessian difference is \(+g^2 T^{ab}K/(4\pi)^2\), or \(-g^2 T^{ab}K/(4\pi)^2\) **relative to** the tree \(-1\) auxiliary Hessian.

## 2. Gaugino self-energy from the Majorana Yukawa pair

Both scalar–matter-fermion Yukawa vertices are needed. With \(\Lambda\) the exterior gaugino and \(\Psi\) the integrated matter Majorana field, write the mixed quadratic as \(\Lambda^T U\Psi\) with \(U=C_d Y\). The scalar coefficient matrices making up \(Y\) are \(-i\sqrt2 g\,\bar\phi_J(t_a)^J{}_I P_L\) and \(+i\sqrt2 g\,\phi^I\delta_{JK}(t_a)^J{}_I P_R\), in the pinned conventions. The combined odd quadratic kernel has off-diagonal blocks \(U,-U^T\). Its ordinary Schur complement on the exterior gaugino is \(+U P_\Psi U^T\). This fixes the sign before any interpretation as a Ward term. With \(P_\Psi=-i\not k C_d^{-1}/k^2\),
\[
 U P_\Psi U^T = i C_d\,Y\not k(C_d^{-1}Y^T C_d)/k^2 .
\]
For the chiral projectors \(C_d^{-1}P_{L,R}^T C_d=P_{L,R}\). The massless complex scalar covariance pairs a \(\bar\phi\) with a \(\phi\), so same-source-chirality pairs do not occur. The two allowed flavor chains each give \(T^{ab}\); their phases \((-i)(+i)\) multiply to one. Their spin sum is \(P_L\not kP_R+P_R\not kP_L=\bar{\not k}\), so the single hat numerator is absent already algebraically. The result is \(+2i g^2T^{ab} C_d\bar{\not k}\) times the two ordinary scalar denominators and their original profiles. Exchanging the two scalar momentum routings integrates \(\bar{\not k}\) to \(\not p/2\). Thus the relative gaugino kinetic coefficient is \(+g^2 T^{ab} I_{11}(p)\), with no extra factor from a spin trace or an evanescent-times-pole term. In heat versus DR this is \(-g^2 T^{ab}K/(4\pi)^2\), the same as the relative \(DD\) coefficient. There is no Yukawa seagull with two exterior gauginos.

## 3. Where matter can and cannot contribute to the relevant rigid antifields

The vector, gaugino and \(D\) transformations in the retained off-shell BV action have no matter fields. Their antifield vertices in this row are the ordinary adjoint gauge and chiral rigid vertices, or their nonminimal shifts. With two exterior legs, a primitive source-free one-loop graph has two cubic vertices, or a single quartic. If one vertex supplies a vector-multiplet antifield, its two internal slots already belong to the gauge/ghost/vector-multiplet sector and cannot contract with a matter primitive carrying a single remaining physical exterior leg. No quartic with this antifield and a pair of matter legs exists. This applies to \(V^\ddagger\xi\Lambda,\ \Lambda^\ddagger\xi V,\ D^\ddagger\xi\Lambda,\ \Lambda^\ddagger\xi D\), and to the linear gauge-ghost antifield coefficients. The standard gauge fermion does not contain matter; the analogous antighost shift cannot introduce an exterior \(c'\) graph with matter. With \(B'\) kept, no ordinary matter vertex has an exterior \(B'\). The quadratic free chiral action is not counted again as a two-valent Wick interaction. This is a field-degree-two statement; it does not rule out matter contributions to nonlinear composite transformations.

## 4. Explicit quadratic restoration

Divide changes by \(\hbar g^2/(4\pi)^2\). With fixed classical coordinates no matter correction to the displayed antifields enters the Ward sum. The \(D\Lambda\) projection cancels because the relative gaugino and \(DD\) coefficients are equal, the two tree variations are opposite, and the matter \(VD\) kernel is zero. The multiplier projection is unchanged.

At nonzero physical momentum the full-vector **DR baseline** plus the matter scalar gives \(T^{ab}p^2[2+\log(\mu^2/p^2)]\) in the transverse vector coefficient, after uniform pole subtraction. One way to verify its constant is to add the scalar bubble and the ordinary vector-loop numerator of the matter fermion before integration: on a transverse exterior vector their \(4(k\cdot e)^2\) terms cancel and their sum reduces to \(p^2 I_{11}\) after dropping the scaleless denominator-canceling and seagull terms in DR. This baseline is exactly the gaugino relative kinetic form factor just computed. The extra BMHV hat term is the isotropic \(+(T+X)p^2/3\); in heat the isotropic extra relative to the same-regulator gaugino form factor is \(+(3T/4)p^2\). For heat this follows by subtracting \(-KT\) from the transverse two-regulator result once the BMHV hat term is separated, and independently the longitudinal coefficient is \(3T/4\). Hence the mismatch with the supersymmetric, transverse baseline in either regulator has the form \(p^2(\mathsf P_T+\mathsf P_L)=p^2 I\), with a known local coefficient. In the declared field normalization, use the finite quadratic counterterms
\[
 \begin{aligned}
 \delta S_{\rm HK,mat}
 &=-\frac{\hbar g^2}{2(4\pi)^2}\int
    \frac34 T^{ab}\,\partial_\nu V_\mu^a\,\partial_\nu V_\mu^b ,\\
 \delta S_{\rm DR,mat}
 &=-\frac{\hbar g^2}{2(4\pi)^2}\int
    \frac{T^{ab}+X^{ab}}3\,\partial_\nu V_\mu^a\,\partial_\nu V_\mu^b .
 \end{aligned}
\]
In each scheme the term removes the longitudinal \(V c\) and \(V\Lambda\) breakings at this order; it also makes the transverse vector and gaugino kinetic form factors coincide in the one-ghost Ward projection. The auxiliary equality and multiplier projection are unchanged by it. These are relative finite two-point restoring pieces at the stated normalization, in addition to the separately subtracted heat power term. The displayed quadratic polynomial is not on its own a nonlinear gauge-invariant action. No claim is made about its nonlinear completion, matter-operator maps, superpotential terms, a gauge anomaly for an arbitrary collection of multiplets, or the physical mixed-chirality algebra.

After these terms, the finite matter contribution to the heat-minus-DR relative kinetic map is the same matrix \(-K T\) for transverse \(V\), \(\Lambda\), and \(D\). At this linear level write \(M=I+\hbar g^2 K T/[2(4\pi)^2]\) on adjoint indices, and take old heat \(V,\Lambda,D,c\) to be \(M\) times new, while old \(B',c'\) are \((M^{-1})^T\) times new. Duals again use the inverse transpose. This normalizes the physical Hessians and preserves the linear gauge, multiplier, and rigid transformations in the stated matter increment. It is not a prescription for the nonlinear transformation of separate gauge couplings. Both new quadratic restoring terms are field-only and give zero classical BV bracket on the purely physical \(O=\Lambda^TC\Lambda/2\); any one-loop matter correction to its normalized operator map has to come from the appropriate marked operator calculation, not from taking this bracket.
