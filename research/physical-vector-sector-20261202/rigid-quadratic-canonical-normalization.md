# Finite canonical normalization of the quadratic chiral vector multiplet

Work at source-free quadratic degree, one chiral supersymmetry ghost, in the common standard gauge with \(B'\) retained. This note uses the \(L=\infty\) ordinary heat-minus-BMHV coefficients of the prior graph calculations; it does not insert them into the finite-\(L\) raw scalar cut. All displayed corrections are in units \(t=\hbar g^2 C_A/(4\pi)^2\). Set
\[
 K=\gamma_E+1+\log2,\quad a_V=K+\tfrac{35}{24},\quad a_\Lambda=1-K,\quad a_D=K .
\]
By a coefficient of an antifield transformation below we mean its Hamiltonian variation, not the left-ordered action coefficient. The chiral ghost is fixed by \(\bar\xi\gamma_5=\bar\xi\), equivalently \(\gamma_5\xi=\xi\).

## Field and dual-antifield map

The compared rigid-zero field Hessians are \(a_Vp^2\mathsf P_T+(9/8)p^2\mathsf P_L\), \(a_\Lambda C i\not p\), \(-K\) on \(DD\), and \(+(K/2)p^\mu\) on \(V_\mu(-p)D(p)\). Apply the independently derived finite gauge-BRST counterterm \(-t(9/16)\int(\partial\cdot V)^2\). Write old heat fields \((V_H,\Lambda_H,D_H)\) in new coordinates \((V,\Lambda,D)\) by the near-identity map
\[
 V_H=(1-t a_V/2)V,\qquad
 \Lambda_H=(1-t a_\Lambda/2)\Lambda,\qquad
 D_H(p)=(1-tK/2)D(p)-t(K/2)p\cdot V(p).
\tag{1}
\]
On the dual antifields take the inverse transpose for the integrated pairing: if (1) is \(F_H=M F\), then \(F_H^\ddagger=(M^{-1})^T F^\ddagger\) with momentum reversal in the transpose. Thus it is canonical even for the derivative shear. The shear adds \(+(K/2)D(-p)p\cdot V(p)\) from the old tree \(-D^2/2\), namely \(-(K/2)V(-p)\cdot pD(p)\) in the mixed convention. This cancels the ordinary \(VD\) difference without the \(D\) equation of motion. Equation (1) normalizes these **physical** Hessians; it also changes the gauge-fixing multiplier and ghost terms by substitution. Their normalization is not silently absorbed into the physical Hessians.

## Transverse and auxiliary transformations

Use the [rigid bulk checks](rigid-longitudinal-multiplier-ward.md) and the [transverse restoration](rigid-transverse-ward-b0-correction.md). In the original fixed coordinates the relative correction to \(s_\xi V=-i\bar\xi\bar\gamma\Lambda\) is \(-K\); the correction to \(s_\xi\Lambda\) on transverse linear curvature is \(K+11/24\) after adding \(+11/24\) times the tree curvature antifield term, with the vector-antifield term unaltered by this restoration. For a linear transformation from field \(j\) into field \(i\), conjugation by (1) adds \((a_i-a_j)/2\) before any ghost rescaling. Consequently in normalized physical fields the two transverse relative coefficients are
\[
 -K+\tfrac12(a_V-a_\Lambda)=\tfrac{11}{48},\qquad
 K+\tfrac{11}{24}+\tfrac12(a_\Lambda-a_V)=\tfrac{11}{48}.
\tag{2}
\]
Equality, rather than vanishing, is what the one-ghost transverse Ward identity with fixed physical kinetic normalization requires.

For the longitudinal component the corrected ordinary B0 action gives \(+(K/2)\not p\,\bar\gamma_\mu\xi V^\mu(p)\) as a gaugino transformation. On a longitudinal polarization it is \(+(K/2)(p\cdot V)\xi\), which cancels against the shear of the tree \(s_\xi\Lambda=\gamma_5\xi D+\text{curvature}\). The shear contributes only to this longitudinal term, not to (2).

The [ordinary auxiliary row](rigid-auxiliary-antifield-ward.md) has relative \(1-3K/2\) on \(s_\xi D=i\bar\xi\not p\Lambda\), and zero on the \(D\) term in \(s_\xi\Lambda\). For \(s_\xi D\), the inverse shear adds \(-K/2\) in relative units, since \(p\cdot s_\xi V=-s_\xi D\). Hence the normalized auxiliary pair has relative coefficients
\[
 1-\tfrac32K+\tfrac12(K-a_\Lambda)-\tfrac K2=\tfrac12-K,\qquad
 0+\tfrac12(a_\Lambda-K)=\tfrac12-K .
\tag{3}
\]
They agree with each other off shell but are not equal to (2).

One can remove (2) in the chosen *one-ghost comparison* by the finite normalization \(\xi_H=(1-t\,11/48)\xi\); this is a convention until the opposite-chirality ghost and normalized translation Ward identity are checked. It does not establish the physical normalization of the rigid algebra. The separate auxiliary freedom is visible directly in BV: write \(\theta=\Lambda^\ddagger\), and let the odd local generator be \(\mathcal F_\xi=\int D^\ddagger\theta^T\xi\), of ghost number \(-1\). At zero rigid ghosts in the free BV differential, \(s_0D^\ddagger=D+iB'\) and \(s_0\theta=C\not\partial\Lambda\). Therefore
\[
 s_{0,\xi^0}\mathcal F_\xi =
 \int\big[(D+iB')\theta^T\xi-D^\ddagger\bar\xi\not\partial\Lambda\big].
\]
The two physical auxiliary terms shift both coefficients in (3) by the same amount under a finite canonical transformation with this generator. Crucially it also shifts the multiplier-antifield term \(iB'\theta^T\xi\). Thus adjusting (3) cannot be substituted for a check of the retained-multiplier action or of the \(\xi^2\) algebra. The single-ghost projection alone only determines the equalities shown.

## Keep the scalar pair bookkeeping separate

At the original fixed coordinates the added \(+11t/24\) relative linear-curvature restoring term contributes \(+(11/48)G[B,P]\) to the local bracket on \(O=\Lambda^TC\Lambda/2\), where \(G=g^2\operatorname{tr}_{\rm ad}(T^bT^d)/(4\pi)^2\), \(B=\bar\gamma_\mu\), \(P=\not p\), and the one-loop \(\hbar\) and exterior spinors are stripped. This sign follows from the tree descendant \(-[B,P]/2\) and \(G=-g^2C_A\delta_{bd}/(4\pi)^2\). The field-only longitudinal restoring term has no such local bracket. Neither piece is part of the independently verified [raw loop difference](scalar-source-raw-bmhv-heat-matching.md). Under (1), \(O_H=(1-ta_\Lambda)O\); on the *linear-curvature* part of its tree descendant the exterior physical \(V,\Lambda\) factors instead give \(1-t(a_V+a_\Lambda)/2\), prior to any choice of rigid ghost normalization. The \(D\)-descendant must also be transformed with the shear in (1). These are explicit coordinate effects, not new finite \(\zeta\)-graph contributions and not a prescription for independently normalized source pair counterterms.

This result fixes the projected quadratic canonical comparison and its separate curvature contact on the scalar source. A complete common restoring action still requires the opposite-chirality/translation identities, the induced nonminimal and source-pair changes, nonlinear bulk vertices, and generic chiral matter.
