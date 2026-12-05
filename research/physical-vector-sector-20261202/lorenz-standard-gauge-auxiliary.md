# Lorenz-to-standard gauge: canonical endpoint and a missing printed interaction

This note refers to the unshifted pure-SYM BV conventions and covariant gauge of [the current manuscript at b26a29a](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/b26a29a821fe412567955c07175e8eabe1ae248b/article_current/sec3_action_gauges.tex). It fixes the classical endpoint shift and free auxiliary covariance; it does not construct a finite quantum transport or change the manuscript.

The gauge fermion is \(\Psi_\sigma=-\int c'_A[\partial V^A+i\sigma D^A+(1-\sigma^2)\kappa^{AB}B'_B/2]\). Thus the endpoint generator is exactly
\[
 \Psi_1-\Psi_0=-\int c'_A\big(iD^A-\tfrac12\kappa^{AB}B'_B\big).
\]
The canonical shear adds the left derivatives of this generator to the \(\sigma=0\) graph: \(D^\ddagger_A\) shifts by \(-ic'_A\), \(B'^{\ddagger A}\) by \(+\kappa^{AB}c'_B/2\), and \(c'^{\ddagger A}\) by \(-iD^A+\kappa^{AB}B'_B/2\). The \(V^\ddagger\) shift does not change. Both \(O=\Lambda^TC\Lambda/2\) and its classical output are field-only in the coefficient studied, so this antifield shear leaves their tree polynomials unchanged. It cannot be used as the finite quantum source map.

For the free Gaussian, suppress the invariant metric in an orthonormal basis. Its auxiliary and Nakanishi–Lautrup terms are
\[
 -\tfrac12D^2 -B'\partial V-i\sigma B'D-\tfrac12(1-\sigma^2)(B')^2
 =-\tfrac12(D+i\sigma B')^2-B'\partial V-\tfrac12(B')^2 .
\]
This identity of formal quadratic actions identifies \(D_\sigma=D_0-i\sigma B'\) at the propagator level. Since \(\langle V(-k)B'(k)\rangle=-ik\mathcal D(k)\), it reproduces \(\langle V(-k)D_\sigma(k)\rangle=-\sigma k\mathcal D(k)\), including the sign in the [mixed marked diagrams](scalar-output-remaining-ordinary.md). This free field shear is distinct from the antifield shear; neither identifies the two interacting quantum gauges.

There is one bookkeeping discrepancy in the printed restriction in the indicated revision. The canonical action at line 106 contains
\[
 \int (-g C^A{}_{BC}c^B D^C)\,D^\ddagger_A.
\]
The explicit gauge-fermion graph at lines 267–272 substitutes \(D^\ddagger_A=-i\sigma c'_A\), adding
\[
  S_{\mathrm{gf},D\mathrm{BRST}}
   =+i\sigma g\int C^A{}_{BC}c^B D^C c'_A .
\]
This term is not in the displayed \(S_{\rm gf,\sigma}\) at lines 274–279, even at rigid ghosts zero. It is algebraically nonzero (for example the \(C^1{}_{23}c^2D^3c'_1\) monomial in \(SU(2)\)). The unshifted propagator and vertex atlas *does* carry it through its \(c\,D^\ddagger\) covariance and the \(cD D^\ddagger\) vertex. The ordinary physical \(\xi g^2 V\Lambda\) output-source census in the preceding note is unaffected: pairing with this cubic has no compatible remaining vector–gaugino and ghost endpoints in a marked 1PI ring with the declared exterior fields. But the term must be retained in the shifted formulation for the quantum gauge map and for other rows with ghost or auxiliary attachments. Substituting \(D=D_0-i\sigma B'\) does not remove it from the interacting action. No dependence claim about the renormalized Ward row is made from the Gaussian identity.

## Rigid-SUSY part of the shifted restriction

The same substitution shows that the printed \((1-\sigma)\nabla_{-\dot a}\bar\lambda^{\dot a}\,c'\) is only right at the free level. To see the coefficient without relying on spinor shorthand, restore the chiral ghost \(\xi^a\). Integration by parts of the term \(-\xi^a(\sigma_\mu)_{a\dot a}\bar\lambda^{\dot a A}\partial^\mu c'_A\) gives \(+\xi^a(\sigma^\mu)_{a\dot a}(\partial_\mu\bar\lambda^{\dot a})^A c'_A\). The \(-i\xi^a(\sigma^\mu)_{a\dot a}(\nabla_\mu\bar\lambda^{\dot a})^A D_A^\ddagger\) term gives \(-\sigma\xi^a(\sigma^\mu)_{a\dot a}(\nabla_\mu\bar\lambda^{\dot a})^A c'_A\), since \((-i)(-i\sigma)=-\sigma\). Thus the interacting restriction is
\[
 \xi^a(\sigma^\mu)_{a\dot a}
 \big[(1-\sigma)\partial_\mu\bar\lambda^{\dot a}
      -\sigma(\nabla_\mu-\partial_\mu)\bar\lambda^{\dot a}\big]^A c'_A .
\]
In particular the ordinary quadratic gaugino–antighost term vanishes at \(\sigma=1\), as asserted, but its nonlinear cubic does not. Replacing the first \(\partial_\mu\) by \(\nabla_\mu\) changes the local action by one \(c'V\bar\lambda\) vertex. The independently listed unshifted rules already retain this nonlinear \(D^\ddagger\) vertex, which is used in the B/B0 graphs in this draft. These observations concern equivalent graph bookkeeping as defined by the manuscript's explicit action and shift; they do not contradict free gauge compatibility at \(\sigma=1\).
