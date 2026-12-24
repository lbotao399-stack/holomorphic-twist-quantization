# Finite common-gauge linear BRST restoration in pure SYM

This is a source-free, one-loop bulk calculation at rigid ghosts zero, using the common shifted standard gauge of BMHV and Costello (formulae also keep the covariant gauge parameter \(\sigma\)). It fixes the finite \(V c\) Ward term from the longitudinal two-point data, and checks the \(D c\) and \(B'c\) terms separately. It is not a rigid-\(\xi\) supersymmetry-restoration calculation or a full nonlinear Slavnov–Taylor identity.

Let \(\mathfrak c=g^2 C_A/(4\pi)^2\), \(K=\gamma_E+1+\log 2\), and \(a_L=9/8\). Let \(\delta\Gamma=\Gamma_{\rm heat}^{(1)}-\Gamma_{\rm DR}^{(1)}\) at \(L=\infty\), with all independent tree coefficients initially identical. Subtract the poles/logarithms and the masslike power term as in [the vector two-point calculation](vector-two-point-common-gauge.md). Define \(\delta s\) as the first Hamiltonian variation contributed by \(\delta\Gamma\) in these fixed coordinates. Below all terms are once in \(\hbar\); no extra \(\hbar\) factors are printed.

## 1. Auxiliary-field and antifield two-point kernels

At \(\xi=0\) the pure-SYM shifted interactions with an exterior \(D\) are only the \(c'Dc\) vertex. Denote by \(M_1\) the ghost cubic vertex for a bosonic fluctuation. In Fourier rows \(r,s\) with \(c'(-r),c(s)\), [its kernel](ghost-two-point-common-gauge.md) is
\[
 M_{1;r,s}=-igT^a\big(r\cdot V^a(r-s)+\sigma D^a(r-s)\big).
\]
The closed ghost contribution is \(+\frac12\operatorname{Tr}(M_0^{-1}M_1M_0^{-1}M_1)\), from \(-\operatorname{Tr}\log(M_0+M_1)\), \(M_0=-\partial^2\). Two phases and the negative color trace give \(+g^2 C_A\). For \(D(-p)D(p)/2\), the scalar graph is \(+\sigma^2g^2C_A I_{11}(p)\). For \(V_\mu(-p)D(p)\), take \(D(p)\) at row \(k\), column \(k-p\); the vector vertex at row \(k-p\) contributes \((k-p)_\mu\). Its integral is \(-p_\mu I_{11}/2\); the two mixed orderings cancel the determinant half. The two-edge scalar heat-minus-DR integral is \(-K/(4\pi)^2\). These signs use the same incoming momentum \(p\) on \(D\) as in the mixed Gaussian. Thus
\[
 (\delta\Gamma)_{DD}/\mathfrak c=-\sigma^2 K,\qquad
 (\delta\Gamma)_{VD}^{\mu}(p)/\mathfrak c=+\sigma K\,p^\mu/2 .
\]
No external \(B'\) loop exists in the 1PI action with \(B'\) kept: it occurs only in the quadratic gauge-fixing/nonminimal action.

For the antifield-to-ghost kernels it is useful to split the exact external-antighost graph into the two shifted vertices. The two shifts at exterior \(c'(-p)\) are \(V^\ddagger(-p)\mapsto-ip\,c'(-p)\) and \(D^\ddagger(-p)\mapsto-i\sigma c'(-p)\). There is no other nonlinear exterior \(c'\) vertex at this ghost order. In the open ghost loop with internal \(k\) and \(\ell=p-k\), the two ordered bosonic numerators associated with those shifts are
\[
 N_{V^\ddagger}=p\cdot k+\sigma^2 p\cdot\ell,\qquad
 N_{D^\ddagger}=-\sigma^2(k\cdot\ell+\ell^2)=-\sigma^2p\cdot\ell.
\]
Use the mixed signs of \(VD,DV,DD\) explicitly: the \(V^\ddagger\) shift has the \(VD\) orientation, and the \(D^\ddagger\) shift has the \(DV\) and \(DD\) orientations. The open ghost Schur complement has a minus sign, as in the kinetic calculation. The two integrated contributions to \(c'(-p)c(p)\), **before** the scheme difference, are therefore \(-(1+\sigma^2)g^2C_Ap^2 I_{11}/2\) and \(+\sigma^2g^2C_Ap^2 I_{11}/2\). Their sum is \(-g^2C_A p^2 I_{11}/2\), a check of the antighost identity. Removing the known shift factors before comparing schemes yields, for antifields written on the left of the ghost,
\[
 \frac{K_{V^\ddagger c}^\mu(p)}{\mathfrak c}
    =+\frac i2(1+\sigma^2)K p^\mu,\qquad
 \frac{K_{D^\ddagger c}(p)}{\mathfrak c}
    =-\frac i2\sigma K p^2 .
\]
The second expression continues to zero at \(\sigma=0\); its own single mixed-boson graph vanishes there. The Hamiltonian variations of \(V,D\) are the negatives of these left-ordered coefficients when multiplying \(c(p)\). For a sign check, the classical \((-ip c)\,V^\ddagger\) puts \(+ip\,V^\ddagger c\) in the left-ordered action.

## 2. Explicit linear Ward sum

Keep the multiplier \(B'\) in the tree action. Its relevant quadratic part is
\[
 S_{0,\mathrm{fields}}^{(2)}=
 \tfrac12(V,p^2\mathsf P_T V)-\tfrac12(D,D)
 -\int B'(\partial\cdot V+i\sigma D)
 -\tfrac12(1-\sigma^2)\int(B')^2+\int c'(-\partial^2)c+\cdots .
\]
Here \(\mathsf P_T=I-p\otimes p/p^2\); no multiplier elimination is used in the Ward sum. At rigid ghosts zero \(s_0 V=-\partial c,\ s_0D=0,\ s_0 c'=B'\), where only linear parts are needed. The one-loop breaking is \(s_0\delta\Gamma_{\rm fields}^{(2)}+\delta s\, S_{0,\mathrm{fields}}^{(2)}\). Its projections, stripping \(\mathfrak c\), are as follows.

* **\(D(-p)c(p)\):** varying \(V(p)\) in the mixed quadratic kernel gives \(+i\sigma Kp^2/2\), since its coefficient in \(D(-p)V(p)\) is \(-\sigma Kp/2\). The variation of \(-D^2/2\) by \(\delta sD\) gives \(-i\sigma Kp^2/2\). They cancel.
* **\(B'(-p)c(p)\):** \(s_0\) acting on the ghost two-point difference gives \(+Kp^2/2\). The two antifield kernels applied to \(-B'(\partial V+i\sigma D)\) give \(-(1+\sigma^2)Kp^2/2\) and \(+\sigma^2Kp^2/2\). All three cancel. The bare multiplier equation has no loop contribution, as above.
* **\(V_\mu(-p)c(p)\):** the transverse Hessian kills both the tree BRST variation and the \(p^\mu\)-parallel antifield correction. The only surviving term is \(-i a_L p^2 p^\mu\), from the longitudinal \(VV\) heat residue. The field-only local counterterm required to remove it at this normalization is
\[
 \delta S_{\mathrm{fin},L}=-\frac{\mathfrak c\,a_L}{2}
                                  \int(\partial\cdot V)^2,\qquad a_L=\frac98 .
\]
Its variation cancels the breaking without changing the two preceding projections. It is in addition to, and not a repetition of, the already subtracted power-divergent \(V^2\) term. It fixes this row of the Ward identity at fixed tree gauge fermion, not the entire finite action modulo canonical changes.

For the chiral rigid charge with \(s_\xi V=-i\bar\xi\gamma\Lambda\), the same counterterm separately gives \(+i\mathfrak c\,a_L\int(\partial\cdot V)\bar\xi\slashed\partial\Lambda\). This is a known input into the next \(\xi\)-linear bulk Ward sum, not evidence that the bulk supersymmetry identity already vanishes. The local bracket of this field-only counterterm with \(O=\Lambda^TC\Lambda/2\) vanishes. Its field variation in the bulk is nonetheless required. Equality of scalar-source \(s_1\) cannot be inferred from these three linear gauge projections.
