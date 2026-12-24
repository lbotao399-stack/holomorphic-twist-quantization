# The ghost and retained-multiplier part of the finite quadratic canonical map

Continue the [pure-vector physical map](rigid-quadratic-canonical-normalization.md) in the common shifted standard gauge at \(L=\infty\). The scalar-source contact discussed here is the local Hamiltonian bracket, not an ordinary graph with a marked scalar source. Define
\[
 t=\frac{\hbar g^2 C_A}{(4\pi)^2},\qquad
 K=\gamma_E+1+\log2,\qquad a_V=K+\frac{35}{24},\qquad
 \alpha=\frac{11}{48},\qquad \beta=\frac12-K .
\]
Write old heat fields with subscript \(H\), and new fields without subscript. Work to first order in \(t\); inverse-transpose all dual coordinates, including reversing the Fourier momentum in the transpose. Here \(s_{\rm g}\) is the degree-zero-in-rigid-ghosts part of \(s_0\), and \(s_\xi\) is its chosen chiral one-ghost part. In particular \(s_{\rm g} V=-\partial c\), \(s_{\rm g}c'=B'\), \(s_\xi V=-i\bar\xi\bar\gamma\Lambda\), and \(s_\xi D=i\bar\xi\not p\Lambda\) in momentum variables.

## Normalize the linear gauge differential and the nonminimal pair

The [ordinary BRST variations](linear-brst-finite-restoration.md) relative to the common tree coordinates have \(+tK\) times \(s_{\rm g}V\), and \(\delta s_{\rm g}D(p)=it(K/2)p^2c(p)\). The [ghost Hessian](ghost-two-point-common-gauge.md) has relative shift \(+tK/2\). With \(V_H=(1-ta_V/2)V\) and \(D_H=(1-tK/2)D-t(K/2)p\cdot V\), choose
\[
 c_H=(1-t(K+a_V/2))c,\qquad
 c'_H=(1+tK/2)c',\qquad
 B'_H=(1+tK/2)B' .
\]
The rescaling of \(c\) gives \(K-(K+a_V/2)+a_V/2=0\) on \(s_{\rm g}V\). Applying the inverse \(D\) shear to the differential adds \(t(K/2)p\cdot s_{\rm g}V=-it(K/2)p^2c\), making \(s_{\rm g}D=0\) at linear order. The identical \(c',B'\) factors preserve \(s_{\rm g}c'=B'\).

In the multiplier term \(-B'_H(\partial V_H+iD_H)\) the \(D\) coefficient is unchanged. In momentum space the multiplier scale \(+K/2\) cancels the \(-K/2\) from the \(D\) shear in the \(i p\cdot V\) coefficient, leaving \(1-ta_V/2\). The ghost Hessian coefficient is independently \(1+t[K/2+K/2-(K+a_V/2)]=1-ta_V/2\). Relative to the original common gauge the combined difference is therefore
\[
 \frac{t a_V}{2}\int \big[B'\partial\cdot V-c'(-\partial^2)c\big]
 =\frac{t a_V}{2}\,s_{\rm g}\int c'\partial\cdot V .
\]
This follows by odd Leibniz, not by setting the multiplier on shell. Use the finite gauge-fermion canonical shift with action change \(-t(a_V/2)s_0\int c'\partial\cdot V\) at this order. Its rigid-zero component cancels the displayed difference.

## Chiral tail and the scalar source

Because the shift is made with the whole \(s_0\), it also contributes the chiral term \(+t(a_V/2)c'(-p)\bar\xi\not p\Lambda(p)\). In fact \(s_\xi(c'\partial V)=-c'\partial s_\xi V\), and \(i p\cdot s_\xi V=\bar\xi\not p\Lambda\). The ordinary common-gauge \(c'\Lambda\) shift was \(t(K/2-1)c'(-p)\bar\xi\not p\Lambda\) by the [retained multiplier calculation](rigid-longitudinal-multiplier-ward.md). There is no tree \(c'\xi\Lambda\) term in this chiral gauge, so transforming this one-loop coefficient by the linear field normalizations produces no additional first-order term. The normalized antighost coefficient is exactly
\[
 K/2-1+a_V/2=K-\frac{13}{48}=\alpha-\beta .
\]
Independently, in the normalized coordinates the relative \(s_\xi V\) and \(s_\xi D\) corrections are \(\alpha,\beta\). Varying the now tree multiplier term gives \(-t(\alpha-\beta)B'(-p)\bar\xi\not p\Lambda\), because \(i p\cdot s_\xi V\) and \(i s_\xi D\) have opposite signs. Varying the normalized antighost term by \(s_{\rm g}c'=B'\) cancels it. The same check holds after a common one-chiral-ghost rescaling because only the difference \(\alpha-\beta\) enters.

If one chooses \(\xi_H=(1-t\alpha)\xi\), the normalized physical \(\xi V\) part of \(s_\xi\Lambda\) has zero one-loop **difference**: its transverse coefficient is \(\alpha-\alpha\) and its longitudinal B0 term was already removed by the \(D\) shear. The compensating gauge-fermion tail is field-only in this sector; its local bracket with \(O=\Lambda^TC\Lambda/2\) is zero. The optional generator \(\int D^\ddagger(\Lambda^\ddagger)^T\xi\) shifts the \(D,B'\) components but not the \(V\) component of the scalar-source contact at quadratic order. Thus the normalized quadratic bulk/contact difference contributes no \(V_\mu(p)\Lambda(q)\) bracket on this \(O\), even at nonzero insertion momentum \(p+q\), **in this chosen one-chiral-ghost convention**. This does not set either matched ordinary source map to zero, remove the raw cut terms, or fix the physical mixed-chirality supercharge normalization relative to translations.
