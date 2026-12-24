# Nonlinear scalar descendant: the companion mixed vector–gaugino triangle

Use the [two-vector nonlinear source channel and census](nonlinear-scalar-two-vector-majorana-triangle.md). This computes family 1, in which an exterior vector is on the cubic marked curvature source, and the ordinary vertices are \(V^3\) and \(V\Lambda\Lambda\). Its two vector edges and one fermion edge distinguish it from the two-fermion graph. Let \(B=\bar\gamma_\mu,E=\bar\gamma_\nu\), and \(b,\mu\) label the exterior vector at the source; \(c,\nu\) labels the exterior vector on \(V^3\), with momentum \(s\). Define \(\mathcal C_{bcd}=\operatorname{tr}_{\rm ad}(T^bT^cT^d)\) with \((T^b)^{ae}=-f_{abe}\).

Use the oriented gaugino covariance carrying \(k\) from the ordinary \(V\Lambda\Lambda\) vertex at \(z\) to the source \(x\). The vector segment from the ordinary \(V^3\) vertex \(y\) to \(x\) carries \(\ell=s+q-k\); the difference \(\ell-s\) flows into \(y\) from \(z\). Thus the three momenta into \(y\) are \((-\ell,\ell-s,s)\) in slots \(n,m,\nu\), and the standard Wick vertex is \(-ig f_{ehc}W_{nm\nu}\) with
\[
 W_{nm\nu}=\delta_{nm}(s-2\ell)_\nu
       +\delta_{m\nu}(\ell-2s)_n+\delta_{\nu n}(s+\ell)_m .
\]
At the zeroth UV jet, \(\ell=-k\) and this becomes \(2k_\nu\delta_{nm}-k_n\delta_{m\nu}-k_m\delta_{\nu n}\). The rooted gaugino segment to \(z\) is \(+ig\not k\gamma_m T^h\). The two indistinguishable choices of exterior slot at the marked source give \(2g S^{\mu n}T^b\). The associated cubic vertices are distinct and all three edges have different endpoint pairs. The color sum is
\[
 \sum_{a,e,h}(T^b)^{ae}(T^h)^{ad} f_{ehc}
   =-\operatorname{tr}_{\rm ad}(T^b T^d T^c)
   =\mathcal C_{bcd}.
\]
In the first equality use \(f_{ehc}=(T^c)^{eh}\), \((T^h)^{ad}=-(T^d)^{ah}\), and skewness. Combining both Wick phases with \(S^{\mu n}=-i[B,\gamma_n]/4\) leaves \(-i g^3\mathcal C_{bcd}\) times the half commutator chain contracted against \(W\).

Put \(A=\not k\). The three terms of the angular tensor \(\langle\frac12[B,\gamma_n]A\gamma_m W_{nm\nu}\rangle/k^2\) are, in order,
\[
 \frac{2}{d}\big[(3-d)BE-2\delta_{\mu\nu}I\big],
 \qquad -\frac{d-1}{d}BE,\qquad -\frac12[B,E].
\]
They follow from \(\langle k_\mu k_\nu\rangle=k^2\delta_{\mu\nu}/d\) and the two full-dimensional Clifford contractions in the previous family. The symmetric term drops out against the assignment with the exterior vectors exchanged. Using the reversed color trace for that assignment, the complete tensor multiplying the logarithmic radial jet of this family is
\[
 i g^3 \mathcal C_{bcd}\, U_{\rm mix}(d)\,\bar\xi[B,E]\Lambda^d,\qquad
 U_{\rm mix}(d)=4-\frac7d .
\]
In particular its pole residue is \(9/4\); its \(d=4-2\eta\) numerator is \(9/4-(7/8)\eta+O(\eta^2)\).

At finite \(L\) the scalar jet is \((4\pi)^{-2}[\log(L\mu^2)-\log8]\) times \(U_{\rm mix}(4)\), with all three original profiles retained. At \(L=\infty\) use nonexceptional momenta and the same infrared-masked zeroth-jet subtraction as for the two-fermion family. The finite heat-minus-full-BMHV coefficient, in units \(i g^3\mathcal C_{bcd}\bar\xi[B,E]\Lambda^d/(4\pi)^2\), is
\[
 \boxed{\frac78-\frac94(\gamma_E+1+\log3)} .
\]
This is an ordinary descendant graph, not the canonical class-(a) cut. The two additional cubic-descendant families have the exterior gaugino at the marked curvature vertex and remain separate. No polarization or color commutator has been set to zero.
