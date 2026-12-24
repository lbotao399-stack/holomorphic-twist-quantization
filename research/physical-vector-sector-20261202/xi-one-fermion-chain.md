# Two ordinary gaugino vertices in the physical BMHV scalar-source triangle

Same source, Fourier convention, and Euclidean positive Clifford action as in [the direct cubic-source calculation](xi-one-evanescent.md). Here \(O=\tfrac12\Lambda^T C_d\Lambda\), the rigid supersymmetry ghost is \(\xi\), and external physical fields are \(V_\mu^b(p)\) and \(\Lambda^d(q)\). The following is an off-shell, bridgeless, one-loop contribution at \(\xi g^2\) in pure \(\mathcal N=1\) SYM, from the **quadratic** operator evanescence \(E_O\). The bulk Fierz breaking, renormalization of the source, reduction by equations of motion, and physical \(Q_1\) are separate.

## Wick orientation and color

Write \(r=p+q\). The source's linear curvature vertex is \(-\frac{i}{2}\bar\xi[\gamma^M,\gamma^N]\Lambda^a\partial_M V_N^a\) restricted to at least one hatted index. Take the internal gaugino from the source \(x\) to the ordinary vertex \(y\), which supplies the external physical vector, and then from \(y\) to \(z\), which supplies the external gaugino. The third line is the gauge edge from the source to \(z\). With the covariance oriented \(e^{ik(x-y)}\) and external waves \(e^{ipy}\), \(e^{iqz}\), the two gaugino momenta are \(k,k-p\) and the gauge momentum along \(x\) to \(z\) is \(\ell=r-k\). The source derivative produces \(i\ell_M\) so that the spin source factor is \(E_N(\ell)=\frac12[\gamma^M,\gamma^N]\ell_M\) subject to the hat restriction.

Both ordinary vertices are the gaugino interaction with the same skew Majorana kernel; as in the cubic-source graph, linearization in an independent odd gaugino doubles the half-quadratic mixed term. Equivalently the ordered open chain is the second term with two insertions in the inverse quadratic gaugino kernel. Wick contraction along the open chain has no closed-fermion-loop sign; the unique placement with external \(V\) at \(y\) is counted once. The two action signs \((-g)^2\) and two propagator factors \((-i)^2\) give \(-g^2\). The color product is
\[
 \sum_{a,A}(T^b)^{aA}(T^a)^{Ad}
 =-\sum_{a,A}(T^b)^{aA}(T^A)^{ad}
 =-\operatorname{tr}_{\rm ad}(T^b T^d).
\]
Hence the bare prefactor is \(+g^2\operatorname{tr}_{\rm ad}(T^bT^d)\), times \(\bar\xi[\,\cdot\,]\Lambda^d\) and the integral with denominator \(k^2(k-p)^2(k-r)^2\). There is no extra cyclic-orientation factor: the source end, external-vector ordinary vertex, and external-gaugino ordinary vertex are distinguished.

## Evanescent numerator and exact finite coefficient

Put \(n=d-4=-2\epsilon\), \(X=\bar{\not k}\), \(Y=\overline{\not k-\not p}\), \(H=\hat{\not k}\), \(\mathcal L=\bar{\not r}-X\), \(B=\bar\gamma_\mu\), and \(h^2=\hat k^2\). The two cases of the source are
\[
 E_N=\bar\gamma_N H\quad(N\ {\rm physical}),\qquad
 E_m=\mathcal L\hat\gamma_m-H\hat\gamma_m+\hat k_m\quad(m\ {\rm hat}).
\]
The exact ordered numerator is \(\sum_N E_N(X+H)B(Y+H)\gamma_N\). Its hat-even part is
\[
  -n\mathcal L X B Y+n h^2\mathcal L B
       +h^2\{4(k_\mu+(k-p)_\mu)I+(n-1)(BY+XB)\}.
\]
For \(N\) physical the two surviving pairings give \(4h^2[k_\mu+(k-p)_\mu]I\), using \(\sum_N\bar\gamma_N\bar\gamma_\alpha\bar\gamma_\beta\bar\gamma_N=4\delta_{\alpha\beta}I\). The mixed hat source \(\mathcal L\hat\gamma_m\) gives the terms \(-n\mathcal L X B Y+n h^2\mathcal L B\). The all-hat source adds \( (n-1)h^2(BY+XB)\), using \(\sum_m(-H\hat\gamma_m+\hat k_m)H\hat\gamma_m=(n-1)h^2 I\). Odd terms integrate to zero.

Use simplex \(x_0+x_1+x_2=1\), \(\mathbf u=x_1p+x_2r\), shift \(k=K+\mathbf u\), and define \(A=\not{\mathbf u}\), \(C=\not{\mathbf u-\mathbf p}\), \(D=\not{\mathbf r-\mathbf u}\), referring here to matrices, not the auxiliary field. Internal denominators have generic nonexceptional \(p^2,q^2,r^2>0\). Terms \(nh^2\) are quadratic in the evanescent dimension after angular integration and vanish against the simple pole. Terms with fewer than two loop powers are UV finite and multiplied by an evanescent factor. The logarithmic term in \((D-\bar{\not K})(A+\bar{\not K})B(C+\bar{\not K})\) has angular coefficient \(-DB/2-BC-u_\mu I\) multiplying \(\bar K^2\). The bare logarithmic radial integrals, including the simplex parametrization but before integrating the simplex coordinates, have \(\bar K^2\) coefficient \(2\Gamma(\epsilon)\) and \(\hat K^2\) coefficient \(-\epsilon\Gamma(\epsilon)\), each with the common \((4\pi)^{-2}(4\pi\mu^2)^\epsilon\Delta^{-\epsilon}\). Therefore the finite local integrand on the simplex in units \((4\pi)^{-2}\) is
\[
  -2 D B-3 BC+AB+(4p_\mu-12u_\mu)I .
\]
Its simplex mean uses \(\langle \mathbf u\rangle=(p+r)/3\) and simplex area \(1/2\) in the coordinate measure \(dx_1 dx_2\). Integration yields the physical vector-index polynomial
\[
 \boxed{\frac{g^2\operatorname{tr}_{\rm ad}(T^bT^d)}{(4\pi)^2}\,
 \bar\xi\left[\frac12\,\bar\gamma_\mu\not p-(2p_\mu+3q_\mu)I\right]\Lambda^d.}
\]
This individual raw term is finite, depends on both physical external momenta, and does not follow by covariantizing the prior cubic-source result.

The replay checks the exact Clifford numerator at 768 split basis fixtures, all 32 coefficients of the local linear momentum tensor, and nine adjoint color fixtures. Run `node replay-fermion-chain.js`.
