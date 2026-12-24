# Ghost and dual-antifield matching with the auxiliary gauge interaction

Pure SYM at rigid ghosts zero, in the full-\(d\) standard gauge for BMHV and the corresponding heat gauge. For this ordinary graph the calculation in fact works at any \(\sigma\) in the covariant family. Use the [C136 shifted gauge action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/dfaef43f11e5554118e33e67ce0a379214d49844/article_current/sec3_action_gauges.tex) and its signed Gaussian rules. Let \(T^a\) be the real skew adjoint coefficient of \(gV^a\) in \(\nabla\); \(\sum_a T^aT^a=-C_A I\). Strip \(g^2 C_A\) from a diagonal ghost kernel. Distinguish the odd gauge ghost \(c\) and antighost \(c'\) from the real even auxiliary \(D\).

The cubic ghost term is \(g(\partial_M c')T^a V_M^a c-i\sigma g c'T^a D^a c\) after ordering \(c'\) on the left. To verify the second sign from the printed action, its relevant term is \(-i\sigma g C^A{}_{BC}c^B D^C c'_A\); moving \(c'_A\) across \(c^B\) supplies a minus and converting \(C^A{}_{BC}D^C\) into \(-(T^a)^A{}_B D^a\) supplies the other minus. With incoming \(c'(-p)\), the vertex kernel is therefore \(-igT^a[p\cdot V^a+\sigma D^a]\). Include the ordinary \(DD\) contact propagator on the same footing as the mixed edges.

In the 1PI open ghost two-point function the internal ghost has momentum \(k\) and the bosonic momentum is \(\ell=p-k\). Consider first \(c'(-p)\) emitting \(V(\ell)\) or \(D(\ell)\), then \(c'(-k)\) emitting the \(-\ell\) boson. The ordered covariances satisfy
\[
 \langle V(\ell)D(-\ell)\rangle=+\sigma\ell\,\mathcal D(\ell),\quad
 \langle D(\ell)V(-\ell)\rangle=-\sigma\ell\,\mathcal D(\ell),\quad
 \langle D(\ell)D(-\ell)\rangle=-\ell^2\mathcal D(\ell).
\]
Here \(\mathcal D=1/\ell^2\) in DR and the regulated ordinary vector scalar factor in heat. The bosonic chain from the two vertices is exactly
\[
 \big[p\cdot k+\sigma^2p\cdot\ell-\sigma^2 k\cdot\ell-\sigma^2\ell^2\big]
          \mathcal D(\ell)
       =(p\cdot k)\mathcal D(\ell).
\]
The cancellation is pointwise in the loop momentum; it uses both mixed orientations and the pole-free auxiliary contact. Since the pure ghost action is quadratic in \(c,c'\), the open line has the Schur-complement sign \(-M_1M_0^{-1}M_1\), where \(M_0=-\partial^2\) and \(M_1\) is the matrix of one bosonic fluctuation. This sign follows by integrating out the two internal odd variables from the Gaussian with the exterior \(c,c'\) held fixed. The two vertex phases and \(\sum_a T^aT^a\) multiply to \(+C_A\). There is no closed ghost-loop minus in an open line and no extra symmetry factor. Thus the ordinary marked-by-exterior-fields graph coefficient is \(-\int p\cdot k\,\mathcal D(p-k)\mathcal D(k)\). By exchanging \(k,p-k\) this is \(-p^2 I_{11}/2\) in DR and \(-p^2\) times half its heat counterpart. No other cubic can emit these exterior ghosts, and no quartic contains them in this gauge.

Subtract the UV poles with the same prescriptions as in [the vector two-point matching](vector-two-point-common-gauge.md). The finite heat-minus-BMHV Hessian coefficient, relative to the ordinary tree \(c'(-p)p^2 c(p)\), is
\[
 \frac{g^2 C_A}{(4\pi)^2}a_c,\qquad
 a_c=\frac12(\gamma_E+1+\log2).
\]
This is the same for all \(\sigma\) in this ordinary two-point sector, not a proof that the full gauge operator transport is \(\sigma\)-independent. A convenient *choice* at this fixed kinetic normalization is to split the correction symmetrically between the two fields, so \(c_{\rm heat}=Z_c c_{\rm DR}\), \(c'_{\rm heat}=Z_c c'_{\rm DR}\), \(Z_c=1-\hbar g^2 C_A a_c/[2(4\pi)^2]\), and each dual BV antifield rescales by \(Z_c^{-1}\). Taking \(B'\) with the same factor as \(c'\) preserves the classical nonminimal pair \(s_0c'=B'\). The transverse and longitudinal gauge-field functions and this ghost two-point function do not by themselves fix the finite BRST vertex or the gauge-fermion completion; those require additional matching.
