# Transverse rigid Ward projection: corrected ghost–auxiliary bulk sign

Pure SYM at \(\xi^1 g^2\), common standard gauge in both BMHV and Costello, and the source-free 1PI difference at \(L=\infty\). Work at fixed classical BV coordinates, before any field rescaling. Let \(\mathfrak c=g^2 C_A/(4\pi)^2\), \(K=\gamma_E+1+\log2\), \(c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)=-C_A\delta_{bd}\), and \(B=\bar\gamma_\mu,\ P=\not p\). Take nonzero physical \(p\) and ultimately \(p\cdot V(p)=0\). This note **supersedes the sign of ordinary bulk graph B0** in the earlier source-pair notes; no sign is inferred for the distinct dressed marked cut B.

## Recompute B0 before taking the bracket with the scalar source

Use the shifted Gaussian directly. The ordinary gauge variation at the gaugino antifield is \(+g(T^h)^{ad}c^h\Lambda_i^d\Lambda_{ai}^\ddagger\), where the exterior \(\Lambda^\ddagger\) is even. To write it as \(\alpha_h c^h\), move \(c^h\) through the odd \(\Lambda^d\), giving \(\alpha_h=-g\Lambda_{ai}^\ddagger (T^h)^{ad}\Lambda_i^d\). The nonlinear rigid auxiliary term becomes \(c'_h\beta^h\) on the shifted interior end \(D^\ddagger=-ic'\):
\[
 \beta^h=+ig (T^b)^{hf}V_\mu^b\,\bar\xi B\Lambda^f .
\]
The sign here includes moving \(c'\) left of the odd gaugino. For \(c'M_0c+\alpha c+c'\beta\), completing the ordered odd square gives the action term \(-\alpha M_0^{-1}\beta\). This is not a closed ghost-loop minus and requires no identical-line symmetry factor.

Contract the two fermions in their retained order \(\Lambda_i^d(y)\Lambda_j^f(z)\), with propagator \(-i(\not kC_d^{-1})_{ij}\delta^{df}\). With \(\Lambda^\ddagger(-p)\) at \(y\), \(V(p)\) at \(z\), the fermion and ghost momenta entering \(y\) satisfy \(k+\ell=p\). Before the spin contraction the two phases multiply to \(+1\), and the color sum is
\[
 \sum_{h,d}(T^h)^{ad}(T^b)^{hd}=c_{ba}.
\]
In fact with \(T^h_{ad}=f_{ahd}\) this is \(-\sum_{h,d}f_{ahd} f_{bhd}\), and simultaneous sign reversal of the two adjoint vertices leaves it unchanged. Since \((C_dB)^T=C_dB\) and \(C_d^T=-C_d\), \(C_d^{-1}(\bar\xi B)^T=B\xi\). The left-ordered action coefficient is therefore \(+g^2c_{ba}\Lambda_a^\ddagger \not k B\xi\,V_\mu^b\), times the two scalar edge factors. The even gaugino antifield gives the transformation with this sign. In the bracket with \(O=\Lambda^TC_d\Lambda/2\), transposing the two ordered gammas yields \(+\bar\xi B\not k\Lambda\), not its negative. Symmetric integration gives the corrected ordinary B0 result
\[
 \{S_{1,B0},O\}_{\xi V\Lambda}
   =+\frac12\,g^2c_{bd}\,\bar\xi BP\Lambda^d\,I_{11}(p).
\]
Both original edge profiles are symmetric in the two regulators. This is independently derived from the source-free action; a replacement of a marked cut by a local bracket has not been used. The \(\not k\) hat piece averages to zero for physical exterior \(p\); the graph has no additional evanescent trace. The corrected finite heat-minus-BMHV B0 coefficient is thus \(-g^2c_{bd}K\,\bar\xi BP\Lambda^d/[2(4\pi)^2]\).

## Pole and finite transverse sums

The ordinary A0 two-vector bubble is unaffected. It gives \(-3[B,P]/4\) relative to \(g^2c_{bd} I_{11}\); B0 now gives \(+BP/2\). On a transverse exterior vector, \(BP=[B,P]/2\) after contracting with \(V\). Hence their sum is \(-[B,P]/2\) relative to \(g^2c_{bd} I_{11}\). The tree linear-curvature bracket is \(-[B,P]/2\) in the same spin normalization. Putting \(c_{bd}=-C_A\delta_{bd}\), the **bare** transverse relative coefficient for the transformation of the gaugino is \(-g^2 C_A I_{11}\). The sign is independently checked by the source-free Ward pole: the pole residues of the transverse vector Hessian, vector-antifield transformation, gaugino Hessian and gaugino-antifield transformation are respectively \((-1,+1,+1,-1)\) in units of \(\mathfrak c\). The tree gauge and gaugino variations are opposite on this transverse quadratic projection, so \(-1+1-1-(-1)=0\). With the earlier B0 sign this pole check failed.

The two-edge heat-minus-BMHV scalar bubble is \(-K/(4\pi)^2\). Since neither A0 nor B0 has an additional dimension factor in this transverse projection, their independently calculated finite coefficient is \(b_{\rm graphs}=+K\) relative to the tree gaugino transformation in units of \(\mathfrak c\). The transverse vector Hessian difference is \(K+35/24\), the vector-antifield difference is \(-K\), and the gaugino Hessian difference is \(1-K\). Mixed auxiliary and longitudinal terms have zero transverse projection. Thus the remaining local Ward difference, divided by the tree variation of the transverse vector kinetic term, is
\[
 (K+35/24)-K-(1-K)-b_{\rm graphs}=\frac{11}{24}.
\]
At this fixed coordinate and kinetic normalization, holding the vector-antifield transformation fixed, the projection can be restored by a \(+\frac{11}{24}\mathfrak c\) relative finite correction to the **linear-curvature** gaugino-antifield term. Equivalently the identity fixes only the difference of two relative transformation counterterms if both antifield terms may change. This is a determined transverse *projection*, not a claim that the displayed term alone restores longitudinal terms, higher field degree, or the rigid algebra. There is no need to use a composite divergence to fit this residual.

The differentiated Slavnov–Taylor identity of [Hollik and Stöckinger, §3.2, equations (22)–(29)](https://arxiv.org/pdf/hep-ph/0103009#page=5) provides a structural check: the single-ghost transverse identity constrains the difference of the two transformation counterterms, and an additional two-rigid-ghost identity checks their sum once translations are normalized. Their gauge and scheme are not the present comparison, so their numerical finite counterterms are not imported. This remaining algebra test requires the opposite-chirality ghost, rather than only the nilpotent chiral restriction.

The [longitudinal and multiplier Ward projections](rigid-longitudinal-multiplier-ward.md) give distinct cancellations, and the [marked cut replay](scalar-cut-prescription-conversion.md) keeps the original marked B sign.
