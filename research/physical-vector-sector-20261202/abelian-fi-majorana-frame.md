# Abelian one-point normalization and a Majorana evanescent-frame check

These checks supplement the [quadratic matter Ward calculation](matter-quadratic-rigid-ward.md). They do not change its semisimple, fixed-frame graph coefficients.

## The one-edge Fayet–Iliopoulos graph

With the paper's Euclidean \(+gD^a\bar\phi t^a\phi\) vertex, put \(M_D=gD^at^a\). In the complex scalar determinant \(+\hbar\operatorname{Tr}\log(M_0+M_D)\) the term linear in \(D\) is \(+\hbar\operatorname{Tr}(M_0^{-1}M_D)\). For a massless scalar its single original heat edge gives
\[
 \Gamma_{\mathrm{HK}}^{(1)}\big|_{D}
 =\frac{\hbar g}{(4\pi)^2}\operatorname{tr}_R(t^a)
     \left(\frac1{\varepsilon}-\frac1L\right)\int d^4x\,D^a(x).
\]
The Gaussian trace at fixed heat time is \((4\pi t)^{-2}\); there is no real-scalar half and no fermion \(D\Psi\Psi\) vertex. At field degree one no mixed vector–auxiliary contraction creates a second matter determinant graph. A pure gauge or ghost tadpole proportional to a single adjoint structure constant contracts to zero. In massless BMHV the ordinary scalar integral is scaleless. The heat graph therefore requires subtracting the \(1/\varepsilon\) term, and its finite-scale \(-1/L\) term is a flow coefficient, not a choice of the renormalized constant. In the minimal prescription it vanishes at \(L=\infty\). Impose the same renormalized coefficient of \(\int D^a\) by a separately specified Fayet–Iliopoulos normalization. A central \(D^a\) is gauge invariant and its chiral rigid variation is an integrated derivative; its coefficient is not fixed by the two-point Ward identity. The functional has zero canonical bracket with the field-only scalar \(O=\Lambda^TC\Lambda/2\), but a nonzero auxiliary-antifield bracket.

The flavor trace vanishes for semisimple generators. For a flat-space \(U(1)\) theory without a background gravitational anomaly requirement it need not vanish even when the cubic gauge anomaly cancels: \(3,4,5,-6\) have cubic sum zero and linear sum \(6\). This example would fail the mixed gauge–gravitational anomaly constraint if that is also imposed. A gauge-invariant supersymmetric mass pairs nonzero-charge sectors \(q,-q\). The mass matrix pairs their nonzero singular values, so at every positive mass the scalar trace weighted by the heat factor cancels between opposite charges; zero-charge states carry no tadpole. This follows also from the single-edge massive integrand \(\operatorname{tr}_R(t^a e^{-tM^\dagger M})t^{-2}\) in a common flavor frame. Thus one must not use the absence of a one-point term established in the semisimple case as a hypothesis for an arbitrary central factor.

## Do not change the BMHV frame and reset the evanescent pairing in the same step

Write \(T^{ab}=\operatorname{tr}(t^at^b)\) and \(X^{ab}=\operatorname{tr}(t^a(t^b)^T)\) in the original frame. If \(t^a=S^a+iA^a\) for real symmetric \(S^a\) and real skew \(A^a\), then \(T+X=2\operatorname{tr}(S^aS^b)\) and is positive semidefinite on real gauge-generator combinations. Under a Weyl basis change \(t'^a=Ut^aU^\dagger\), take \(E=UU^T\). The same evanescent contraction in the new frame is
\[
 X^{ab}=\operatorname{tr}\big[t'^a E(t'^b)^T E^\dagger\big],
 \qquad E(t'^b)^T E^\dagger=U(t^b)^T U^\dagger .
\]
This follows from \(U^TU^*=I\). In the Majorana variables the change \(UP_L+U^*P_R\) preserves the unit barred kinetic pairing because the barred gamma flips chirality; the hat term instead preserves chirality and carries the transformed pairing. Replacing \(E\) by \(I\) in the new frame need not describe the same BMHV continuation.

For a vectorlike \(U(1)\) pair of charges \(\pm q\), take \(t=\mathrm{diag}(q,-q)\), \(U=2^{-1/2}\left(\begin{smallmatrix}1&1\\i&-i\end{smallmatrix}\right)\). Then \(t'=\left(\begin{smallmatrix}0&-iq\\iq&0\end{smallmatrix}\right)\), \(E=\mathrm{diag}(1,-1)\), and \(E(t')^TE^\dagger=t'\). Thus \(T=X=2q^2\) with the carried pairing even though \(t'\) is antisymmetric. Resetting the form to \(I\) gives \(X=-T\). The raw isotropic BMHV correction \((T+X)/3\) differs by \(4q^2/3\), exactly the change canceled by the corresponding finite quadratic restoring term. This tests frame transport without a change in the restored transverse Hessian and without an uncanceled gauge anomaly.
