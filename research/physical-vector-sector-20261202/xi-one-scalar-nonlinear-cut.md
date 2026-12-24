# The same-scalar-source literal heat-kernel cut with a nonlinear gaugino antifield

Input [holomorphic-twist-quantization e1c7e80](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14). Keep the same untwisted source \(O=\frac12\sum_a\Lambda^{aT}C\Lambda^a\) and the same unprojected \(\xi^1 g^2 V_\mu^b(p)\Lambda^d(q)\) output as the BMHV calculations. This is one **literal class-(a)** cut in the commuting covariant standard heat-kernel gauge, not an auxiliary-\(D\) source, a BMHV insertion, or their matching. All vector and spinor indices are unrestricted. The current manuscript conventions are positive Euclidean Clifford, \(\exp(-S/\hbar)\), \(S^{MN}=-i[\gamma^M,\gamma^N]/4\), \(T^b{}^{ac}=-f_{abc}\), and the flipped BV bracket.

## 1. Fixed path, vertices, and oriented cut

Take one source leg bare. The other gaugino leg follows an ordinary gaugino propagator to an ordinary gaugino–gluon vertex carrying the external gaugino \(\Lambda^d(q)\); from its vector slot the path follows an ordinary gauge propagator to the nonlinear \(\Lambda^\ddagger \xi[V,V]\) vertex carrying the external \(V_\mu^b(p)\). Its \(\Lambda^\ddagger\) end closes against the bare source gaugino through \(K_L\). This is the \(-\Delta_{\widetilde K_L}O\) term with the Hessian of \(O\) and two first tree derivatives in the [dressed-cut identity](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/stage29/report/counterterm_independence.tex#L24-L42). For that identity take the chosen chiral \(\xi\) and the commuting gauge \(\sigma=1\), by the [pinned commutator, lines 344–355](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec3_action_gauges.tex#L344-L355). This path uses only the \(VV\) and gaugino propagator blocks, unchanged from Lorenz \(\sigma=0\) by the [covariant atlas, lines 465–475](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec3_action_gauges.tex#L465-L475); equality of these blocks does not prove the full commuting identity at \(\sigma=0\). The gauge fermion does not shift the gaugino antifield. The ordinary covariance has \(P_{\Lambda,V}=P_{\Lambda,\Lambda^\ddagger}=0\), so one cannot start a gaugino branch at the nonlinear vertex or put one of these two vertices on each source leg.

Write \(\theta_{aI}=\Lambda^\ddagger_{aI}\), even, and denote the ordinary internal gaugino by \(\psi\). The spin-color kernel \(A_\rho^c=(C\gamma_\rho)\otimes T^c\) is skew because \(C\gamma_\rho\) is symmetric and \(T^c\) skew. Thus linearizing the ordinary gaugino quadratic between \(\psi\) and \(\Lambda^d\) gives exactly \(g\,\psi^T C\gamma^\rho T^c\Lambda V_\rho^c\): the two odd cross terms in the action cancel the half. In the [current SUSY antifield action, line 549](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L545-L551), differentiating the nonlinear curvature term with one \(V_\mu^b\) external gives the internal-vector source
\[
 (j_V)^{c}_\rho=-2g(S^{\mu\rho}\xi)_I(T^b)^{ac}\theta_{aI} V_\mu^b .
\]
The factor 2 comes from the two placements of the external vector: \(S^{\rho\mu}=-S^{\mu\rho}\) and \((T^c)^{ab}=-(T^b)^{ac}\) give the same sign. In the \(e^{-S}\) rooted mean, these two successive vertices give \(+P_\Lambda\,(g C\gamma^\rho T^c\Lambda)\, P_V\,j_V\), the product of the two minus tree shifts. Its \(D_0^{-1}(k)=-i\slashed k/k^2\) phase combines with \(-2g\) to give \(+2ig^2\); \(C^{-1}\) on the propagator cancels \(C\) in the ordinary quadratic.

Call the odd coefficient of \(\theta_{aI}\) in this dressed gaugino \(B_{jI}\). In \(O(\Lambda+B\theta)\), its term linear in \(B\) is \(\Lambda^T C B\theta\): the two placements of the dressed source leg add and the source half disappears. The even antifield \(\theta\) commutes with both odd factors. On this fixed cross term the fermionic coordinate convention in [the signed BV kernel](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/stage22/split-wick-rules.tex#L58-L68) gives \(\Delta_L=+\partial_\theta\partial_\Lambda\). Acting only on the selected source ends, \(-\Delta_{\widetilde K_L}O\) therefore inserts \(-C_{Ij}B_{jI}\) multiplied by the scalar heat factor. Since \((S^{\mu\rho}\xi)^T C=-\bar\xi S^{\mu\rho}\), the two signs give \(+2i g^2\bar\xi S^{\mu\rho}\slashed k\gamma_\rho\Lambda\). There is no additional factor or canceling reverse orientation. The color sum is \({\cal C}_{bd}=\sum_{a,c}(T^b)^{ac}(T^c)^{ad}=\tr_{\rm ad}(T^bT^d)\). The exact ordered numerator after stripping \(g^2{\cal C}_{bd}\) is
\[
 \bar\xi\left(\tfrac12\sum_{\rho=1}^4[\gamma_\mu,\gamma_\rho]\slashed k\gamma_\rho\right)\Lambda
     =-\bar\xi(\gamma_\mu\slashed k+2k_\mu I)\Lambda .
\]
The equality follows from \(\sum_\rho\gamma_\rho\slashed k\gamma_\rho=-2\slashed k\) and \(\sum_\rho\gamma_\rho\gamma_\mu\slashed k\gamma_\rho=4k_\mu I\). This cut is not zero, for instance for \(k\) parallel \(\mu\) and a spinor pair with \(\bar\xi\Lambda\ne0\).

## 2. Exact finite scale and local UV limit

Put the source at \(x\), ordinary vertex at \(y\), nonlinear antifield vertex at \(z\). Use the three Fourier factors \(e^{ik(x-y)}\), \(e^{i(k-q)(y-z)}\), \(e^{i(r-k)(x-z)}\), where \(r=p+q\). The ordinary denominators are \(k^2,(k-q)^2\), and the cut factor is \(e^{-L(k-r)^2}\). Set \(T=t_0+t_1+L\), \(a=(t_1q+Lr)/T\), and \(\Delta=(t_1q^2+Lr^2)/T-a^2\). Exact Gaussian integration makes \(k\) equal to its shift \(a\) in this linear numerator. Thus the full selected coefficient at ordinary cutoff \(\varepsilon\), with one-loop \(\hbar\) stripped, is
\[
 -\frac{g^2{\cal C}_{bd}}{(4\pi)^2}\,
 \bar\xi\!\int_\varepsilon^L\!dt_0\int_\varepsilon^L\!dt_1\;
       T^{-2}e^{-T\Delta}(\gamma_\mu\slashed a+2a_\mu I)\Lambda^d .
\]
At fixed \(L>0\), \(T\ge L\) makes \(\varepsilon\downarrow0\) finite. Scale \(t_i=L u_i\) and write \(U=1+u_0+u_1\). Then \(a=b p+c q\) with \(b=1/U,c=(1+u_1)/U\). On the unit square, \(\int U^{-2}=\log(4/3)\), \(\int U^{-2}b=1/6\), and \(\int U^{-2}c=\log(4/3)/2+1/12\) by exchanging \(u_0,u_1\). At fixed external momenta the remainder is \(O(L)\), with no power or logarithmic divergence. The finite UV polynomial is therefore
\[
 \boxed{-\frac{g^2 {\cal C}_{bd}}{(4\pi)^2}\,
   \bar\xi\,[\gamma_\mu(J_b\slashed p+J_c\slashed q)
                   +2(J_b p_\mu+J_c q_\mu)I]\Lambda^d,\quad
 J_b=\tfrac16,\quad J_c=\tfrac12\log(4/3)+\tfrac1{12}.}
\]
No equality of a single raw heat cut with an evanescent DR Wick graph follows. Other same-source paths, bulk/contact counterparts and finite source normalization still enter the physical source identity.

Run `node replay-scalar-nonlinear-cut.js` for the exact spin, Grassmann and color controls.
