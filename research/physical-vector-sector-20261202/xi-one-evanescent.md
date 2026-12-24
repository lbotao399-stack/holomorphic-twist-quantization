# A nonzero unprojected BMHV source Ward graph linear in the physical SUSY ghost

Input [holomorphic-twist-quantization e1c7e80](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14). Work in the current manuscript's pure \(\mathcal N=1\) real-adjoint Majorana, positive Clifford, \(\exp(-S_d/\hbar)\) convention. This is a genuine \(\xi^1 g^2\), one-loop, bridgeless **operator Ward** term in the original untwisted action, not the bulk SUSY defect or the sum of all one-loop terms. No auxiliary line, antifield, matter multiplet or polarization restriction is used.

## Source and the actual evanescent SUSY variation

Choose the gauge-invariant scalar Majorana bilinear \(O_d=\tfrac12\sum_a\Lambda^{aT}C_d\Lambda^a\). It is the local source in the manuscript's right-source convention. Use the current [four-dimensional spinor conventions](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/appendix_conventions.tex#L26-L27) and [covariant BMHV action, lines 542–553](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L542-L553). In particular \(D_0=i\slashed k\), \(\bar\xi=\xi^T C_d\), \(S^{MN}=-i[\gamma^M,\gamma^N]/4\), \(C_d^T=-C_d\), \((C_d\gamma^M)^T=C_d\gamma^M\), \(s_\xi\Lambda=-S^{MN}\xi F_{MN}+\gamma_5\xi D\), and \(\nabla=\partial+gT^a V^a\) with \(T^a\) the manuscript's real skew adjoint covariant-derivative matrices. Let \(P_d\) be the continuation of the four-dimensional output with only barred curvature component indices. Define \(E_O=\{S_d,O_d\}_d-P_d\).

The ghost \(\xi\) is even and \(s_\xi\Lambda\) is even. The two Leibniz terms in \(s_\xi O\) therefore add, not cancel. Since \((S^{MN})^T C_d=-C_d S^{MN}\), the curvature part is \(+\sum_a\bar\xi S^{MN}\Lambda^a F_{MN}^a\). Hence the exact mixed-sector operator difference is
\[
 E_O^{\rm mixed}=-i\sum_a \bar\xi\,\bar\gamma^\mu\hat\gamma^m\Lambda^a F^a_{\mu m}.
\]
The two mixed index orders give the factor two canceling the \(1/2\) in \(S^{\mu m}=-i\bar\gamma^\mu\hat\gamma^m/2\). There is also an all-hat curvature term in \(E_O\); it is not used here. The \(D\) term is identical before/after the physical continuation and cancels in \(E_O\). In \(F_{\mu m}\) choose its nonlinear term \(+g(T^b)^{ac}V_\mu^b\hat V_m^c\). This is the source operator's mixed-hat evanescent SUSY vertex, not \(\Delta_0\), which occurs in a distinct insertion \(-\hbar^{-1}\Delta_0 O\) in the [pinned one-loop Ward formula, lines 226–235](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec3_dr_oneloop.tex#L226-L235).

## One ordered Wick graph and its momentum integral

Take the external physical vector \(V_\mu^b(p)\) from this source vertex and the external physical gaugino \(\Lambda^d(q)\) from an ordinary gaugino-gluon vertex. Their momenta and the source momentum \(-p-q\) have no hat components. The external spinors have the common pinned hat frame \(s_0^T\hat C s_0=1\). Neither the external vector index nor its polarization is projected. Contract the remaining hat gauge and gaugino lines from the same two vertices; this is a bubble with two parallel lines and no separating bridge. For an internal gaugino \(\psi\), the ordinary vertex linear in the external gaugino in the expansion of \(e^{-S_d}\) is \(-g(\psi^A)^T C_d\hat\gamma^n(T^{c'})^{Ad}\Lambda^d\hat V_n^{c'}\); this follows by splitting the quadratic kernel \(A=(C_d\hat\gamma^n)\otimes T^{c'}\). Its spin factor is symmetric and its color factor skew, so \(A^T=-A\) and \(\tfrac12(\psi^TA\Lambda+\Lambda^TA\psi)=\psi^TA\Lambda\) in odd variables. The source gaugino sits to the left of this \(\psi^T\) and the uncontracted external gaugino remains on the right. Thus the Wick contraction introduces no extra sign. Use the gauge covariance \(\delta_{mn}\delta^{cc'}/\ell^2\) and fermion covariance \(-i\slashed k C_d^{-1}\delta^{aA}/k^2\) with \(\langle\psi(x)\psi^T(y)\rangle\) Fourier-factor \(e^{ik(x-y)}\). The phases multiply \((-ig)(-g)(-i)=+g^2\), \(C_d^{-1}C_d=I\), and the color is
\[
 {\cal C}_{bd}=\sum_{a,c}(T^b)^{ac}(T^c)^{ad}
       =\operatorname{tr}_{\rm ad}(T^bT^d)=-C_A\delta^{bd}
\]
in a compact orthonormal simple-factor basis. For an abelian factor the graph vanishes. The ordinary vertex at \(y\) enforces \(k+\ell=q\), not \(p\). The coefficient multiplying the external fields, with the overall one-loop \(\hbar\) stripped, is exactly
\[
 g^2{\cal C}_{bd}\mu^{2\epsilon}
 \int\frac{d^d k}{(2\pi)^d}\,
 \frac{\bar\xi\,\bar\gamma_\mu\big(\sum_{m}\hat\gamma^m\slashed k\hat\gamma_m\big)\Lambda^d}
      {k^2(q-k)^2}.
\]
Writing \(n_\wedge=d-4=-2\epsilon\), the Clifford sum is
\(-n_\wedge\bar{\slashed k}+(2-n_\wedge)\hat{\slashed k}\). The hat-linear term integrates to zero by oddness (and its common physical-frame contraction vanishes). Pairing \(k\) with \(q-k\) on the remaining integral gives the exact factor \(\slashed q/2\). For generic Euclidean \(q^2>0\) the scalar bubble is IR finite and equals
\[
 \frac{(4\pi\mu^2)^\epsilon\Gamma(\epsilon)}{(4\pi)^2}
 \int_0^1dx\,[x(1-x)q^2]^{-\epsilon}.
\]
Thus the bare graph has no \(1/\epsilon\) after the hat contraction but has the finite local value
\[
 \boxed{\frac{g^2\,\operatorname{tr}_{\rm ad}(T^bT^d)}{(4\pi)^2}
             \bar\xi\,\bar\gamma_\mu\slashed q\,\Lambda^d } .
\]
The sign is for the \(+E_O\) term in the current manuscript. Example: take \(q\) along the declared \(\mu\) axis, so \(\bar\gamma_\mu\slashed q=q_\mu I\), choose complementary physical spinors with \(\bar\xi\Lambda\ne0\), and take \(b=d\) a nonabelian generator. The term is then nonzero.

The graph is an off-shell source-contact contribution and can vanish after the free fermion equation of motion is imposed. Other mixed/hat \(E_O\) graphs, the source-inserted bulk \(\Delta_0\) term and the prescribed finite local counterterms are not included and may change or cancel this tensor. No full \(s_1 O\), BRST-class \(Q_1\), general chiral matter continuation, or anomaly coefficient is inferred.

## Coverage ledger for this same \(\xi^1g^2\) two-field source channel

- Direct \(E_O\) quadratic terms (linear mixed or all-hat curvature) can attach to one quartic bulk vertex or two cubic vertices by one-loop counting. For this source and a bridgeless graph the single quartic must accept the source gaugino; the pure gauge ordinary quartic contains no gaugino, so that topology is absent here. The two-cubic cases are not evaluated.
- Direct \(E_O\) cubic terms (nonlinear mixed or all-hat curvature) attach to one ordinary cubic vertex. For a gaugino–gluon vertex, the bridgeless assignment has external \(\Lambda\) on that vertex and external barred \(V\) on the source, exactly the bubble above. With an ordinary three-gluon vertex the external \(\Lambda\) is instead on the source. A mixed internal barred/hat vector pair gives only a single hat loop momentum (all external momenta are barred), so that graph is odd and integrates to zero. An all-hat internal pair gives \(\hat g_{mn}\) from the three-gluon vertex which kills the source's antisymmetric \(S^{mn}\). The ghost cubic cannot supply two such vector slots. Thus the direct cubic-source sector of this specific \(V\Lambda\) output is accounted for; this does not cover the quadratic-source, bulk-defect or counterterm sectors.
- The bulk-defect channel is \(-\hbar^{-1}[\Delta_{\xi}\otimes O]\). At this order, the Fierz-evanescent cubic gaugino defect and this bilinear source encounter an ordinary cubic gaugino–gluon vertex in a distinct bridgeless triangle; the relevant external gaugino can leave the defect and the vector the ordinary vertex. Its Wick/Fierz sum is not included.
- The local terms \(\{\delta S_1,O\}+s_0 O_1-(s_0O)_1\) are separately determined by the original source normalization and Ward prescription. No finite renormalization choice or cancellation with this graph has been assumed.

Run `node replay-xi-one.js` to check six exact heat square moments and 465 integer Clifford contractions. The two regulator files use different original off-shell insertions and make no cross-regulator equality claim for the graphs individually.
