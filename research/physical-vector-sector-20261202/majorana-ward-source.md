# One original unprojected Majorana Ward source in DR and finite-scale BV

Base [holomorphic-twist-quantization e1c7e80](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14). This is the \(\xi^0\) total-BV source channel (equations-of-motion/field-rescaling sector), not physical \(\xi^1\) \(Q_1\) on BRST cohomology. It is an explicit check beyond the ordinary source-free box. Work in pure \(\mathcal N=1\) SYM and the pinned positive Clifford, \(\exp(-S/\hbar)\) convention. The gaugino is Majorana in the real adjoint representation. All vector indices, Fourier momenta \(p,q\), and insertion momentum \(-p-q\) are physical, arbitrary off shell.

## 1. Source and regularized insertion

Use the local odd source \(O=-\frac12\sum_{a,\alpha}\Lambda^{\ddagger\,a}_\alpha \Lambda^a_\alpha\), with the complete \(d\)-spin sum in BMHV. In [the pinned antibracket, lines 81–85](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L81-L85), the even fermionic action obeys \(\delta_r S/\delta\Lambda=-\delta_lS/\delta\Lambda\). At zero antifields, the ordering of two odd factors gives \(\{S,O\}=\frac12\Lambda\,\delta_l S/\delta\Lambda\), the ordinary Majorana kinetic density. In the same [covariant BMHV action, lines 542–553](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L542-L553), the unprojected evanescent variation is therefore
\[
 E_O=\{S_d,O_d\}-(\{S_4,O_4\})_d
    =\tfrac12\Lambda^T C_d\hat{\slashed\nabla}\Lambda.
\]
The right-side source momentum has \(\hat p=\hat q=0\); a symmetrized insertion has the same \(\hat k\) on both sides. There is no source-\(\hat V\) vertex with these two external barred vectors. At zero rigid ghosts \(\Delta_0=0\) in the pinned real-adjoint BRST theory; this does not remove the operator's own \(E_O\) or finite source normalization freedom.

## 2. Ordered BMHV source triangle

Use a commuting bookkeeper \(J\) for the even \(E_O\) insertion. In \(-\frac12\operatorname{Tr}\log D\) it replaces a vertex by \(i\hat{\not k}J\) with the same Majorana quadratic normalization as \(D\). Let \(q_0=0,q_1=p,q_2=p+q\), \(P_i=\overline{\not k+\not q_i}\), \(H=\hat{\not k}\), \(h^2=\hat k^2\), and \(B_\mu=\bar\gamma_\mu\). The denominator of the ordered triangle is \(\prod_i (k+q_i)^2\). From the trace \(H(P_0+H)B_\mu(P_1+H)B_\nu(P_2+H)\), odd hat terms vanish. The exact numerator is
\[
 h^2\operatorname{tr}[B_\mu P_1 B_\nu P_2 + P_0B_\mu B_\nu P_2
                        + P_0B_\mu P_1 B_\nu]
                 -h^4\operatorname{tr}(B_\mu B_\nu).
\]
The three mixed terms have positive sign from \(0,2,4\) barred crossings; the last has one negative crossing. Complete the square using \(a_i=q_i-\sum x_iq_i\), \(\Delta=\sum x_iq_i^2-(\sum x_iq_i)^2\), \(x\in\Delta_2\). In the \(h^2\) term the \(\bar\ell^2\) coefficients cancel as \((-2+4-2)\delta_{\mu\nu}\bar\ell^2\); the linear coefficients integrate to zero. Denote its remaining trace with \(P_i=\not a_i\) by \(S_{\mu\nu}(a)\). The mixed Gaussian factor is \(-\epsilon/T\), the four-hat factor \((-\epsilon)(1-\epsilon)/T^2\). Thus the unexpanded reduced triangle after moments is
\[
 \frac{(4\pi\mu^2)^\epsilon}{(4\pi)^2}\int_{\Delta_2}\!d^2x\,
 \big[(-\epsilon)\Gamma(\epsilon)\Delta^{-\epsilon}S_{\mu\nu}
  -4\delta_{\mu\nu}(-\epsilon)(1-\epsilon)\Gamma(\epsilon-1)\Delta^{1-\epsilon}\big].
\]
The UV pole multiplied by the hat dimension has finite limit \(-\int(S_{\mu\nu}+4\delta_{\mu\nu}\Delta)/(4\pi)^2\), not zero. Let \(A=\sum_iq_i\) and \(B=\sum_iq_iq_i^T\). Exact simplex moments are \(24\int a_i a_j^T=12q_iq_j^T-4(q_iA^T+Aq_j^T)+AA^T+B\) and \(24\int\Delta=3\operatorname{tr}B-A^2\). Inserting these yields the full ordered reduced value
\[
  \frac{4}{3(4\pi)^2}\big(p\cdot q\,\delta_{\mu\nu}-q_\mu p_\nu\big).
\]
The cubic coefficient of \(-\tfrac12\Tr\log\), the three positions of \(J\) per cyclic order, and \(i(-i)^3=-1\) give \(+g^2\tr_{\rm ad}(T^aT^b)/2\) per order. The other order gives the same transverse tensor and color trace. At \(q=-p\), independently rescaling the loop hats in \(D_t=\bar D+(1+t)\hat D\) shows this coefficient equals \(2\epsilon\) times the ordinary Majorana vacuum-polarization pole, whose \(S_{\rm eff}\) coefficient is \(-2g^2\tr_{\rm ad}(T^aT^b)(p^2\delta_{\mu\nu}-p_\mu p_\nu)/[3(4\pi)^2\epsilon]\).

## 3. Literal finite-scale heat-kernel source cut

Use the [Lorenz–Feynman gauge covariance](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec4_costello_primer.tex#L37-L54) and the [dressed class-(a) cut](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/stage29/report/counterterm_independence.tex#L24-L42). On purely vector backgrounds and ghost degree zero the antifield leg is undressed; the \(\Lambda\) leg has the two ordinary gaugino/gluon cubic vertices. The \(K_L\) field–antifield cut closes that branch; the gauge and gaugino Hessian blocks cannot mix on this background. The coordinate \(\Delta_L\) parity sign for odd \(\Lambda\) is positive, so the term \(-\Delta_{\widetilde K_L}O\) gives \(+\tfrac12\Tr(G_L K_L)\). Two ordinary lines give \((-i)^2=-1\), thus \(-g^2\tr_{\rm ad}(T^aT^b)/2\) per ordered reduced cut. This is the coefficient after the tree pullback of the dressed kernel to original fields.

The cut heat factor is on \(q_2\), and the other two Schwinger times lie in \([0,L]\) at the removed UV cutoff. With \(T=t_0+t_1+L\), \(x=(t_0,t_1,L)/T\), the reduced ordered tensor is
\[
 \frac{1}{(4\pi)^2}\int_0^Ldt_0dt_1\,e^{-T\Delta}
 \left[T^{-2}\operatorname{tr}(\not a_0 B_\mu\not a_1 B_\nu)
            -4\delta_{\mu\nu}T^{-3}\right].
\]
At fixed \(L>0\) the cut itself makes this UV finite. For \(L\downarrow0\), it has a power divergence \(-2\delta_{\mu\nu}/[3L(4\pi)^2]\), no log, and a finite local polynomial \(4/(4\pi)^2\) times
\[
 \left(\frac1{108}-\frac{\log(4/3)}3\right)
    (p_\mu p_\nu-\delta_{\mu\nu}p^2)
 +\frac{11}{108}(p_\mu q_\nu+q_\mu p_\nu)
 +\frac{11}{54}q_\mu q_\nu
 -\frac{\delta_{\mu\nu}}{27}(p\cdot q+q^2).
\]
For an exact moment check set \(u_i=t_i/L\), \(U=1+u_0+u_1\), \(a=(u_1+1)/U\), \(b=1/U\); \(\sum x_i q_i=ap+bq\). On the unit square the three moments of \(U^{-2},U^{-3},U^{-4}\) are \(\log(4/3),1/6,11/108\); \(\int U^{-2}a^2=\log(4/3)/3+19/216\). The other needed moments of \(a\) and \(ab\) follow by swapping \(u_0,u_1\). The remainder is \(O(L)\) at fixed momenta. This bare cut does not by itself match the BMHV insertion; source counterterms and one-site terms are separate outputs. Neither prescription computes physical \(Q_1\) from this nonclosed source.

The exact momentum-tensor and heat-kernel coefficient controls can be replayed with `node replay-majorana-source.js`. The verification checks one UV local term and one literal finite-scale graph, not the full finite source matching.
