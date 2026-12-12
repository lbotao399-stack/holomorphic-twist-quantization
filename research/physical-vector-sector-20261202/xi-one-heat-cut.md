# A literal original \(\xi^1\) heat-kernel cut with an auxiliary source leg

Input [holomorphic-twist-quantization e1c7e80](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14). This is a single off-shell diagnostic in pure \(\mathcal N=1\) SYM, separate from the no-auxiliary BMHV scalar-source graph. It is not a physical cohomology claim or the total \(s_1\).

Use \(O_u=\sum_a D^a u\Lambda^a\) with commuting external spinor row \(u\), and ordinary unrestricted physical vectors \(V_\mu^b(p)\), \(V_\nu^c(q)\), source momentum \(-p-q\). In the class-(a) dressed cut of [Stage 29, lines 24–42](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/stage29/report/counterterm_independence.tex#L24-L42), take the bare \(D\) source leg and close it against the \(D^\ddagger\) end of the dressed gaugino branch using \(K_L(D,D^\ddagger)\). The branch has first the ordinary gluon–gaugino Hessian at \(V_\mu^b(p)\), then the actual cubic SUSY \(\bar\xi\gamma_5\gamma^\nu\,g T^c V_\nu^c\Lambda\,D^\ddagger\) at \(V_\nu^c(q)\) in the [current pinned action, line 550](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec2_primer.tex#L545-L551). This is one fixed assignment, with other assignments and other branches omitted. There is no auxiliary ordinary propagator in this particular graph: \(D\) is the source end of the cut.

## Orientation and phases

For the odd \(\Lambda\) Gaussian write \(\frac12\Lambda^TA_0\Lambda+\frac12\Lambda^TA_V\Lambda+\Lambda^T j\), where \(A_V=C\gamma_\mu g T^bV_\mu^b\) is the skew spin-color kernel and the selected last vertex gives \(j=(\bar\xi\gamma_5\gamma_\nu)^T g(T^c)^T V_\nu^c D^\ddagger\). In the current positive Clifford convention, \(C\gamma C^{-1}=-\gamma^T\) and \(C\gamma_5C^{-1}=\gamma_5^T\); hence \((\bar\xi\gamma_5\gamma_\nu)^T=-C\gamma_5\gamma_\nu\xi\). This sign is canceled by \((T^c)^T=-T^c\). Completing the square in \(\exp[-\frac12\Lambda^TA\Lambda-\Lambda^T j]\) gives mean \(-A^{-1}j\), whose selected two-vertex term is \(P A_V Pj\). The same ordered product appears in the dressed \(G_L\) formula, with Gaussian propagators truncated as in the [current Lorenz–Feynman primer, lines 78–91](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/article_current/sec4_costello_primer.tex#L78-L91). Since \(D\) is even, the coordinate \(\Delta_L\) factor is \(-\partial_{D^\ddagger}\partial_D\) (same parity convention as [split Wick rules, lines 58–68](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14/stage22/split-wick-rules.tex#L58-L68)), making the sign of \(-\Delta_{\widetilde K_L}\) positive on this branch. Each of the two ordinary gaugino propagators then gives a \(-i\) factor in \(D_0^{-1}\); no Majorana \(1/2\) is left in \(A_V\) or the mixed derivative of \(O_u\). The coefficient per assignment is \(-g^2\operatorname{tr}_{\rm ad}(T^bT^c)\) times the reduced integral, with \(u\) and \(\xi\) left outside the spin trace because there is no spin trace in this channel.

## Exact integral and local UV terms

Use \(q_0=0,q_1=p,q_2=p+q\), regular lines \(k+q_0,k+q_1\), scalar cut factor \(\exp[-L(k+q_2)^2]\). The physical numerator is exactly
\[
 u(\slashed k+\slashed q_0)\gamma_\mu
       (\slashed k+\slashed q_1)\gamma_5\gamma_\nu\xi .
\]
The two ordinary times \(t_0,t_1\) range from 0 to \(L\) after taking the UV propagator cutoff to zero; the cut time is \(t_2=L\). Put \(T=t_0+t_1+L\), \(x=(t_0,t_1,L)/T\), \(a_i=q_i-\sum x_iq_i\), \(\Delta=\sum x_iq_i^2-(\sum x_iq_i)^2\). The shifted Gaussian Wick identity \(\sum_{\alpha=1}^4\gamma^\alpha\gamma_\mu\gamma_\alpha=-2\gamma_\mu\) gives the exact reduced integral
\[
 \frac1{(4\pi)^2}\int_0^Ldt_0dt_1\,e^{-T\Delta}\,
 u[T^{-2}\not a_0\gamma_\mu\not a_1-T^{-3}\gamma_\mu]\gamma_5\gamma_\nu\xi .
\]
It is finite at fixed \(L\). For \(L\downarrow0\), it has power part \(-u\gamma_\mu\gamma_5\gamma_\nu\xi/[6L(4\pi)^2]\), no logarithmic term, and finite local part \(uM_{\mu}(p,q)\gamma_5\gamma_\nu\xi/(4\pi)^2\), where
\[
\begin{aligned}
 M_\mu={}& (J_{a^2}-J_a)\slashed p\gamma_\mu\slashed p
 +(J_{ab}-J_b)\slashed q\gamma_\mu\slashed p
 +J_{ab}\slashed p\gamma_\mu\slashed q+J_{b^2}\slashed q\gamma_\mu\slashed q\\
 &+\big[(J_a-J_{a^2})p^2+2(J_b-J_{ab})p\cdot q
               +(J_b-J_{b^2})q^2\big]\gamma_\mu ,
\end{aligned}
\]
with \(J_a=(\log(4/3)+1/6)/2\), \(J_b=1/6\), \(J_{a^2}=\log(4/3)/3+19/216\), \(J_{ab}=29/216\), \(J_{b^2}=11/108\). These are the square moments \(\int_{[0,1]^2} U^{-2}f\), \(U=1+u_0+u_1\), \(a=(u_1+1)/U\), \(b=1/U\); \(\int U^{-3}=1/6\) gives the power part. The omitted terms are \(O(L)\) at fixed physical momenta. The other assignment exchanges \(b,\mu,p\) with \(c,\nu,q\); other source-channel topologies, one-site terms and counterterms are separate.

Run `node replay-xi-one.js` to check six exact heat square moments and 465 integer Clifford contractions. The two regulator files use different original off-shell insertions and make no cross-regulator equality claim for the graphs individually.
