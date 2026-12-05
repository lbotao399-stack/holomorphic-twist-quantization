# Complete ordinary cubic-curvature descendant in the nonlinear two-vector row

Continue the pure-SYM scalar-source test \(O=\Lambda^TC\Lambda/2\), at one loop, \(\xi g^3 V_\mu^b(p)V_\nu^c(s)\Lambda^d(q)\). All three exterior momenta are physical, generic and off shell; nothing sets the source momentum \(-p-s-q\) to zero. In this note only the **cubic marked curvature part of the classical descendant** \(s_0O\) is included. It has the [four ordinary primitive families](nonlinear-scalar-two-vector-majorana-triangle.md). Here we derive the remaining two, with the external gaugino at the source, and sum all four.

Use \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu,\ S^{MN}=-i[\gamma^M,\gamma^N]/4,\ \mathcal C_{bcd}=\operatorname{tr}_{\rm ad}(T^bT^cT^d)\) with \((T^b)^{ae}=-f_{abe}\). In particular \(f_{ehb}=(T^b)^{eh}\) and \((T^e)^{da}=-(T^d)^{ea}\). The marked two-vector loop insertion with spectator gaugino is \(g(T^e)^{da}\bar\xi S^{MN}\Lambda^d a_M^e a_N^a\), where \(a\) is the quantum vector. The results below strip \(i\hbar g^3\mathcal C_{bcd}\bar\xi[B,E]\Lambda^d/(4\pi)^2\) in the local polynomial.

## The two three-vector vertices

Choose the cycle from the mark to the vertex with exterior \(b,\mu\), to the vertex with exterior \(c,\nu\), and back. In the zeroth UV jet, put \((-k,k,0)\) in the incoming slots at each ordinary vertex, in that cyclic order. For its exterior index \(\rho\), the real vertex tensor is
\[
 W^\rho_{MN}(k)=-2k_\rho\delta_{MN}+k_M\delta_{N\rho}+\delta_{M\rho}k_N.
\]
This is the standard three-vector tensor at the given momenta. Equivalently, expand the covariance in an exterior vector field and keep the second term \(P M_1 P M_1 P\) with a Wick factor \(-ig f W\) at each insertion. Differentiating in the two labeled exterior waves brings the two orders \(b,c\) and \(c,b\). The source quadratic already has its two labeled slots summed (it can be written as half its Hessian times the contracted covariance); do not multiply the covariance expansion by a second source symmetry factor.

For order \(b,c\) the color factor is
\[
 \sum_{a,e,h}(T^e)^{da} f_{ehb}f_{hac}
 =-\sum_{e,a}(T^d)^{ea}(T^bT^c)^{ea}
 =\mathcal C_{bcd}.
\]
Let \(e_\rho\) be the basis vector in direction \(\rho\). Write \(W^\rho=-2k_\rho I+k e_\rho^T+e_\rho k^T\). Only the product of the last two terms in each factor can survive contraction with the antisymmetric \(S^{MN}\). Its angular mean is
\[
 \big\langle(k e_\mu^T+e_\mu k^T)(k e_\nu^T+e_\nu k^T)\big\rangle
 =k^2\left[(1+2/d)e_\mu e_\nu^T+\delta_{\mu\nu} I/d\right].
\]
The order \(c,b\) then reverses both the antisymmetric spin tensor and the color trace. Including the Wick phase \((-i)^2=-1\) yields \(-2g^3 \mathcal C_{bcd}(1+2/d)\bar\xi S^{\mu\nu}\Lambda^d\) times the scalar logarithmic jet. In the stated stripped units the coefficient is \(U_{33}(d)=1/2+1/d\). Thus for \(d=4-2\eta\), \(U_{33}=3/4+\eta/8+O(\eta^2)\).

## The quartic vector bubble

The quartic kernel is the Hessian of \(g^2\sum_{M,N}|[V_M,V_N]|^2/4\) in the two internal vector legs. For four **labeled** legs \(1,2,3,4\), with color indices \(c_i\) and Lorentz indices \(L_i\), the differentiated action coefficient for each unordered partition \(ij|kl\) into two pairs is
\[
 g^2 f_{h c_i c_j}f_{h c_k c_l}
      (\delta_{L_iL_k}\delta_{L_jL_l}-\delta_{L_iL_l}\delta_{L_jL_k}).
\]
To see the normalization, polarize the curvature as a sum over \(i<j\) with Lorentz wedge \(e_{L_i}\wedge e_{L_j}\). The square then contributes a factor two for the two pair placements, and the wedge contraction supplies the other factor two, canceling the action \(1/4\). The covariance term is \(-P M_2 P\) with this action Hessian, so it has a Wick minus and both original scalar profiles. There is no added identical-line factor in this covariance formula.

Take the labels \((M,e),(N,a),(\mu,b),(\nu,c)\) in that order and contract with the source \(T^e_{da}S^{MN}\). The color contractions of \(12|34,13|24,14|23\), respectively, are
\[
 -2\mathcal C_{bcd},\quad -\mathcal C_{bcd},\quad +\mathcal C_{bcd}.
\]
For \(12|34\) this follows from \(\sum_{ea}f_{dea}f_{hea}=C_A\delta_{dh}\) on a simple factor, and \(\mathcal C_{bcd}=\frac12 C_A f_{bcd}\) in the stated skew-generator convention. The second is \(\sum_{ea}(T^d)^{ea}(T^bT^c)^{ea}=-\mathcal C_{bcd}\); the third exchanges \(b,c\). Different simple factors do not couple in this graph. The Lorentz contractions are \(2S^{\mu\nu},S^{\mu\nu},-S^{\mu\nu}\), because contractions with \(\delta_{MN}\) vanish. Thus the contracted action Hessian has coefficient \(-6g^2\mathcal C_{bcd} S^{\mu\nu}\) before the source factor of \(g\). The Wick minus gives \(+6g^3\mathcal C_{bcd}\bar\xi S^{\mu\nu}\Lambda^d\), or \(U_{4}=-3/2\) in the stripped units. There is no hatted trace or angular dimensional factor in this bubble.

## All four ordinary families

Put \(\mathcal L_2=\log(L\mu^2)-\log4,\ \mathcal L_3=\log(L\mu^2)-\log8,\ K=\gamma_E+1+\log2,\ H=\gamma_E+1+\log3\). The two-edge bubble has scalar finite difference \(-K\); the three-edge UV jet has scalar finite difference \(-H\) in the common hard-IR-mask subtraction. Higher Taylor terms have improved UV convergence, so this local matching is carried out at generic momenta, not by an unregulated integral at zero momentum. In each row the first entry is the coefficient of the \(1/\eta\) pole in Majorana BMHV.

| Ordinary primitive | Pole | Finite-\(L\) heat jet | \(L=\infty\) heat minus full BMHV |
|---|---:|---:|---:|
| [Two gaugino–vector vertices](nonlinear-scalar-two-vector-majorana-triangle.md) | \(1/2\) | \(\mathcal L_3/2\) | \(5/4-H/2\) |
| [Three-vector plus gaugino–vector](nonlinear-scalar-two-vector-mixed-triangle.md) | \(9/4\) | \(9\mathcal L_3/4\) | \(7/8-9H/4\) |
| Two three-vector vertices | \(3/4\) | \(3\mathcal L_3/4\) | \(-1/8-3H/4\) |
| Quartic vector bubble | \(-3/2\) | \(-3\mathcal L_2/2\) | \(3K/2\) |
| **Sum** | **\(2\)** | **\(7\mathcal L_3/2-3\mathcal L_2/2\)** | **\(2-7H/2+3K/2\)** |

The bosonic contractions were checked by exact angular sums in \(d=4,\ldots,8\), and the three quartic color partitions by direct \(\mathrm{SU}(2)\) products (for the independent \(123\) labels the trace is \(+1\)). The two- and three-edge profiles are not interchangeable. This sum is the full cubic-curvature marked **ordinary** contribution, not the full nonlinear \(s_1O\). The bilinear linear-curvature and auxiliary descendant graphs, a barred-output BMHV basis conversion, incoming and bulk matching, and the dressed or direct cuts are separate.
