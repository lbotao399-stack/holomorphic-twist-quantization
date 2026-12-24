# BMHV comparison target for the physical three-field packet

Project the audited BMHV polynomial onto the same exterior packet as the [bare heat cuts](heat-bb-g3-physical-packet-bare.md). This compares known contributions in common four-dimensional coordinates. The residual below is not a calculation of the omitted heat Ward terms.

Take \(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\) with colors \(A=E_{01},L=E_{10},Y=E_{00}\), respectively, and write \(d_i=i(p_i)_0-(p_i)_3\). Keep all three momenta independent. The units below are historical \(g^3/(4\pi)^2\); \(\kappa=-\operatorname{tr}\), \(C_{\rm adj}=4\), and the historical source equals four times literal contracted \(bb\). Consequently the prefactor \(4C_{\rm adj}/16\) converts the audited BMHV polynomial directly into these units.

Use \(V_{+\dot1}=-iY\), \(V_{+\dot2}=A\) on the selected packets; the derivative \(\partial_{+\dot1}\) is multiplication by \(-i d_i\). The brackets satisfy \([Y,A]=A\), \([Y,L]=-L\), \([A,L]=E_{00}-E_{11}\), and \(\operatorname{tr}(AL)=\operatorname{tr}(Y[A,L])=1\). In the rows involving the lower barred-gaugino index \(\dot2\), the relevant linear and quadratic entries of \(f_{++}\) are \(-i d_1 A\) and \(-i A\), and those of \(\nabla_{+\dot a}\bar\lambda^{\dot a}\) are \(-i d_2 L\) and \(i L\), after stripping the explicit coupling. The linear curvature on the \(V_0\) packet gives zero in this projection because the remaining vector has vanishing \(+\dot1\) component.

In the order of [the Stage 36 tensors](bmhv-bb-stage36-exact.md):

- Differentiating the quadratic curvature contributes \(d_1+d_3\); the connection acting on the linear curvature contributes \(d_1\). Hence the first tensor gives \(2d_1+d_3\).
- The quadratic curvature times the linear fermion divergence contributes \(d_2\); the linear curvature times the connection in the divergence contributes \(-d_1\). Hence the second tensor gives \(d_2-d_1\).
- In the third tensor, the \(V_{+\dot1}\nabla_{+\dot2}\) slot contributes \(d_2\) via the connection. The \(-V_{+\dot2}\nabla_{+\dot1}\) slot contributes \(d_2+d_3\) from differentiating the quadratic divergence and \(d_2\) from acting on the linear divergence. The sum is \(3d_2+d_3\).
- The two dotted contractions in the last tensor give \(2[-iY,A]\), hence \(2d_2\) times the stripped trace normalization.

With the respective weights \(4,4/3,-2/3,1/2\), the BMHV target is \((20d_1+d_2+10d_3)/3\). No exterior equations or integrations by parts in external momenta were imposed.

The nonlinear variation of the [known two-field source change](heat-bmhv-bb-g2-transport.md) is \(-3d_1+2d_2+2d_3+\log(3/2)(2d_1+4d_2+4d_3)\). Only the \(V_1\) slot survives as the untouched vector, with the removed antifield carrying \(p_2+p_3\). The trace factor here is \(\mathrm{tr}(A[Y,L])=-1\).

Subtracting the bare heat cuts and this inherited source variation from the BMHV target leaves
\[
 \frac{35d_1-15d_2}{4}
 -2\log(3/2)d_1-\frac32\log(4/3)(d_1+d_2).
\]
The rational \(d_3\) coefficient and the \(\log(3/2)\) coefficients on \(d_2,d_3\) already cancel. The residual must be compared with the independently evaluated heat Ward completion and any additional finite transport, including a cubic source change. A single field component cannot separate those contributions or test full BV exactness.
