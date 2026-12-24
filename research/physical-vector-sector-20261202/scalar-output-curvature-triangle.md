# Ordinary classical-output matching: derivative curvature with a three-vector vertex

This is the marked 1PI triangle in which the **linear** curvature term in \(F_O=s_0O\) emits one vector and one gaugino and the two unmarked vertices are \(V^3\) and \(V\Lambda\Lambda\). It is distinct from the [nonlinear curvature two-edge graph](xi-one-scalar-heat-bulk.md). The theory, source \(O=\frac12\Lambda^TC\Lambda\), Clifford conventions, and real adjoint generators are the same. The source is local with arbitrary injected momentum. Keep exterior ordinary fields \(V_\mu^b(p),\Lambda^d(q)\) off shell and put \(r=p+q\), \(B=\gamma_\mu\), \(P=\not p\), \(R=\not r\), \(c_{bd}=\operatorname{tr}_{\rm ad}(T^bT^d)\). In BMHV we use the literal \(d\)-dimensional continuation of \(F_O\)'s curvature tensor and full real-adjoint vector vertex, with physical exterior data. The result is at fixed tree coordinates; it is not a field or antifield redefinition.

## Oriented numerator

Let \(\ell\) run from the \(V^3\) vertex to the marked source, so the gaugino reaching the source has momentum \(k=r-\ell\). At the ordinary \(V^3\) vertex, whose vector indices are \(n,m,\mu\), the incoming momenta are \(-\ell,\ell-p,p\). The source term is \(2\bar\xi S^{Mn}\partial_M V_n^a\Lambda^a\). Its factor is \(2i S^{Mn}\ell_M=[\not\ell,\gamma_n]/2\). The gaugino starting at the marked source in the ordinary Wick expectation gives \(-P_F C\gamma_m g T^h=+i g(\not r-\not\ell)\gamma_m T^h\) times its scalar propagator factor, from the skew Majorana cross term and Wick minus. The other vertex supplies \(-ig f_{ahb}W_{nm\mu}\); the two phases multiply to \(+1\) and \(\sum_{a,h}(T^h)^{ad}f_{ahb}=c_{bd}\). The vertices and three edges are distinct and no extra factor of two occurs. Stripping \(g^2c_{bd}\) and the exterior spinors gives the ordered integrand
\[
 \frac{\frac12[\not\ell,\gamma_n](R-\not\ell)\gamma_m W_{nm\mu}}
 {\ell^2(r-\ell)^2(p-\ell)^2},\qquad
 W_{nm\mu}=\delta_{nm}(p-2\ell)_\mu+
 \delta_{m\mu}(\ell-2p)_n+\delta_{\mu n}(p+\ell)_m .
\]
For the ordinary heat subtraction at infinite upper time this integrand is multiplied by
\(h=e^{-\varepsilon[\ell^2+(r-\ell)^2+(p-\ell)^2]}\). The source and ordinary vertices use only vector and gaugino propagators, so the result for this graph does not depend on \(\sigma\).

## Local first jet and the evanescent term

Take \(d=4-2e\). Let \(A=\not\ell\). At \(p=r=0\),
\([\not\ell,\gamma_n](-\not\ell)/2=\ell^2\gamma_n-\ell_n A\).
Contract with \(W(0)\) and divide by \(\ell^2\) to obtain the odd term
\[
 N_{\rm odd}=(1-2d)\ell_\mu+B A.
\]
All first-jet angular averages below use \(\langle\ell_M\ell_N/\ell^2\rangle=\delta_{MN}/d\). The explicit \(p\)-derivative of \(W\), before differentiating any denominator, gives
\[
 (d-1)p_\mu I + (1-1/d)(BP-2PB).
\]
Indeed the three tensor terms are \((d-1)p_\mu I\), \(-2PB+2(\ell\cdot p)AB/\ell^2\), and \(BP-\ell_\mu AP/\ell^2\). The explicit \(r\)-derivative from \(R\) contracts with the three \(W(0)\) terms to give, respectively, \(((2d-6)BR+4r_\mu I)/d\), zero (since \(\ell_n[A,\gamma_n]=0\)), and \(((d-3)BR+2r_\mu I)/d\). The first and third use \(\sum_n\gamma_n BR\gamma_n=(d-4)BR+4r_\mu I\) and \(\sum_n\gamma_n R\gamma_n=(2-d)R\).

The denominator derivatives add \(2[(1-2d)(p+r)_\mu I+B(P+R)]/d\), by multiplying \(N_{\rm odd}\) by \(2\ell\cdot(p+r)/\ell^2\). Thus the full angular first-jet coefficient of \(1/(\ell^2)^2\) without damping derivatives is \(U(d)=U_p(d)+U_r(d)\), with
\[
 U_p(d)=(d-9+6/d)p_\mu I+(3-1/d)BP,\qquad
 U_r(d)=(8/d-4)r_\mu I+(3-7/d)BR .
\]
In particular
\[
 U(4)=-\frac72p_\mu I+\frac{11}4 BP-2r_\mu I+\frac54 BR,\qquad
 \partial_dU(4)=\frac58 p_\mu I+\frac1{16}BP-\frac12 r_\mu I+\frac7{16}BR .
\]
This is the full-dimension open Majorana chain with physical \(p,r,\mu\), not a replacement of \(\ell\) by its barred projection.

## Finite difference

The first-jet difference can be computed with a common hard infrared mask \(|\ell|\ge M>0\) on the UV Taylor term and without a mask on the original integrals. For fixed nonexceptional exterior momenta the omitted region and the UV-Taylor-subtracted tails have the same unregulated integrable limit; the tail at first order beyond the jet has inverse-power UV convergence. In the heat computation the second-order Taylor remainders of the damping factor admit the same bound, since polynomial factors in \(\sqrt\varepsilon|\ell|\) times a positive-width Gaussian are uniformly bounded. Dimensional continuation of the subtracted remainder is regular near \(d=4\). The arbitrary \(M\) consequently drops out of the difference.

The DR radial Taylor integral, before uniform four-dimensional \(\overline{\rm MS}\) subtraction, is
\[
 \mu^{2e}\int_{|\ell|\ge M}\!\frac{d^{4-2e}\ell}{(2\pi)^{4-2e}(\ell^2)^2}
  =\frac{1}{(4\pi)^2}\frac{(4\pi\mu^2/M^2)^e}{e\,\Gamma(2-e)}.
\]
Expanding gives, after subtraction, \(U(4)(1+\log(\mu^2/M^2))-2\partial_d U(4)\) in units \((4\pi)^{-2}\). The heat radial term before subtraction is \(U(4)E_1(3\varepsilon M^2)\). Its minimally cutoff-subtracted value is \(U(4)(-\gamma_E-\log3+\log(\mu^2/M^2))\). The factor 3 counts the original three edges. The derivative of the original \(h\) is also necessary: at zero external momenta it is \(2\varepsilon\,\ell\cdot(p+r)e^{-3\varepsilon\ell^2}\). Using \(N_{\rm odd}\) and \(\int d^4\ell\,e^{-3\varepsilon\ell^2}/((2\pi)^4\ell^2)=1/((4\pi)^2\,3\varepsilon)\), this gives \((-7(p+r)_\mu I+B(P+R))/6\) in the same units. Hence the finite heat-minus-DR graph, with \(g^2c_{bd}\bar\xi(\cdot)\Lambda^d/(4\pi)^2\) understood, is
\[
 -(\gamma_E+1+\log3)\,U(4)
  +\frac1{12}p_\mu I+\frac7{24}BP-\frac{13}6r_\mu I+\frac{25}{24}BR .
\]
No equations of motion, transverse projection, or zero injected momentum are used. The remaining linear-curvature triangle has two \(V\Lambda\Lambda\) vertices, and the ordinary auxiliary source needs its own marked mixed-\(DV\) contractions and subsequent gauge and field transport. This number provides an output-source entry only, not the Ward residual or \(Q_1\).

Run `node replay-scalar-output-curvature-triangle.js` for an exact Clifford-blade replay at integer dimensions \(4,\ldots,8\), including both independent exterior momenta. The analytic angular identities give the continuation in \(d\); the code is a check, not its justification.
