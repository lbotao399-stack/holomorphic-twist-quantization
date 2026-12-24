# Direct original-edge heat breaking in the matter \(c\Lambda\Lambda\) row

Compute the local source-free gauge defect at \(\hbar g^3\) for massless, anomaly-free chiral matter with two exterior Majorana gauginos, in the same off-shell \(D,B'\) gauge and ordered Hessian conventions as the [ordinary matter calculation](matter-vector-gaugino-cubic-matching.md). No twisted fields are used. The computation subtracts two responses of the same regulated covariance; it does not infer a coefficient from the ordinary HK–DR comparison.

## 1. Finite-momentum Ward subtraction

Use nonexceptional Euclidean ghost and gaugino momenta \(p,q,-p-q\), and the even gauge marker \(\omega^b\), replaced by the odd \(c^b\) at the far left of the Hessian at the end. Put \(h(u)=e^{-\varepsilon u}-e^{-Lu}\), \(P_h(k)=h(k^2)P(k)\) for either free internal matter covariance. At \(L=\infty\) omit the second exponential. The scalar and fermion each have one primitive split placement of the ordinary current, and the quadratic two-edge Yukawa graph has a variation on each exterior gaugino. No other vertices can supply this primitive matter loop at this field degree.

For a pure gauge variation \(V_\mu=-\partial_\mu\omega\), the *unregulated* covariance response on a line with row momentum \(r\) and column momentum \(s\), \(r-s=p\), is both its endpoint transformation and \(-P(r)A_V(r,s)P(s)\). This follows by varying the inverse action; the scalar endpoint transformation is \(R P-P R\) and that of the skew Majorana inverse is \(R P+P R^T\), with integrated transpose and \(R\) the infinitesimal representation matrix of the local gauge parameter. The true heat split response \(-P_h(r)A_V(r,s)P_h(s)\) is therefore the **unregulated** endpoint difference multiplied by \(h(r^2)h(s^2)\). In contrast, the equivariant reference transforms the two endpoints of \(P_h\) itself and retains the two distinct endpoint profiles. The sum of these two reference placements cancels the exterior gaugino variations of the heat self-energy exactly, since the three representation actions at each Yukawa endpoint sum to zero. Thus the actual Ward variation is the difference of the two internal responses, contracted with the actual spectator edge. This derivation applies at finite \(p,q,\varepsilon,L\) and is not a prescription to replace the true regulated vertices.

## 2. First ghost jet and radial profile

Let \(u=k^2,\ S=\not k/u,\ G=1/u\); phases of the genuine covariances are included in the ordinary Schur rule. Define \(C_o=\operatorname{tr}(t^at^bt^c)\), \(C_r=\operatorname{tr}(t^ct^bt^a)\), and \(\mathcal G^b_{ac}=i(C_o-C_r)\), with \(a,c\) the ordered exterior gauginos and \(b\) the ghost. The anomaly-free sum has \(C_r=-C_o\). The two gauge Yukawas supply \(2g^2\) per pairing; the Schur minus and the opposite scalar orientation fix the relative sign. Explicitly the gauge-current color factors before combining the placements are proportional to \(C_oP_R-C_rP_L\) and \(-(C_rP_R-C_oP_L)\), so the common anomaly-free factor in each is \(\mathcal G/(2i)\). Here \(P_L,P_R\) are chiral projectors. With \(\hbar g^3 C_d\mathcal G\) and the pure-gauge factor \(-ip_\mu c\) removed, the two pointwise first-jet tensors are
\[
 G\partial_\mu S=\gamma_\mu/u^2-2k_\mu\not k/u^3,\qquad
 -S\partial_\mu G=2k_\mu\not k/u^3 .
\]
In particular \(-S\gamma_\mu S=\partial_\mu S\), and the sign of the scalar formula uses the scalar momentum orientation relative to the fermion. Each tensor averages to \(\gamma_\mu/(2u^2)\) in four dimensions, which also checks the per-placement normalization. The actual response multiplies each by \(h^3\) because the split line has two original profiles and its spectator has one. The sum for the reference is
\[
 (hG)\partial_\mu(hS)-(hS)\partial_\mu(hG)
   =h^2\big(G\partial_\mu S-S\partial_\mu G\big)
   =h^2\gamma_\mu/u^2.
\]
The profile derivatives thus cancel pointwise, not graph by graph. A first-order change of spectator momentum multiplies a zero zeroth-order response. With the radial measure \(u\,du/(4\pi)^2\), the ordered first jet of the defect is
\[
 -i\frac{\hbar g^3}{(4\pi)^2}c^b C_d\not p\,\mathcal G^b_{ac}\,J_{\varepsilon,L},
 \qquad
 J_{\varepsilon,L}=\int_0^\infty(h^3-h^2)\,\frac{du}{u}.
\]
At \(L=\infty\) the integral is \(\log(2/3)\) by Frullani's formula, without a separate IR-divergent subtraction.

The jet gives the full surviving local difference at fixed generic momenta. For \(|k|\le M\), the exact responses tend to the same unregulated response by domination: the original simple free singularities are locally integrable and separated by the nonexceptional momenta. For \(M>2(|p|+|q|)\), the Taylor remainder of the difference on \(|k|>M\) is bounded by \(C(p,q)|k|^{-5}\), using \(|\partial_k^j h|\le C_j |k|^{-j}\) for \(j\le2\); it vanishes pointwise as the profile is removed because the unregulated response equals its endpoint identity at **all** momenta. On this tail the \(e^{-Lu}\) part of the jet vanishes as \(L\to\infty\) by exponential domination. The \(\log(2/3)\) ultraviolet contribution is unchanged by deleting \(|k|\le M\) because the deleted integral is \(O(\varepsilon M^2)\). This argument works also for sequential \(\varepsilon\downarrow0\) then \(L\uparrow\infty\) at fixed generic momenta.

## 3. Finite-scale order and restoration

If the Taylor limit is instead taken at finite \(L\) before either cutoff removal, the same profile difference gives
\[
 J_{\varepsilon,L}
 =\log\frac{(2\varepsilon)(2\varepsilon+L)^3(3L)(2L)}
 {(3\varepsilon)(\varepsilon+2L)^3(\varepsilon+L)^2}
 \ \xrightarrow[\varepsilon\downarrow0]{L\ {\rm fixed}}\ -\log2 .
\]
The ultraviolet packet is \(\log(2/3)\) and the infrared profile packet is \(\log(3/4)\). The finite-scale Taylor coefficient neither gives the fixed-momentum local defect nor establishes the finite-scale BV master equation with its bracket and cuts.

The fixed-momentum local heat defect is canceled, with kinetic/antifield coordinates held fixed, by the cubic Hessian
\[
 \delta A^{\rm HK}_{V\Lambda\Lambda}=
    \frac{\hbar g^3}{(4\pi)^2}\log(3/2)\, C_d\gamma_\mu\mathcal G^b_{ac} V^b_\mu .
\]
Indeed its variation replaces \(V_\mu\) by \(-ip_\mu c\), yielding the opposite sign to the raw defect. The coefficient differs from the [independent sterile BMHV restoring term](sterile-matter-gauge-breaking-gaugino.md), whose stripped coefficient is \(-1/2\). These are scheme-specific terms restoring one and the same gauge projection, not loop corrections to the charge by themselves. Exterior matter, rigid ghost sectors, composite insertions and the full \(s_1\) are not closed by this result.

[Replay](replay-heat-matter-gauge-breaking.js): exact Clifford and two-profile cancellation tests, and independent quadrature of the radial difference.
