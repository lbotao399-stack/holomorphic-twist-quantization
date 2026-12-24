# Pure SYM vector two-point matching in the common standard gauge

One loop at \(\xi=0\) and order \(g^2\), with physical exterior momenta \(p,-p\), \(p^2>0\). Compare Majorana full-\(d\) BMHV and Costello \(L=\infty\), both with the [standard gauge fermion](bmhv-standard-gauge-antifield-bubble.md). Strip \(g^2 C_A\delta^{ab}\), where \(C_A=-\operatorname{tr}_{\rm ad}(T^aT^a)\) for a fixed orthonormal generator (no sum). The effective Euclidean action has sign \(\exp(-S/\hbar)\); the quadratic coefficient is defined as the Hessian, with \(1/2\) multiplying the bilinear in the action. This is an ordinary field/dual-antifield normalization entry, not the full finite Ward-restoring action.

## 1. The two-point vertices, with longitudinal and transverse projections kept separate

In this graph order the unshifted pure-SYM diagrams are the two-three-vector bubble, Faddeev–Popov bubble, adjoint Majorana bubble and four-vector tadpole. The extra \(\sigma=1\) interaction \(c'Dc\) has no physical exterior \(V\) endpoint; in a two-cubic 1PI bubble each vertex must supply one exterior slot. In unshifted form the \(c,V^\ddagger\) edge does not change between the gauges. Neither the physical \(VV\) covariance nor the gaugino covariance changes at rigid ghosts zero. The conclusion concerns the amputated exterior physical vectors; do not substitute \(D\) on the exterior legs.

Let \(k'=k-p\), with the two ordinary propagator denominators \(k^2(k')^2\); \(e_\mu\) below is a unit polarization, with \(\kappa=k\cdot e,\ \rho=p\cdot e\). In an orthonormal Lorentz frame with \(e\) the chosen external index, the three-vector vertex tensor is
\[
 W_{MN}=\delta_{MN}(\rho-2\kappa)+e_N(k-2p)_M+e_M(p+k)_N.
\]
The two opposite vertices have momenta \((p,-k,k-p)\) and \((-p,k,p-k)\). Their action factors are \(ig f W\) and \(-ig f W\); \(-\frac12\) from the connected bosonic cumulant and the identical-line symmetry give \(-W_{MN}W_{MN}/2\) for the Hessian. Explicitly,
\[
 W_{MN}W_{MN}=(d-2)(\rho-2\kappa)^2+
   2k^2-2 k\cdot p+5p^2+2(\kappa-2\rho)(\kappa+\rho).
\]
The ghost quadratic term in \(-\operatorname{Tr}\log M\) yields \(+\kappa(\kappa-\rho)\): each vertex differentiates the antighost end, and its two phases multiply the negative adjoint color trace. The Majorana term in \(-\tfrac12\operatorname{Tr}\log D_\Lambda\) yields \(+2[2\kappa(\kappa-\rho)-k^2+k\cdot p]\). Its factor 2 follows from the Majorana half and the spin trace \(\operatorname{tr}_s\mathbf 1=4\) of the BMHV prescription, with no \(\gamma_5\). The trace identity is \(\operatorname{tr}_s(\gamma_e\not k\gamma_e\not k')=4[2\kappa(\kappa-\rho)-k\cdot k']\). With fixed external \(e\) transverse (T, \(\rho=0\)) or longitudinal (L, \(\rho^2=p^2\)), the total is respectively
\[
 \begin{aligned}
 N_T&=(8-2d)\kappa^2-\tfrac32(k^2+(k')^2)-p^2,\\
 N_L&=(8-2d)\kappa^2+(2d-8)k\cdot p-\tfrac32(k^2+(k')^2)
                      +\tfrac12(4-d)p^2 .
 \end{aligned}
\]
The explicit sums can be checked with the companion replay at \(d=4,\ldots,8\); rotational covariance then decomposes the integrated physical tensor into these two projections.

At the quartic tadpole, write \(V=v+\psi\) with exterior \(v\). The cross term between \([v_M,v_N]\) and \([\psi_M,\psi_N]\) contracts to zero by antisymmetric color. The quadratic square of \([v_M,\psi_N]+[\psi_M,v_N]\) contracts to \(2(d-1)C_A v^2\) times the single vector covariance. With the bare quartic \(g^2/4\), taking the Hessian gives \(+(d-1)\int 1/k^2\). This has no exterior derivative and is separate from the kinetic maps.

## 2. BMHV integration

Put \(d=4-2a\). The terms canceling a denominator are scaleless, as is the tadpole. For the remaining longitudinal numerator use
\(\int k\cdot p/(k^2(k')^2)=p^2 I_{11}/2\) and \(\int\kappa^2/(k^2(k')^2)=p^2 I_{11}/4\); \(I_{11}\) is the unrenormalized scalar bubble. The second identity follows by squaring \(2k\cdot p=k^2-(k')^2+p^2\); all pieces except \(p^4/4\) leave odd or scaleless integrals. Consequently the longitudinal loop is exactly zero in \(d\), not just pole-free. The transverse numerator has the evanescent factor \(8-2d=4a\). With Feynman fraction \(x\), shift \(k\to k+xp\). Because \(e\perp p\), the shifted transverse tensor is \(\delta_{ee}\int k^2/(k^2+x(1-x)p^2)^2/d\), equal by integration by parts to half the single-denominator integral. The pole of that half-integral is \(-p^2/[12a(4\pi)^2]\), using \(\Gamma(a-1)=-1/a+O(1)\) and \(\int_0^1x(1-x)dx=1/6\). Hence the finite transverse BMHV Hessian in uniform four-dimensional \(\overline{\rm MS}\) is
\[
 \frac{p^2}{(4\pi)^2}\left[-2+\log(p^2/\mu^2)-\frac13\right].
\]

## 3. Costello integration and the canonical field map

In \(d=4\) the bubble terms with canceled denominators carry the product \(h_\varepsilon(k)h_\varepsilon(k')\), \(h_\varepsilon(k)=e^{-\varepsilon k^2}\), since there were two original edges. Their sum is \(-3J_\varepsilon(p)\) in both projections. One of these symmetric integrals is
\[
 J_\varepsilon(p)=\int\frac{d^4k}{(2\pi)^4}
           \frac{h_\varepsilon(k)h_\varepsilon(k-p)}{k^2}
 =\frac1{(4\pi)^2}\int_\varepsilon^\infty
       \frac{dt}{(t+\varepsilon)^2}\,
       e^{-t\varepsilon p^2/(t+\varepsilon)} .
\]
The constant is \(1/(2\varepsilon)\) and the coefficient of \(p^2\) is
\(-\varepsilon\int_\varepsilon^\infty t\,dt/(t+\varepsilon)^3=-3/8\), in units \((4\pi)^{-2}\). The remainder is \(O(\varepsilon p^4)\) at fixed \(p\), since the exponent coefficient lies in \([0,\varepsilon]\). The tadpole has just one damping and contributes \(+3/[(4\pi)^2\varepsilon]\). Thus the common heat masslike pole is \(+3/[2(4\pi)^2\varepsilon]\); subtract it separately, taking zero finite mass counterterm. The heat longitudinal kinetic difference is \(+9p^2/[8(4\pi)^2]\). The heat transverse scalar bubble term is \(-p^2\) times the ordinary two-edge proper-time integral. Relative to the subtracted BMHV scalar bubble, the heat scalar integral shifts by \(-(\gamma_E+1+\log2)/(4\pi)^2\). With the declared bulk subtractions, the heat-minus-BMHV physical two-point difference is
\[
 \frac{g^2 C_Ap^2}{(4\pi)^2}
 \left[a_V\,\mathsf P_T+\tfrac98\,\mathsf P_L\right],
 \qquad
 a_V=\gamma_E+\log 2+\tfrac{59}{24}.
\]
Here \(\mathsf P_L=p\otimes p/p^2\) and \(\mathsf P_T=I-\mathsf P_L\). The longitudinal number is not a second independent rescaling of the transverse physical field: an explicit renormalization of the gauge-fixing/ghost complex must account for it.

To match the transverse field at this normalization write \(c=g^2 C_A/(4\pi)^2\) and \(V_{\rm heat}=(1-\hbar c a_V/2)V_{\rm DR}\). Canonicity of the contact BV pairing then requires the inverse factor \(V_{\rm heat}^\ddagger=(1+\hbar c a_V/2)V_{\rm DR}^\ddagger\). The [previous gaugino factor](scalar-source-input-matching.md#3-gaugino-kinetic-coordinates-at-the-same-subtraction-scale) has \(a_\Lambda=-\gamma_E-\log 2\) and stays valid in this common gauge (its ordinary graph uses only \(VV\) and \(\Lambda\Lambda\)). For the linear-curvature exterior \(V\Lambda\) tree term of \(s_0 O\), the combined exterior normalization is therefore \(-\hbar c(a_V+a_\Lambda)/2=-59\hbar c/48\) times its tree value. This piece is fixed by ordinary two-point functions. It does not replace the longitudinal/ghost normalization, independently marked operator terms, or the finite supersymmetry-restoring action. Neither the finite-\(L\) Ward cut nor any uncomputed local Hamiltonian is used in this result.
