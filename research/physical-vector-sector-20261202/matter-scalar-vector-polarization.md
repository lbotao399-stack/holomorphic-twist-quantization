# Charged matter scalar contribution to the ordinary vector Hessian

Compute the complex matter-scalar part of the one-loop \(V(-p)V(p)\) coefficient in untwisted four-dimensional \(\mathcal N=1\) gauge theory. Use massless matter at arbitrary fixed Euclidean \(p^2>0\), and set the other external fields to zero, including \(D\). This is one contribution of a chiral multiplet, **not** the complete chiral multiplet or a rigid Ward identity. It supplements the [pure-vector matching](vector-two-point-common-gauge.md), using the same original-line edgewise proper-time cutoff with \(L=\infty\) and the same four-dimensional uniform \(\overline{\mathrm{MS}}\) and heat subtraction scales.

Let \(t^a\) be Hermitian gauge generators in the matter representation \(R\), \(D_\mu=\partial_\mu-igV_\mu^at^a\), and \(T_R^{ab}=\operatorname{tr}_R(t^a t^b)\). Strip \(g^2T_R^{ab}\), the one-loop \(\hbar\), and the scalar integral normalization \((4\pi)^{-2}\) from the final coefficients. A complex scalar contributes \(+\operatorname{Tr}\log(-D^2)\); the quadratic bubble carries the minus from the second logarithm term and the Hessian cancels its \(1/2\). The quadratic seagull has Hessian factor 2. The two graphs in this scalar-sector coefficient are therefore
\[
 -\int \frac{(2k-p)_\mu(2k-p)_\nu}{k^2(k-p)^2}
   +2\delta_{\mu\nu}\int\frac1{k^2},
\]
where each integral uses its own loop measure and the heat regulator multiplies each **original** ordinary line by \(e^{-\varepsilon k_{\rm line}^2}\). The matter scalar is a physical field; no background-field gauge for the quantum vector is being imposed.

## Transverse projection

For a fixed unit polarization \(e\perp p\), the numerator is \(-4(k\cdot e)^2\). Let \(T=t+s,\ x=t/T,\ \Delta=x(1-x)p^2\), where \(t,s\) are the two ordinary Schwinger times. Gaussian integration gives the bubble \(-2\int_0^1 dx\int dT\,T^{-2} e^{-T\Delta}\) in four dimensions. In DR \(d=4-2\eta\), the Gaussian gives \(T^{-2+\eta}\) in place of \(T^{-2}\); the variance of the fixed physical component is precisely \(1/(2T)\) in both calculations. Including the dimensional scale and subtracting the \(1/\eta\) term of \(-2\Gamma(\eta-1)\Delta^{1-\eta}\) gives \(2\int_0^1 dx\,\Delta[1+\log(\mu^2/\Delta)]\). The DR seagull vanishes as scaleless.

In heat regularization \(T\ge T_0=\varepsilon m(x)\), \(m(x)=1/\min(x,1-x)\). Integration by parts gives
\[
 \int_{T_0}^\infty T^{-2}e^{-T\Delta}dT
 =e^{-T_0\Delta}/T_0-\Delta E_1(T_0\Delta)
 =1/T_0+\Delta[\gamma_E-1+\log(T_0\Delta)]+O(T_0\Delta^2).
\]
Here \(E_1(y)=\int_y^\infty e^{-v}dv/v\), and \(T_0\Delta=\varepsilon p^2\max(x,1-x)\) makes the expansion uniform after integration in \(x\). The bubble has masslike term \(-1/(2\varepsilon)\), since \(\int_0^1dx/m(x)=1/4\). The single-edge seagull is \(+2/\varepsilon\). Subtract the sum \(+3/(2\varepsilon)\) separately, with zero finite masslike term. Subtract the logarithm \(\frac13 p^2\log(1/(\varepsilon\mu^2))\). The finite heat-minus-DR transverse result is
\[
 -2\int_0^1dx\,\Delta(\gamma_E+\log m(x))
 =p^2\left[-\frac{\gamma_E+\log2}{3}-\frac7{36}\right].
\]
Indeed \(2\int_0^{1/2}(x-x^2)(-\log x)\,dx=(\log2)/6+7/72\).

## Longitudinal projection

For \(e=p/|p|\) the numerator is \(-[k^2-(k-p)^2]^2/p^2\). Without the two profiles all reduced terms integrate to zero in DR by shifting the scalar denominator; the seagull is likewise scaleless. With two heat profiles, define \(k'=k-p\) and
\[
 J=\int\frac{e^{-\varepsilon(k^2+(k')^2)}}{k^2},\qquad
 M=\int\frac{k\cdot p}{k^2}e^{-\varepsilon(k^2+(k')^2)} .
\]
Expanding the numerator and using \(k\leftrightarrow p-k\) gives \(-2J+4M/p^2\) for the longitudinal bubble. Gaussian integration, still with the original two profiles, gives
\[
 (4\pi)^2J=\int_\varepsilon^\infty\frac{dt}{(t+\varepsilon)^2}
      e^{-\frac{t\varepsilon}{t+\varepsilon}p^2},\qquad
 (4\pi)^2 M=p^2\varepsilon\int_\varepsilon^\infty\frac{dt}{(t+\varepsilon)^3}
      e^{-\frac{t\varepsilon}{t+\varepsilon}p^2}.
\]
The constant bubble term is \(-2/(2\varepsilon)+4\varepsilon/(8\varepsilon^2)=-1/(2\varepsilon)\). In the first jet in \(p^2\), \(-2J\) gives \(+3p^2/4\) and \(4M/p^2\) gives \(-p^2/3\), because \(\int_\varepsilon^\infty t\,dt/(t+\varepsilon)^3=3/(8\varepsilon)\) and \(\int_\varepsilon^\infty t\,dt/(t+\varepsilon)^4=1/(12\varepsilon^2)\). The exponent is bounded by \(\varepsilon p^2\), so the remaining error is \(O(\varepsilon p^4)\) at fixed \(p\). With the same seagull and mass subtraction as above the heat-minus-DR longitudinal result is \(+5p^2/12\). There is no longitudinal logarithm.

Equivalently the combined **complex-scalar contribution** to the kinetic Hessian difference is
\[
 \boxed{\frac{\hbar g^2T_R^{ab}p^2}{(4\pi)^2}
 \left[-\left(\frac{\gamma_E+\log2}{3}+\frac7{36}\right)\mathsf P_T
       +\frac5{12}\mathsf P_L\right].}
\]
The common heat power divergence was not included in this boxed expression. This entry must be combined with the actual single-Majorana chiral-projector BMHV matter fermion kernel, the matter-induced auxiliary and rigid-antifield entries and the restoring action before making a statement about the physical charge. No superpotential vertex can enter this one-loop two-vector scalar-only graph at the stated field degree.
