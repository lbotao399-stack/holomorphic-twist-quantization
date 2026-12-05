# Local curvature-squared source into two charged scalars at nonzero transfer

Extend the [integrated-source scalar mixing](curvature-squared-matter-scalar-mixing.md) for \(O_F=\tfrac14 F^a_{MN}F^{a,MN}\) to a local scalar source \(J_F(x)\) with nonzero momentum. We compute the otherwise invisible \( (-\Box J_F)\bar\phi\phi\) row of the **incoming** operator map, at order \(\hbar g^2\), with matter in a unitary representation of an anomaly-free theory. Use the literal full-dimensional curvature and scalar-vector action in BMHV, \(d=4-2\eta\), and the original-edge four-dimensional Costello heat prescription, with the common gauge, \(D,B'\) retained and rigid ghosts zero in the ordinary source calculation. Let \(C_R\) denote \(\sum_a t^a t^a\) on an irreducible block and \(\bar\phi(p),\phi(q),J_F(-p-q)\) the physical Euclidean Fourier inputs with \(p^2,q^2,(p+q)^2>0\). Put \(\rho=p+q\); spatial and Euclidean time components are treated uniformly. The source enters the action with plus sign.

## 1. Transverse quadratic mark and primitive census

For incoming momenta \(a,b\) on the two vector legs, the literal Hessian of the marked quadratic curvature is
\[
  K_{MN}(a,b)=-a\cdot b\,\delta_{MN}+b_M a_N .
\]
The signs follow from the two Fourier derivatives acting on \(F\), and this tensor becomes the positive transverse kinetic block at \(b=-a\). It is transverse separately: \(a_M K_{MN}=K_{MN}b_N=0\). Thus mixed vector–auxiliary contractions and longitudinal antifield endpoints still vanish with **nonzero** source transfer; assuming transversality only at \(a=-b\) is not needed. The exchange from two scalar currents and the scalar seagull with its vector pair split by the source are the only one-loop primitives. The cubic marked curvature plus a cubic ordinary scalar current would have both external scalars at the same ordinary vertex and a bridge; the internal color tadpole is also zero. The quartic mark has no scalar endpoint at the stated valence. No matter superpotential or fermion vertex can receive these two transverse vector ends.

Strip \(\hbar g^2 C_R\). The ordinary exchange has a negative Wick cumulant, and differentiating its vector propagator adds another minus, for positive marked exchange. The ordinary scalar seagull is positive and differentiating its vector pair gives negative marked seagull. There is no extra factor of two on the seagull: the marked quadratic Hessian already differentiates both identical vector slots and the fixed ordinary vector pair is Wick contracted once. In heat each marked split **retains both profiles** and the exchange has its third scalar profile.

## 2. Generic-momentum exchange

Take internal scalar momentum \(k\), and \(a=k+p,b=q-k\) at the source. The two ordinary scalar-current momenta are \(k-p=a-2p\), \(q+k=2q-b\). Separate transversality therefore gives
\[
 E(p,q)=\int \frac{-4p_M K_{MN}(a,b)q_N}{k^2 a^2 b^2}.
\]
The loop measures and profiles are implicit. This exact numerator is already quadratic in the exterior momenta even though there are higher powers of them as well. For example \(q=-p\) reduces to the earlier positive \(4[p^2-(p\cdot k)^2/k^2]\) leading jet. There is no heat profile derivative in the second-order local exchange jet, because every such derivative would act on a strictly higher external degree.

For an explicit DR form set \(x_0,x_1,x_2\ge0\), \(x_0+x_1+x_2=1\), associating them to \(k,a,b\). Write \(\Delta=x_0x_1p^2+x_0x_2q^2+x_1x_2\rho^2\), and let \(I_n(\Delta)=\mu^{2\eta}\int d^d\ell/[(2\pi)^d(\ell^2+\Delta)^n]\). The shifted constant momenta of \(a,b\) are \((1-x_1)p+x_2q\) and \(x_1p+(1-x_2)q\); their quadratic contraction against the two external currents leaves \(x_1x_2[(p\cdot q)^2-p^2q^2]\). The centered angular integral of the loop terms is \(-4(1-1/d)(p\cdot q)\ell^2\). Hence the full exchange is
\[
 E_{\rm DR}
 = \int_{\rm simplex} dx_1 dx_2
   \big[-2(d-1)(p\cdot q) I_2(\Delta)
       +8 x_1x_2((p\cdot q)^2-p^2q^2) I_3(\Delta)\big].
\]
Here the factor of 2 from the Feynman parameters and the radial identity \(\int \ell^2/(\ell^2+\Delta)^3=(d/4) I_2(\Delta)\) are included. The simplex second term is UV finite and is not generally zero even when the local exchange Taylor coefficient vanishes.

For the finite local comparison, the masked UV coefficient of \(-p\cdot q\) is \(A(d)=4(1-1/d)\), so \(A(4)=3\), \(2A'(4)=1/2\). Three original profiles give \(H_3=\gamma_E+1+\log3\) in the pinned common subtraction prescription. Thus the finite heat-minus-DR exchange coefficient on \(-p\cdot q\) is \(1/2-3H_3\). At fixed \(p,q\), the portion beyond the external quadratic UV jet is integrable at large loop momentum and near the separated propagator singularities, and is common to the two prescriptions after removing the cutoff. This is why differences of finite nonlocal form factors need not be set to zero individually to extract the local map.

## 3. The seagull supplies a new, independent source-derivative coefficient

Route \(a=\ell,b=\rho-\ell\) on the two source legs at the seagull. Since \(\operatorname{tr} K=-(d-1)a\cdot b\), the marked seagull is
\[
  S_{\rm DR}=(d-1)\int\frac{a\cdot b}{a^2b^2}
       =\frac{d-1}{2}\rho^2 I_{11}^{\rm DR}(\rho).
\]
Here \(a\cdot b=(\rho^2-a^2-b^2)/2\) and the reduced single-denominator integrals are separately scaleless in DR. This term was a scaleless tadpole for an integrated source, but is an ordinary bubble at \(\rho\ne0\). In the heat prescription define, for \(h_\varepsilon(\ell)=e^{-\varepsilon\ell^2}\) at infinite upper time,
\[
 J_\varepsilon(\rho)=\int\frac{d^4\ell}{(2\pi)^4}
       \frac{h_\varepsilon(\ell)h_\varepsilon(\rho-\ell)}{\ell^2}.
\]
Reflection equates the two reduced integrals, and therefore \(S_{\rm HK}=\frac32\rho^2 I^{\rm HK}_{11}(\rho)-3J_\varepsilon(\rho)\). Both profiles remain on \(J_\varepsilon\), unlike a one-edge tadpole. Gaussian integration gives
\[
 (4\pi)^2J_\varepsilon(\rho)=
 \int_\varepsilon^\infty\frac{dt}{(t+\varepsilon)^2}
       e^{-t\varepsilon\rho^2/(t+\varepsilon)}
 =\frac1{2\varepsilon}-\frac38\rho^2+O(\varepsilon\rho^4).
\]
Indeed \(\varepsilon\int_\varepsilon^\infty t\,dt/(t+\varepsilon)^3=3/8\), and the exponent argument is bounded by \(\varepsilon\rho^2\). Subtract the heat power term \(-3/[2(4\pi)^2\varepsilon]\) with zero finite scalar mass source. The finite contact from \(-3J_\varepsilon\) is **\(+9/8\)** in units \(\rho^2/(4\pi)^2\). The scalar two-edge integral contributes \(-3H_2/2\) to the heat-minus-DR contact, where \(H_2=\gamma_E+1+\log2\) in the pinned subtractions. There is an additional \(+1\) in that difference: \((d-1)/2=3/2-\eta\), so the DR evanescent numerator gives \(-1\) on the unit radial pole. The complete seagull difference is therefore
\[
 \left(\frac{17}{8}-\frac32H_2\right)\frac{\rho^2}{(4\pi)^2}.
\]

## 4. Local incoming source map and its rigid descendant

Combining the independently resolved structures, the finite raw incoming heat-minus-BMHV source matching at fixed fields is
\[
  \frac{\hbar g^2 C_R}{(4\pi)^2}\int
   \left[
      \left(\frac12-3H_3\right)J_F\,\partial_\mu\bar\phi\,\partial_\mu\phi
       +\left(\frac{17}{8}-\frac32H_2\right)(-\Box J_F)\bar\phi\phi
   \right]
\]
in the two-scalar zero-vector projection; the covariant completion of the first polynomial has not been determined by this projection. The source-derivative term is independent: setting \(q=-p\) removes it, while a generic \(p\cdot q=0\) isolates it in the regulator difference. It is not a wavefunction renormalization of an operator with a tree \(\bar\phi\phi\) component; \(O_F\) has none.

At the classical chiral rigid variation \(s_\xi\bar\phi=0,\ s_\xi\phi=-i\sqrt2\,\xi\psi\) in the manuscript convention, this incoming source difference has a corresponding ordinary variation \((- \Box J_F)\bar\phi\,(-i\sqrt2\,\xi\psi)\) with the same second coefficient. This supplies an explicit incoming contribution to the finite source-map commutator with \(s_0\). One must still compute the independent outgoing normalization of \(s_0O_F\), the direct Ward cuts/defects, and the matched bulk contribution to extract \(s_1O_F\). In particular the derivative term is not by itself a value for the supercharge. [Replay](replay-curvature-squared-local-scalar.js) checks the finite-transfer Ward tensor, the two UV jets, and the profiled seagull slope.
