# Exterior matter rigid-antifield bubble in the physical standard gauge

Compute the ordinary bulk four-dimensional chiral supersymmetry vertex with an exterior matter spinor antifield and an exterior conjugate scalar, at order \(\hbar g^2\) for massless Abelian \(\mathcal N=1\) matter with \(W=0\). The \(\sigma=1\) physical standard gauge is the same in BMHV and Costello heat comparisons; in particular the mixed vector–auxiliary covariance is **not zero**. All coefficients below are relative to the tree transformation in fixed BV coordinates. This is an independent one-rigid-ghost action calculation, without an insertion of a composite operator.

## 1. Off-shell projections and incidence

Use one charged chiral multiplet of charge \(e_i\) in an anomaly-free collection and define \(a=ge_i\). Retain the vector auxiliary \(D\), Nakanishi–Lautrup field \(B'\), and matter auxiliaries \(F,\bar F\). Denote the two physical projections of the four-component matter Majorana field by \(\psi,\bar\psi\) as in the manuscript; no Weyl propagator or Wick rule is used in the graph below. Use the same chiral rigid coefficient \(\xi\) in all vertices. In particular write \(L_\mu(\xi)\) for the linear map from the barred gradient index to the component multiplying \(\bar\psi^\ddagger\), with tree density
\[
 S_{\beta,0}=\sqrt{2}\,L_\mu(\xi)(\partial_\mu\bar\phi)\bar\psi^\ddagger .
\]
This defines the sole exterior Clifford tensor from the tree action; it is never traced or continued into a hatted direction. We use the ordering with the antifield at the right in this formula.

Let \(\alpha,\beta,\gamma,\delta\) be the relative one-loop corrections to the tree \(s_\xi\phi,s_\xi\bar\psi,s_\xi\psi,s_\xi\bar F\), and \(Z_\phi,Z_\psi,Z_F\) the relative corrections to the field quadratic coefficients. In the physical four-dimensional **local restored action**, the two linear Ward conditions in this basis are
\[
 Z_\phi+\alpha=Z_\psi+\beta,\qquad
 Z_\psi+\gamma=Z_F+\delta .
\]
For the first condition vary the scalar kinetic term with the \(\xi\psi\) transformation and the Majorana kinetic term with the \(\xi\partial\bar\phi\) transformation; the tree coefficients cancel after one integration by parts. For the second, the Majorana variation by \(\xi F\) and \(F\bar F\) variation by \(\xi\partial\bar\psi\) cancel at tree level. Expanding each product of kinetic and transformation coefficients to first order gives the equations above. The identities hold *after* restoration; they do not assert the ordinary bare graphs satisfy them. At \(W=0\), the physical auxiliary is free, and the ordinary \(\alpha,\gamma,Z_F\) graphs are absent: the matter scalar and unbarred spinor antifield expressions are quadratic in their rigid part and their gauge parts cannot connect an internal Abelian ghost once the free rigid antighost–gaugino mixing has vanished. One may choose canonical finite terms that change these coefficients together; here they are left in the original coordinates.

For \(\beta\), the nonlinear exterior antifield vertex is \(-i\sqrt{2}\,a L_\mu(\xi)V_\mu\bar\phi\,\bar\psi^\ddagger\). The other ordinary vertex supplies the exterior \(\bar\phi\) and must have an internal \(\phi\). The ordinary scalar vector current provides one completion. **The ordinary \(D\bar\phi\phi\) vertex provides a second completion**, joined by \(\langle V D\rangle_\sigma\). In contrast no ordinary \(B'\bar\phi\phi\) vertex exists. A seagull cannot replace the degree-three partner in a one-loop 1PI bubble with these two exteriors, and the gauge-Yukawa partner has no interior \(\phi\) plus vector or auxiliary slot. The exterior antifield's gauge ghost vertex has no interacting Abelian antighost end in the common \(\sigma=1\) gauge with the free rigid differential accounted for. A quadratic rigid exterior-antifield vertex linked by a propagator to a self-energy is not 1PI. This leaves two completions, not one. No hatted gamma appears.

## 2. Signed numerators

Let \(\bar\phi(p)\) be the exterior conjugate scalar, \(p^2>0\), with the antifield at \(-p\). At the ordinary vertex take incoming internal \(\phi(k)\) and vector or auxiliary momentum \(-p-k\). The scalar current action vertex is \(+a(k-p)_\nu\); this follows by expanding \(i a V_\nu[(\partial_\nu\bar\phi)\phi-\bar\phi\partial_\nu\phi]\). The auxiliary action vertex is \(-a\). With the positive Euclidean action convention the connected crossed product of the two distinct vertices has a **minus**, from the negative logarithm of the Wick expansion. The off-shell partner is purely bosonic, so there is no extra Majorana sign or factor. The two cross placements in the exponential cancel its \(1/2!\). With \(\mathcal D\) the scalar propagator factor, the relevant vector contractions in the declared order are
\[
 \langle V_\mu(p+k)V_\nu(-p-k)\rangle
    =\delta_{\mu\nu}\mathcal D(p+k),\qquad
 \langle V_\mu(p+k)D(-p-k)\rangle
    =+\sigma(p+k)_\mu\mathcal D(p+k).
\]
The second sign follows by substituting the momentum of the **auxiliary** in \(\langle V_\mu(-\ell)D(\ell)\rangle=-\sigma\ell_\mu\mathcal D(\ell)\). Thus the numerators, relative to the common factor \(+i\sqrt2 a^2 L_\mu(\xi)\mathcal D(k)\mathcal D(k+p)\), are
\[
 N_{V,\mu}=(k-p)_\mu,\qquad N_{D,\mu}=-\sigma(k+p)_\mu.
\]
The tree vertex has numerator \(+i\sqrt2 L_\mu(\xi)p_\mu\). The bubble average is exactly \(\int k_\mu\mathcal D(k)\mathcal D(k+p)=-p_\mu I_{11}(p)/2\), with \(I_{11}=\int d^dk/(2\pi)^d\,\mathcal D(k)\mathcal D(k+p)\) (or four-dimensional in the heat regulator). This follows from \(k\mapsto-k-p\), also at finite heat times when integrated over the same two original profiles. The two relative graph factors are \(-3 a^2 I_{11}/2\) and \(-\sigma a^2 I_{11}/2\). At \(\sigma=1\) the loop momentum even cancels pointwise in the sum \(N_V+N_D=-2p\), giving the entire ordinary 1PI coefficient
\[
 \beta_{\rm ordinary}=-2\hbar a^2 I_{11}(p).
\]
The \(\sigma\) parameter in these two numerators only identifies the mixed contraction; this is not a computation in a general nonstandard gauge with an interacting rigid mixing.

## 3. Independent finite comparison

The BMHV pole comes from the scalar two-edge logarithm; no \((d-4)\) tensor multiplies it. At heat \(L=\infty\), with both time lower bounds \(\varepsilon\), Schwinger parameters \(s+t=u,\ x=s/u\) give
\[
 I^{\rm HK}_{11}=\frac1{(4\pi)^2}
   \int_0^1 dx\int_{\varepsilon/\min(x,1-x)}^\infty
       \frac{du}{u}\,e^{-u x(1-x)p^2}.
\]
After matching the same subtraction scale, the finite heat-minus-uniform-\(\overline{\mathrm{MS}}\) difference is \((4\pi)^{-2}[-\gamma_E+\int_0^1 \log\min(x,1-x)\,dx]=-(\gamma_E+1+\log2)/(4\pi)^2\). The boundary logarithms are integrable; the exponential-integral expansion is uniform since \(x(1-x)/\min(x,1-x)\le 1\). Consequently the relative **ordinary** rigid antifield shift is
\[
 \left(\beta_{\rm HK}-\beta_{\rm DR}\right)_{\rm ordinary}
  =+\frac{2\hbar g^2e_i^2}{(4\pi)^2}(\gamma_E+1+\log2).
\]
Omitting the \(VD\) graph would give \(3/2\) in place of \(2\) in this formula and in the relative pole coefficient. Holding \(\alpha\) fixed, the restoring shift required on \(\beta\) is \(Z_\phi-Z_\psi-\beta_{\rm ordinary}\) in each prescription's local part, not the negative of the ordinary vertex by itself. The kinetic coefficients, the separate \(\bar F^\ddagger\) row (which has both a vector–fermion bubble and a gaugino–scalar gauge-Yukawa bubble), and the BV implementation of those finite corrections are distinct. This computation closes the ordinary \(\beta\) entry, not the whole rigid Ward identity or the physical \(Q_1\).

[Replay](replay-rigid-matter-antifield.js) checks the exact two numerators, their reflection identity and the independent proper-time scale constant.

[The subsequent same-gauge kinetic and auxiliary calculation](rigid-auxiliary-and-scalar-kinetic.md) supplies the finite terms for both quadratic projections.
