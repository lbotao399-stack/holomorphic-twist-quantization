# Arbitrarily distributed holomorphic derivatives at order g squared

## 1. Completed source and exact coefficient

Keep the massless original BMHV continuation, directed matter representation, invariant cubic superpotentials, and elementary restoration convention of Stage 28. Use minimal source poles, the explicitly calculated finite ordinary-gauge restoring source, and zero independent homogeneous finite source and classical-partner terms. Normal products preserve ordinary translations.

For every pair of finite ordered derivative words, the following gauge-singlet completed matter source now has a recovered pure-\(g^2\), two-antichiral-gaugino coefficient:

\[
\left(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_i\right)
\left[D_{+\dot b_1}\cdots D_{+\dot b_s}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right].
\tag{1}
\]

Its differentiated classical partner is nonzero and is included. The result applies to arbitrary \(r,s\geq0\) and arbitrary dotted indices at each position. It computes this output coefficient, not the complete general-theory map on every field or every coupling monomial. Physical Noether-current identification remains separate from the specified source normalization.

For ordered external fields \(\bar\lambda^A_{\dot c}(p),\bar\lambda^B_{\dot d}(q)\), the complete amputated coefficient is

\[
\begin{aligned}
&\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)\epsilon^{\dot c\dot d}
\,2\int_{\substack{x_i\geq0\\x_0+x_1+x_2=1}}dx_1dx_2
\Bigg[
\prod_{u=1}^{r}i[x_0p+(x_0+x_1)q]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)p+x_2q]_{+\dot b_v}
\\
&\hspace{135pt}
+\prod_{u=1}^{r}i[x_0q+(x_0+x_1)p]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)q+x_2p]_{+\dot b_v}
\Bigg].
\end{aligned}
\tag{2}
\]

Here \(t_A=i\rho_A\), as in the original action. Both full external four-momenta remain independent. The two terms retain the actual external-fermion interchange; no external gaugino is replaced by a ghost or a chosen polarization.

Equation (2) has a completely evaluated finite-sum form. In the next formula, a subset \(S\subseteq\{1,\ldots,r\}\) selects antiscalar-word derivatives that act on the first output gaugino, and \(T\subseteq\{1,\ldots,s\}\) selects matter-fermion-word derivatives that act on that same output. The symbols \(|S|,|T|\) count those selected positions. Empty derivative products act as the identity. The corresponding local density is

\[
\begin{aligned}
&s_1\!\left[
\left(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_i\right)
\left[D_{+\dot b_1}\cdots D_{+\dot b_s}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\right]\Big|_{g^2,\,\bar\lambda\bar\lambda}
\\
&=\frac{i\sqrt2g^2}{8\pi^2(r+s+2)!}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\sum_{S\subseteq\{1,\ldots,r\}}
\sum_{T\subseteq\{1,\ldots,s\}}
\sum_{k=0}^{r-|S|}\sum_{l=0}^{|T|}
\binom{r-|S|}{k}\binom{|T|}{l}
\bigl(|S|+k\bigr)!
\bigl(r-|S|-k+l\bigr)!
\bigl(s-l\bigr)!
\\
&\qquad\times
\left[
\left(\prod_{u\in S}\partial_{+\dot a_u}\right)
\left(\prod_{v\in T}\partial_{+\dot b_v}\right)
\bar\lambda^A_{\dot c}
\right]
\left[
\left(\prod_{u\notin S}\partial_{+\dot a_u}\right)
\left(\prod_{v\notin T}\partial_{+\dot b_v}\right)
\bar\lambda^{B\dot c}
\right].
\end{aligned}
\tag{3}
\]

The factorial coefficient follows by expanding
\(x_0^{|S|}(x_0+x_1)^{r-|S|}(x_1+x_2)^{|T|}x_2^{s-|T|}\)
and applying

\[
\int_{\substack{x_i\geq0\\\sum_i x_i=1}}
x_0^{u}x_1^{v}x_2^{w}\,dx_1dx_2
=\frac{u!v!w!}{(u+v+w+2)!}.
\tag{4}
\]

The local density includes the factor \(1/2\) relative to an ordered two-fermion amputated coefficient. Symmetry of \(\operatorname{tr}(t_A t_B)\), together with the original Grassmann and dotted-antisymmetric contractions, combines the two terms of (2) into (3).

At \(r=s=0\), (3) gives
\(i\sqrt2g^2\operatorname{tr}_{\mathcal R}(t_A t_B)
\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}/(16\pi^2)\).
With one derivative it gives the completed coefficient
\(i\sqrt2g^2\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c})/(32\pi^2)\).
All three placements at derivative degree two reproduce equations (9) and (10) of [the explicit higher-derivative matching](chiral_derivative_higher.md).

## 2. Why the ordinary Ward identity holds for every word

The ordinary fermion-gauge triangle has two fermion numerators. The scalar-gauge triangle has one fermion numerator and one scalar-vertex momentum. Each therefore has at most two barred loop-momentum factors before the source derivatives are attached. A Feynman shift does not increase this bound.

All source derivatives carry the same undotted index. Hence

\[
\sum_\mu\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0.
\tag{5}
\]

At most two derivative loop factors can survive a Gaussian pairing: any additional one would have to pair with another derivative loop factor. The complete generator through degree two is therefore sufficient at every source derivative order. The calculation retains that entire generator and the shifted-denominator terms, including angular rank two. The surviving ordinary densities have generator degrees zero and one. This is a numerator-degree proof, not an inference from tests at a finite derivative order.

The degree-two angular numerator itself vanishes before the shifted denominator is multiplied. Every pairing in the fermion triangle contains either a null inner product in (5) or the original source-adjacent row \((\sigma^\mu_{+\dot a}\gamma_\mu)_{+,\alpha}=0\). This holds for both the vector and axial original gauge vertices. In the scalar triangle the three pairings give a null inner product times \(\gamma_\mu\), or a scalar-vertex direction multiplying that same zero spinor row. The certificate checks all these tensors with every vector and spinor entry. Thus the conclusion does not use the barred restriction of the shifted-denominator polynomial and also excludes its possible external-hatted terms.

For the proof only, introduce independent commuting derivative-generating variables \(\theta_1^{\dot a}\) and \(\theta_2^{\dot a}\) for the two source factors. Every original routing has one of the two sets of source-antiscalar momentum corners

\[
\{0,p,p+q\},\qquad\{0,q,p+q\}.
\tag{6}
\]

The source matter momentum is always \(p+q\) minus the source antiscalar momentum. Let \(x_C,x_W\geq0\), \(x_C+x_W\leq1\), be the parameters of the nonzero single-momentum corner and the \(p+q\) corner. The original Feynman parameters are merely permuted to these three corners. No momentum determinant is inverted.

After the original vector is varied into a second gaugino, the complete nonzero ordinary fermion-triangle Ward density on the \(p\) triangle is, in units
\(\sqrt2g^2\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)/(16\pi^2\epsilon)\),

\[
2i\epsilon^{\dot c\dot d}
-2(\theta_1^{\dot c}-\theta_2^{\dot c})
\epsilon^{\dot d\dot e}
\bigl[(1-x_C-x_W)p+(1-x_W)q\bigr]_{+\dot e}.
\tag{7}
\]

On the \(q\) triangle it is

\[
2i\epsilon^{\dot c\dot d}
+2(\theta_1^{\dot d}-\theta_2^{\dot d})
\epsilon^{\dot c\dot e}
\bigl[(1-x_W)p+(1-x_C-x_W)q\bigr]_{+\dot e}.
\tag{8}
\]

The scalar-triangle densities are exactly the negatives of (7) and (8), on their respective triangles. The transpose-colour densities and all undotted external gaugino entries are zero. The common exponential on each triangle is the exponential of \(i\theta_1\) times its source-antiscalar momentum plus \(i\theta_2\) times its source-matter momentum.

Thus the entire ordinary fermion-plus-scalar Ward density is zero **pointwise**, before integrating any Feynman parameter or differentiating either generator. There is no boundary discard or integration-by-parts assumption. The identity is polynomial in all eight external barred momentum components and therefore also holds when those momenta are collinear or exceptional.

The certificate stores both separate nonzero densities, their sum, and all 12 original parameter/orientation maps. It also compares the separate nonzero family results at derivative degrees three and four with direct original-word differentiation, using an independent Leibniz and Dirichlet calculation.

## 3. Every connection position and its full ordinary partner

The remaining ordinary source graphs are the explicit order-\(g\) connections with one original antichiral gauge Yukawa. For a connection at a specified position in the antiscalar word, derivatives to its left act on \(p+xq\), derivatives to its right on \(xq\), and derivatives on the matter-fermion word on \((1-x)q\). Its coefficient is the original \(-\sigma^\mu_{+\dot a}\).

For a connection at a specified position in the matter-fermion word, the corresponding factors are \(p+(1-x)q\), \((1-x)q\), and \(xq\), with coefficient \(+\sigma^\mu_{+\dot b}\). Summing the actual positions implements the ordered covariant words without commuting their derivatives.

The original vector transformation gives, entry by entry,

\[
\sum_\mu\sigma^\mu_{+\dot a}
(\xi^{\mathrm T}C_4\gamma_\mu\Lambda^A)
=-2\bar\lambda^A_{\dot a}.
\tag{9}
\]

The two partner coefficients are therefore \(+2\delta_{\dot c\dot a}\) and \(-2\delta_{\dot c\dot b}\). This identity holds before the matter loop is integrated. Source-connection variation and partner insertion consequently have identical full nonlocal amplitudes for every position and every word, including their positive powers of \(\epsilon\).

Their exact one-parameter moments are

\[
\begin{aligned}
&\left(\frac{e^{\gamma_E}\mu^2}{4\pi}\right)^\epsilon
\frac{\Gamma(\epsilon)}{(4\pi)^{2-\epsilon}}
(q^2)^{-\epsilon}
\int_0^1x^{u-\epsilon}(1-x)^{v-\epsilon}\,dx
\\
&=\frac{e^{\gamma_E\epsilon}(\mu^2)^\epsilon}{16\pi^2}
\Gamma(\epsilon)(q^2)^{-\epsilon}
\frac{\Gamma(u+1-\epsilon)\Gamma(v+1-\epsilon)}
{\Gamma(u+v+2-2\epsilon)}.
\end{aligned}
\tag{10}
\]

The numerator supplies the additional factor \(i(1-x)(\gamma^\mu)_{+,\alpha}q_\mu\). The exact spinor identity
\((\sigma^\mu_{+\dot a}\gamma_\mu)_{+,\alpha}=0\)
eliminates its possible contraction with a derivative loop factor. The single hatted numerator is a zero rank-one terminal constant-spinor bilinear. Equation (10) is therefore the full bubble evaluation, rather than its pole alone. The explicit mixed two-derivative partner and its \(\pm1/9\) finite corrections are retained in [the higher-derivative packet](chiral_derivative_higher.md).

Combining this exact connection/partner equality with (7) and (8) establishes the full ordinary source/partner pole matching at every derivative word. The identical ordinary nonlocal partner is subtracted as \(R^{(1)}Q_0\mathcal O\); it is not declared zero.

## 4. Finite source restoration and remaining original-field census

The ordinary fermion-gauge triangle has a nonzero finite hatted source density. On the \(q\) triangle it is

\[
-i\operatorname{tr}_{\mathcal R}(\rho_A^{\mathrm T}\rho_B)
\sigma^\mu_{+\dot e}\epsilon^{\dot e\dot d},
\tag{11}
\]

in units \(\sqrt2g^2/(16\pi^2)\); it is independent of both derivative generators and both Feynman parameters. Its other colour/cell entries are zero. Equation (11) is exactly minus the transpose-colour part of the previously evaluated finite ordinary-gauge restoring source, before varying the external vector. The scalar triangle and the connection/partner bubbles have no finite hatted residue. The certificate checks all these statements as complete original vector/spinor tensors.

The direct differentiated-source defect remains zero: the undifferentiated completed-source defect is zero, and the continuation of \(Q_-V_{+\dot a}\) is the original barred transformation at every connection position. The remaining supersymmetry and ordinary-gauge breaking triangles are the all-word densities already proved in [chiral_derivative.md](chiral_derivative.md). Their sum with the restored source gives (2).

Extra derivatives do not alter the original graph species or coupling count. A one-loop one-particle-irreducible cycle in this channel still has only the two ordinary matter triangles and the explicit connection bubble. The two-gaugino classical partner contains the corresponding connection variations. Cubic superpotential vertices would require additional external matter; their scalar classical partner cannot reach this two-field output at the specified coupling.

The gaugino-antifield candidate still cannot close the required matter cycle: its quadratic original action term has one internal endpoint and is a bridge, while its order-\(g\) term has two unmatched vector legs when combined with the one permitted Yukawa. The possible rigid-supersymmetry-ghost/vector-antifield source is excluded separately: its original vector-antifield variation vertex has only one dynamical gaugino endpoint and hence is a bridge when attached to the source matter/Yukawa cycle. Matter-antifield terms retain a matter factor. Extra derivative placements do not change these exclusions. Finite bulk antibrackets act on one original matter factor and leave the other.

A possible hatted-vector source pole is sewn with the original vector variation before any terminal evaluation; that variation supplies a separately zero rank-one constant-spinor bilinear. The ordinary barred-vector triangles have at most two hatted Clifford factors, irrespective of the source derivative count. Rank-one and rank-two terminal bilinears vanish under the original transpose condition. Two external hatted numerator momenta do not supply the loop degree needed for the triangle pole; derivative loop factors cannot pair with one another. Possible hatted dependence from the shifted denominator would multiply the degree-two generator coefficient, which is identically zero in the complete ordinary tensor calculation. These exclusions preserve open hatted indices until the required sewing and apply to the specified source, coupling, and field output.

Independent homogeneous finite field-strength sources with derivatives would change the off-shell representative. Their coefficients are fixed to zero here, in the same translation-covariant prescription as the degree-zero, one, and two calculations. This condition is part of the result.

## 5. Reproduction

The new exact density certificate contains 260 checks, including all complete ordinary Ward densities, the explicit spinor formulas (7) and (8), the finite hatted source density, the original connection/partner tensor, the degree-two angular numerators before multiplication by the shifted denominator, and independent nonzero higher-word moment comparisons.

```bash
python stage29/chiral_derivative_higher_density.py --check
```

The earlier anomaly-triangle and explicit low-degree matching certificates remain independent:

```bash
python stage29/chiral_derivative.py --check
python stage29/chiral_derivative_matching.py --check
python stage29/chiral_derivative_higher.py --check
```

No heat-kernel kernel, reduced-field amplitude, on-shell relation, external polarization, or gaugino-to-ghost substitution is used in this proof. The result closes the arbitrary-word leading-\(g^2\) two-gaugino coefficient of (1); other general-theory \(Q_1\) channels, higher coupling degrees, and \(Q_2,Q_3\) are separate calculations.
