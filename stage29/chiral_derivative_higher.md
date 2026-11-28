# Two distributed holomorphic derivatives: source and partner matching

This extends [the one-derivative calculation](chiral_derivative_matching.md) in the same massless original BMHV model and the same source normalization. The matter representation is arbitrary and directed; invariant cubic superpotentials remain allowed. The result below is the pure \(g^2\), two-antichiral-gaugino coefficient of the gauge-singlet completed matter source. Its differentiated classical partner is nonzero. It does not compute other output fields or other coupling monomials.

Minimal pole subtraction is used. The previously calculated finite ordinary-gauge restoring source is included, and independent homogeneous finite source and partner terms are zero. The source family is normalized to preserve the ordinary translation identity between the two derivative placements.

## 1. The original connection and its nonzero partner

For the antiscalar and the completed matter fermion, the order-\(g\) connections have opposite signs:

\[
D_{+\dot a}\bar\phi_i
=\partial_{+\dot a}\bar\phi_i
-gV^A_{+\dot a}\bar\phi_j(\rho_A)^j{}_i,
\qquad
D_{+\dot a}\psi_+^i
=\partial_{+\dot a}\psi_+^i
+gV^A_{+\dot a}(\rho_A)^i{}_j\psi_+^j.
\]

The original transformation \(Q_-V^A_{+\dot a}=-2\bar\lambda^A_{\dot a}\) gives the two connection partners with coefficients \(+2g\) and \(-2g\). For the mixed placement their contribution is

\[
2g\bar\lambda^A_{\dot a}\bar\phi_i(\rho_A)^i{}_j
\partial_{+\dot b}\psi_+^j
-2g\bar\lambda^A_{\dot b}
(\partial_{+\dot a}\bar\phi_i)(\rho_A)^i{}_j\psi_+^j.
\tag{1}
\]

For two derivatives on one factor, the outer derivative also acts on the inserted connection or gaugino. The program includes every such position, retaining the displayed order of the derivatives. An order-\(g^2\) source connection would require at least one additional order-\(g\) Yukawa to reach these outputs and therefore cannot enter this coupling coefficient.

## 2. Actual sums of the ordinary source poles

The output fields are \(V^A(p)\) and \(\bar\lambda^B(q)\). The original linear field strength \(\mathfrak f_{\mathrm{lin}}^A(p)\) and \(t_A=i\rho_A\) are exactly those of the one-derivative calculation. Summing both cyclic orders of the ordinary fermion-gauge triangle, the scalar-gauge triangle, and all explicit source-connection bubbles gives:

\[
\begin{aligned}
&\left.
\Gamma^{(1)}_{(D_{+\dot a}D_{+\dot b}\bar\phi_i)
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\;\to\;V\bar\lambda}
\right|_{\epsilon^{-1}}
\\
&=-\frac{i\sqrt2g^2}{16\pi^2\epsilon}
\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\mathfrak f_{\mathrm{lin}}^A(p)
\left[
\frac13p_{+\dot a}\bar\lambda^B_{\dot b}(q)
+\left(\frac13p_{+\dot b}+q_{+\dot b}\right)
\bar\lambda^B_{\dot a}(q)
\right],
\end{aligned}
\tag{2}
\]

\[
\begin{aligned}
&\left.
\Gamma^{(1)}_{(D_{+\dot a}\bar\phi_i)
D_{+\dot b}(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\;\to\;V\bar\lambda}
\right|_{\epsilon^{-1}}
\\
&=\frac{i\sqrt2g^2}{16\pi^2\epsilon}
\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\mathfrak f_{\mathrm{lin}}^A(p)
\left[
\left(\frac13p_{+\dot a}+q_{+\dot a}\right)
\bar\lambda^B_{\dot b}(q)
-\left(\frac23p_{+\dot b}+q_{+\dot b}\right)
\bar\lambda^B_{\dot a}(q)
\right],
\end{aligned}
\tag{3}
\]

\[
\begin{aligned}
&\left.
\Gamma^{(1)}_{\bar\phi_iD_{+\dot a}D_{+\dot b}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\;\to\;V\bar\lambda}
\right|_{\epsilon^{-1}}
\\
&=\frac{i\sqrt2g^2}{16\pi^2\epsilon}
\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\mathfrak f_{\mathrm{lin}}^A(p)
\left[
\frac23p_{+\dot a}\bar\lambda^B_{\dot b}(q)
+\left(\frac23p_{+\dot b}+q_{+\dot b}\right)
\bar\lambda^B_{\dot a}(q)
\right].
\end{aligned}
\tag{4}
\]

The transpose-colour pole vanishes. These formulas were identified only after summing the complete original tensors. All four choices of \((\dot a,\dot b)\), both external spinor chiralities, all vector entries, and all eight external momentum components are checked. In particular (2) and (4) retain their order-dependent terms; the source derivatives were not commuted.

The original vector variation of each complete pole equals the independently calculated classical-partner bubble pole. The sum of the two bare matter triangles has zero two-gaugino variation, while the connection source and its partner match separately.

## 3. The full mixed-placement partner bubble

The following expression retains the complete nonlocal radial factor and all positive powers of \(\epsilon\) inside the derivative moments. For ordered external fields
\(\bar\lambda^A_{\dot c}(p),\bar\lambda^B_{\dot d}(q)\), the ordinary insertion of (1) is

\[
\begin{aligned}
&\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
\frac{e^{\gamma_E\epsilon}(\mu^2)^\epsilon}{3-2\epsilon}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\\
&\quad\times\Bigl\{
\bigl[(1-\epsilon)\delta_{\dot c\dot b}q_{+\dot a}
-(2-\epsilon)\delta_{\dot c\dot a}q_{+\dot b}\bigr]
\epsilon^{\dot d\dot e}q_{+\dot e}(q^2)^{-\epsilon}
\\
&\hspace{45pt}
-\bigl[(1-\epsilon)\delta_{\dot d\dot b}p_{+\dot a}
-(2-\epsilon)\delta_{\dot d\dot a}p_{+\dot b}\bigr]
\epsilon^{\dot c\dot e}p_{+\dot e}(p^2)^{-\epsilon}
\Bigr\}.
\end{aligned}
\tag{5}
\]

The minus sign between the two terms is the external-fermion interchange. The loop measure is
\(((e^{\gamma_E}\mu^2)/(4\pi))^\epsilon
d^{4-2\epsilon}k/(2\pi)^{4-2\epsilon}\).
No gaugino equation of motion has been imposed. In particular the factors
\(\epsilon^{\dot d\dot e}q_{+\dot e}\) and
\(\epsilon^{\dot c\dot e}p_{+\dot e}\) remain.

The factors \((1-\epsilon)/(3-2\epsilon)\) and
\((2-\epsilon)/(3-2\epsilon)\) cannot be replaced by their values at zero before extracting finite terms. Their derivatives at zero are respectively \(-1/9\) and \(+1/9\). The stored full partner tensors for every placement retain these rational functions and both nonlocal momentum powers. The quantum action principle subtracts the identical full ordinary insertion as \(R^{(1)}Q_0\mathcal O\); the insertion itself is not zero.

## 4. Exact partner bubbles for every finite derivative word

There is an additional all-word result for the connection bubbles themselves. With source antiscalar momentum \(-\ell+xq\) and source matter momentum \(\ell+(1-x)q\), the original spinor identities are

\[
\sum_\mu\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0,
\qquad
\left(\sum_\mu\sigma^\mu_{+\dot a}\gamma_\mu\right)_{+,\alpha}=0.
\tag{6}
\]

Consequently a holomorphic loop derivative cannot pair either with another holomorphic derivative or with the single original fermion numerator. The hatted numerator is a terminal rank-one constant-spinor bilinear and is zero. Every source derivative in this bubble therefore acts on the shifted external momentum.

For \(r\) derivatives on the antiscalar and \(s\) on the matter fermion, before inserting an external connection, the complete one-gaugino matter bubble is

\[
\begin{aligned}
&\frac{\sqrt2g}{16\pi^2}(\rho_B)^i{}_j
e^{\gamma_E\epsilon}(\mu^2)^\epsilon
\Gamma(\epsilon)(q^2)^{-\epsilon}
\frac{\Gamma(r+1-\epsilon)\Gamma(s+2-\epsilon)}
{\Gamma(r+s+3-2\epsilon)}
\\
&\qquad\times
i^{r+s+1}(\gamma^\mu)_{+,\alpha}q_\mu
\prod_{u=1}^{r}q_{+\dot a_u}
\prod_{v=1}^{s}q_{+\dot b_v}.
\end{aligned}
\tag{7}
\]

For a connection at a specified position of the antiscalar word, the derivatives to its left act on \(p+xq\), those to its right on \(xq\), and derivatives on the other source factor act on \((1-x)q\). For a connection in the matter-fermion word, the corresponding factors are \(p+(1-x)q\), \((1-x)q\), and \(xq\). Multiply by the original connection coefficient \(-\sigma^\mu_{+\dot a}\) or \(+\sigma^\mu_{+\dot b}\), or by its partner coefficient \(+2\delta_{\dot c\dot a}\) or \(-2\delta_{\dot c\dot b}\), and sum every displayed connection position.

These products are finite polynomials. After expanding them, each monomial \(x^u(1-x)^v\) is evaluated exactly by

\[
\int_0^1x^{u-\epsilon}(1-x)^{v-\epsilon}\,dx
=\frac{\Gamma(u+1-\epsilon)\Gamma(v+1-\epsilon)}
{\Gamma(u+v+2-2\epsilon)}.
\tag{8}
\]

Equations (7) and (8), together with the explicit connection-position rules, evaluate the entire nonlocal partner for any finite ordered word. The code implements the equivalent rising-factorial ratios after removing the common scalar bubble. This all-word bubble identity does not by itself establish the all-word ordinary triangle Ward identity.

## 5. Finite hatted source residue and the recovered two-gaugino coefficients

The finite hatted residue of the ordinary fermion-gauge triangle equals minus the transpose-colour part of the previously calculated gauge-restoring source, with exactly the same arbitrary-word simplex moment. The scalar triangle, both connection bubbles, and both partner bubbles have zero finite hatted residue. Their ordinary finite nonlocal parts are retained in the Ward identity.

Adding the finite restoring source cancels the transpose contribution before the original vector is varied into a gaugino. In the stated normalization, the completed mixed-placement result is

\[
\begin{aligned}
&s_1\!\left[
(D_{+\dot a}\bar\phi_i)
D_{+\dot b}(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
\right]\Big|_{g^2,\,\bar\lambda\bar\lambda}
\\
&=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\Bigl[
\frac13(\partial_{+\dot a}\partial_{+\dot b}\bar\lambda^A_{\dot c})
\bar\lambda^{B\dot c}
+\frac13\bar\lambda^A_{\dot c}
\partial_{+\dot a}\partial_{+\dot b}\bar\lambda^{B\dot c}
\\
&\hspace{90pt}
+\frac12(\partial_{+\dot a}\bar\lambda^A_{\dot c})
(\partial_{+\dot b}\bar\lambda^{B\dot c})
+\frac12(\partial_{+\dot b}\bar\lambda^A_{\dot c})
(\partial_{+\dot a}\bar\lambda^{B\dot c})
\Bigr].
\end{aligned}
\tag{9}
\]

For both derivatives on the antiscalar, or both on the completed fermion, the result is

\[
\begin{aligned}
&s_1\!\left[
(D_{+\dot a}D_{+\dot b}\bar\phi_i)
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
\right]\Big|_{g^2,\,\bar\lambda\bar\lambda}
\\
&=s_1\!\left[
\bar\phi_iD_{+\dot a}D_{+\dot b}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
\right]\Big|_{g^2,\,\bar\lambda\bar\lambda}
\\
&=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\Bigl[
\frac23(\partial_{+\dot a}\partial_{+\dot b}\bar\lambda^A_{\dot c})
\bar\lambda^{B\dot c}
+\frac23\bar\lambda^A_{\dot c}
\partial_{+\dot a}\partial_{+\dot b}\bar\lambda^{B\dot c}
\\
&\hspace{90pt}
+\frac12(\partial_{+\dot a}\bar\lambda^A_{\dot c})
(\partial_{+\dot b}\bar\lambda^{B\dot c})
+\frac12(\partial_{+\dot b}\bar\lambda^A_{\dot c})
(\partial_{+\dot a}\bar\lambda^{B\dot c})
\Bigr].
\end{aligned}
\tag{10}
\]

The expressions retain the original dotted spinor contraction. The partial derivatives in these two-field coefficients are the corresponding terms of the full covariant derivatives; adding connection fields would change the specified field and coupling degree. Equations (9) and (10) obey the translations of the completed one-derivative and undifferentiated source identities. Their symmetric dotted-index dependence is a calculated result after source/partner subtraction, not a commutation imposed on (2)--(4).

The antifield exclusions used for one derivative persist at this coupling: extra derivatives do not supply the unmatched vector legs of the original gaugino-antifield vertex, and matter-antifield terms still leave a matter field. The possible rigid-supersymmetry-ghost/vector-antifield source is also excluded: the original vector-antifield variation vertex has only one dynamical gaugino endpoint and therefore gives a bridge to the matter/Yukawa cycle. A hatted-vector counterterm is sewn to the original vector variation before its terminal constant-spinor evaluation; the latter supplies a separately zero rank-one bilinear. Possible barred-vector counterterms with hatted derivatives retain terminal rank-one or rank-two bilinears at this derivative degree, both zero under the original transpose condition. These are tensor statements, not external momentum deletions. The finite bulk antibracket remains a derivation on the original matter factors and cannot produce the specified matter-free two-gaugino output.

## 6. Exact checks and scope

The implementation uses loop-generator degree two. This includes the ordinary numerator branches with two barred loop momenta and the shifted-denominator terms of angular rank two; it does not inherit an unverified degree-one truncation from the anomaly triangles.

There are 197 exact checks covering all 17 derivative placements through total degree two: the complete ordinary pole identity, the separate connection/partner identity, the independent beta-moment bubbles, the covariant pole formulas (2)--(4), the finite hatted residues, and the translation identities. The full external tensors and the complete nonlocal partners are in [chiral_derivative_higher.json](chiral_derivative_higher.json).

```bash
python stage29/chiral_derivative_higher.py --check
```

The independent-word ordinary triangle Ward identity beyond degree two is completed in [chiral_derivative_higher_density.md](chiral_derivative_higher_density.md): the separate nonzero fermion and scalar generating densities cancel pointwise before any derivative or parameter integration. Together with the exact connection/partner beta moments above and the finite hatted source restoration, that proof gives the arbitrary-word coefficient in the same normalization. Physical Noether-current identification remains separate from the stated source normalization.
