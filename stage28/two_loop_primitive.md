# An original two-loop source graph with a nonzero exact coefficient

This packet evaluates one specified original
\(E_{\mathfrak f}\mathfrak f\mathfrak f\) theta graph, retaining every
external vector and Majorana index and the uncontracted colour tensor.
Its Gaussian numerator reduces analytically to two original spinor
tensors. **One projective coefficient is exactly \(1/96\).**
The other has a proper source subdivergence.

The completed coefficient belongs to one labelled bare contraction.
The complete source forests, the remaining contractions, and the
physical \(Q_2\) have not been evaluated here.

## 1. Original fields, colour, signs and momentum routing

Take the ordered source
\(E_{\mathfrak f}^{A}\mathfrak f_{\rm lin}^{B}
\mathfrak f_{\rm lin}^{C}\).
The three ordinary vertices, in their original slot order, are

\[
\begin{aligned}
&\frac g2 F_{ADX}\,
 \Lambda^A C_d\gamma^\nu V_\nu^D\Lambda^X,\\
&\frac g2 F_{XBY}\,
 \Lambda^X C_d\gamma^\rho V_\rho^B\Lambda^Y,\\
&\frac g2 F_{YCE}\,
 \Lambda^Y C_d\gamma^\sigma V_\sigma^C\Lambda^E.
\end{aligned}
\tag{1}
\]

The original linear source coefficient, with no colour factor
suppressed, is

\[
\frac{\delta\mathfrak f_{\rm lin}^{B}(w)}
     {\delta V_\mu^{B}(w)}
=-\frac12
 \left(\sigma^\eta_{+\dot+}\sigma^\mu_{+\dot-}
       -\sigma^\eta_{+\dot-}\sigma^\mu_{+\dot+}\right)w_\eta.
\tag{2}
\]

The program calls the vector in (2) `H(w)`; this is the literal
source coefficient, not a change of field variables.

The external gaugino has momentum \(p\), the external vector has
momentum \(v\), and the five propagator momenta are

| original line | momentum |
|---|---|
| source fermion to first vertex | \(k\) |
| first vertex to second vertex | \(k-v\) |
| second vertex to third vertex | \(k+q-v\) |
| first source vector to second vertex | \(q\) |
| second source vector to third vertex | \(p+v-k-q\) |

The source slots are \((\Lambda,V,V)\), and every ordinary vertex
has slots \((\Lambda,V,\Lambda)\). Pairing the three fermion lines
in this order has Grassmann sign \(+1\). The literal action
expansion contributes

\[
\frac1{3!}\left(\frac g2\right)^3 i(-i)^3
=-\frac{g^3}{48}.
\tag{3}
\]

The factor \(i\) comes from the original
\(E_{\mathfrak f}=C_d\hat{\slashed\partial}\Lambda\) source,
whose coefficient is independently recovered exactly from its
four-dimensional supersymmetry variation. Each fermion propagator
contributes \(-i\). The \(3!\) images of this labelled contraction
have not been multiplied into (3).

The complete bare graph is therefore

\[
\begin{aligned}
&-\frac{g^3}{48}\sum_{X,Y}F_{ADX}F_{XBY}F_{YCE}
\int_k\int_q
\frac{
 \left[
 C_d\hat{\slashed k}\slashed k\gamma_\nu
 (\slashed k-\slashed v)\gamma^\rho
 (\slashed k+\slashed q-\slashed v)\gamma^\sigma
 \right]_{\lambda_-,a}}
 {k^2(k-v)^2(k+q-v)^2q^2(p+v-k-q)^2}\\
&\hspace{10mm}\times
\frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V^\rho(q)}
\frac{\delta\mathfrak f_{\rm lin}(p+v-k-q)}
     {\delta V^\sigma(p+v-k-q)}.
\end{aligned}
\tag{4}
\]

All four values of the external vector index \(\nu\) and all four
original Majorana entries \(a\) remain in (4). No trace or planar
colour restriction is imposed.

## 2. Exact Gaussian reduction

Assign Schwinger parameters \(\alpha_0,\ldots,\alpha_4\) to the
five denominators in the displayed order. Their quadratic matrix is

\[
\begin{pmatrix}
\alpha_0+\alpha_1+\alpha_2+\alpha_4&\alpha_2+\alpha_4\\
\alpha_2+\alpha_4&\alpha_2+\alpha_3+\alpha_4
\end{pmatrix}.
\tag{5}
\]

Its determinant, denoted \(U\) in the integral formulas, is

\[
U=(\alpha_0+\alpha_1)(\alpha_2+\alpha_4)
 +(\alpha_0+\alpha_1)\alpha_3
 +(\alpha_2+\alpha_4)\alpha_3.
\tag{6}
\]

The covariances per coordinate are one half of the inverse of (5).
In particular,

\[
\left\langle\hat k_m\hat k_n\right\rangle_\alpha
=\delta_{mn}\frac{\alpha_2+\alpha_3+\alpha_4}{2U}.
\tag{7}
\]

The means required below are

\[
\begin{aligned}
\langle q\rangle_\alpha
&=\frac{\alpha_4(\alpha_0+\alpha_1)}U p
 +\frac{\alpha_0(\alpha_2+\alpha_4)}U v,\\
\langle k+q-v\rangle_\alpha
&=\frac{\alpha_4(\alpha_0+\alpha_1+\alpha_3)}U p
 -\frac{\alpha_0\alpha_3}U v,\\
\langle p+v-k-q\rangle_\alpha
&=p-\langle k+q-v\rangle_\alpha .
\end{aligned}
\tag{8}
\]

The exponential after the two Gaussian integrations is the
Schwinger exponential of

\[
\frac{
\alpha_4\bigl[(\alpha_0+\alpha_1)\alpha_2
             +\alpha_3(\alpha_0+\alpha_1+\alpha_2)\bigr]p^2
+2\alpha_0\alpha_3\alpha_4\,p\cdot v
+\alpha_0\bigl[\alpha_1(\alpha_2+\alpha_3+\alpha_4)
              +\alpha_3(\alpha_2+\alpha_4)\bigr]v^2
}{U}.
\tag{9}
\]

### Complete hatted branches

The source supplies one hatted momentum. An even hatted Gaussian
moment requires either one hatted fermion propagator or all three.
For a single hatted propagator, the full hatted contraction is
\(-(d-4)\) times its covariance with the source momentum. For all
three propagators it is

\[
(d-4)(d-2)
\frac{\alpha_2+\alpha_3+\alpha_4}{2U}
\frac{\alpha_3}{2U}.
\tag{10}
\]

The word multiplying (10) vanishes by an exact original-spinor
identity. This is proved symbolically for independent \(p\) and \(v\);
it is not inferred from numerical momentum configurations.
The same identity kills the branch in which only the last fermion
propagator is hatted.

For the two remaining branches, the first two barred fermion
momenta differ by \(v\), so

\[
\gamma_\nu(\bar{\slashed k}-\slashed v)
+\bar{\slashed k}\gamma_\nu
=-2\bar k_\nu-\gamma_\nu\slashed v.
\tag{11}
\]

The \(\bar k_\nu\) term vanishes because
\((C\gamma^\rho)_{\lambda_-,a}
\delta\mathfrak f_{\rm lin}(q)/\delta V^\rho(q)=0\).
All Gaussian pairings inside the remaining three random barred
momenta vanish as complete matrices. The certificate checks every
entry of the three required contracted Clifford identities.
Consequently every term of external degree zero or two vanishes,
and only the degree-four product of means survives.

The result is an exact sum of the following two original tensors:

\[
\begin{aligned}
&\left[C\gamma_\nu\slashed v\gamma^\rho
                 \slashed v\gamma^\sigma\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\rho(p)}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\sigma(p)},\\[3pt]
&\left[C\gamma_\nu\slashed v\gamma^\rho
                 \slashed v\gamma^\sigma\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\rho(p)}
\frac{\delta\mathfrak f_{\rm lin}(v)}{\delta V^\sigma(v)}.
\end{aligned}
\tag{12}
\]

The code also stores all sixteen entries of each tensor as exact
polynomials in independent physical momentum components.

## 3. One complete projective integral

The full integration measure is

\[
\int_k\int_q=
\left(\frac{e^{\gamma_{\mathrm E}}\mu^2}{4\pi}\right)^{2\epsilon}
\int\frac{d^{\,4-2\epsilon}k\,d^{\,4-2\epsilon}q}
         {(2\pi)^{8-4\epsilon}}.
\]

Integrating the common Schwinger scale gives
\(\Gamma(2\epsilon)\). The complete hatted numerator supplies
\(-(d-4)=2\epsilon\) in the two-tensor form (12).
For a convergent projective coefficient their product has limit one.

At \(\epsilon=0\), the two projective densities multiplying (12) are

\[
\begin{aligned}
&\frac{\alpha_0\alpha_4(\alpha_2+\alpha_3+\alpha_4)
       [U-\alpha_4(\alpha_0+\alpha_1+\alpha_3)]}{2U^5},\\[3pt]
&\frac{\alpha_0^2\alpha_4\alpha_3
             (\alpha_2+\alpha_3+\alpha_4)}{2U^5}.
\end{aligned}
\tag{13}
\]

Group the parameters as \(A=\alpha_0+\alpha_1\),
\(B=\alpha_2+\alpha_4\), \(C=\alpha_3\), and integrate the two
relative parameters \(\alpha_0/A\) and \(\alpha_4/B\) from zero to
one. The Jacobian is \(AB\). Homogeneity permits the projective
condition \(A+B=1\), with \(0<A<1\) and \(0<C<\infty\).

The remaining \(C\) integrals use the exact beta identity

\[
\int_0^\infty
\frac{C^j\,dC}{[A(1-A)+C]^5}
=[A(1-A)]^{j-4}
  \frac{\Gamma(j+1)\Gamma(4-j)}{\Gamma(5)},
\qquad j=0,1,2.
\tag{14}
\]

After these integrations, the two coefficients are

\[
\int_0^1
\left(\frac1{72A}+\frac1{72}+\frac A{144}\right)dA,
\qquad
\int_0^1\frac{1+A}{144}\,dA=\boxed{\frac1{96}}.
\tag{15}
\]

The second integral is convergent at every remaining boundary.
Its contribution to the original labelled bare graph is exactly

\[
\boxed{
-\frac{g^3\sum_{X,Y}F_{ADX}F_{XBY}F_{YCE}}
       {4608(16\pi^2)^2}
\left[C\gamma_\nu\slashed v\gamma^\rho
                 \slashed v\gamma^\sigma\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\rho(p)}
\frac{\delta\mathfrak f_{\rm lin}(v)}{\delta V^\sigma(v)}
}.
\tag{16}
\]

This is a nonzero exact original tensor, not a scalar model
identified with a gauge-theory amplitude.

## 4. The proper source forest remains necessary

The first integral in (15) diverges. For a temporary lower
integration cutoff \(\delta>0\), its exact value is

\[
-\frac{\log\delta}{72}
+\frac5{288}-\frac\delta{72}-\frac{\delta^2}{288}.
\tag{17}
\]

The constant \(5/288\) in (17) is **not** a dimensional
minimal-subtraction finite part. The full regulated expression
retains (9), the dimensional power of \(U\), and the source
subtractions before a finite value can be assigned.

The proper one-loop source channels of this selected graph are

| source subgraph output | required Taylor degree |
|---|---:|
| \(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda VV\) | 3 |
| \(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda\Lambda\Lambda\) | 2 |
| \(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda VVV\) | 2 |

The last channel has a massless tadpole as its contracted graph
in the original massless prescription. An auxiliary mass
rearrangement must retain its corresponding mass counterterms.
All proper source counterterms must retain the complete open
hatted momenta and Clifford words. The repaired Taylor kernel in
[forest_taylor.md](forest_taylor.md) supplies the denominator
tensors needed for that operation.

Equation (16) does not include these forests, finite source
normalization, finite supersymmetry-restoring terms, the other
source placements, or the remaining ordinary vertex families.
A forest term can contribute to either original tensor in (12).
Thus no physical \(Q_2\) coefficient is assigned by this packet.

## 5. Exact certificate

```bash
python stage28/two_loop_primitive.py
```

The certificate passes 452 exact checks. The symbolic matrix
identities establish the arbitrary-momentum reduction; the
independent Gaussian implementation is additionally checked at
two non-null rational momentum configurations, with all sixteen
original outputs, exact external scaling, and exact Schwinger
scaling. The beta integrations and \(1/96\) coefficient are
proved algebraically.
