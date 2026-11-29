# Action-breaking counterterm insertions in the leading field-strength-cubic channel

For the original field part of
\(\mathfrak f\mathfrak f\mathfrak f\), the one-loop insertion of
the field part of \((S_d,S_{\rm ct}^{(1)})\), with original physical
\(\Lambda,V\) outputs at coupling degree three, is **zero** in the
local renormalizable BMHV covariance class described below.

The quadratic and cubic tensor bases are evaluated completely.
Their zeros hold before a Laurent limit, without a colour trace,
equation of motion or cancellation between the two identical
internal field-strength factors. Arbitrary pole and finite
coefficients multiplying those tensors therefore give the same
zero.

This statement includes field terms produced by an
antifield-dependent action counterterm through its BV bracket.
Separate antifield-dependent composite-source brackets and
coincident-source contact terms remain separate operations.

## 1. Counterterm class and complete field-species census

Assume the original constant supersymmetry ghost, translation
invariance, and \(\operatorname{Spin}(4)\times O(d-4)\) covariance.
The counterterms are local BMHV Clifford polynomials of the
renormalizable pure-SYM theory, with the perturbative coupling
degrees of the original action. Closed hatted contractions may
give arbitrary meromorphic scalar coefficients in \(\epsilon\).

At one-loop counterterm order, the possible further one-loop
graphs at total coupling degree three are:

| action-breaking field vertex | other ordinary vertex | one-particle-irreducible attachments |
|---|---|---:|
| \(V\Lambda\), coefficient of degree two in \(g\) | \(\Lambda V\Lambda\) | 12 |
| \(VV\Lambda\), coefficient of degree three in \(g\) | none | 6 |
| \(V\Lambda\) | \(VVV\) or ghost vertex | 0 |
| \(D\Lambda\) or \(DV\Lambda\) | allowed ordinary vertices | 0 |
| \(\Lambda\Lambda\Lambda\) | none | 0 |
| \(\bar c c\Lambda\) | none | 0 |
| \(V\Lambda\) with one nonlinear source curvature | none | 0 |

The program enumerates labelled field slots, all compatible
pairings, connectedness, and connectedness after deletion of
each internal edge. The nonlinear-source candidates leave a
bridge or disconnected tadpole. No auxiliary \(D\) field has a
partner in the source or ordinary interaction.

In the quadratic case, the external vector is the spectator
linear source and the external gaugino belongs to the ordinary
gaugino–gluon vertex. In the cubic case, the external vector is
again the spectator source and the external gaugino belongs to
the counterterm vertex.

## 2. Original source identities

The original source vector, denoted \(H_\mu(k)\) solely to display
the tensor identities compactly, is

\[
H_\mu(k)=
\frac{\delta\mathfrak f_{\rm lin}(k)}{\delta V^\mu(k)}
=-\frac12
\left(\sigma^\rho_{+\dot+}\sigma^\mu_{+\dot-}
      -\sigma^\rho_{+\dot-}\sigma^\mu_{+\dot+}\right)\bar k_\rho.
\tag{1}
\]

It has no hatted vector component. Its exact coefficient matrix
is antisymmetric and has square zero. Consequently

\[
k^\mu H_\mu(k)=0,\qquad
H(k)\cdot H(q)=0,\qquad
H(H(k))=0.
\tag{2}
\]

All physical momentum components in these identities are
independent; no null-momentum condition is imposed.

The original supersymmetry row is \(\Xi^T C\). In the repository
conventions it has positive \(\gamma_5\) eigenvalue. The crucial
complete spinor identity is

\[
\boxed{
\Xi^T C\,\slashed H(k)\bar{\slashed k}
                  \slashed H(p-k)=0.
}
\tag{3}
\]

Equation (3) is checked in all four original output entries with
independent \(\bar k,\bar p\). Its row is the supersymmetry row,
not the \(E_{\mathfrak f}\) equation-of-motion row.

## 3. Complete quadratic \(V\Lambda\) basis

After factoring the constant supersymmetry ghost, this vertex has
one physical vector index and momentum degree two. Its independent
Clifford structures can be chosen as

\[
\begin{aligned}
&\gamma_\mu\bar k^2,\qquad
 \gamma_\mu\hat k^2,\qquad
 \bar k_\mu\bar{\slashed k},\qquad
 \bar k_\mu\hat{\slashed k},\qquad
 \gamma_\mu\bar{\slashed k}\hat{\slashed k}.
\end{aligned}
\tag{4}
\]

An auxiliary-mass metric term \(\gamma_\mu m_{\rm aux}^2\) is
covered by the same calculation. A rank-three Clifford word
reduces to the last term in (4) and the displayed vector terms.
Two identical hatted momenta cannot supply an antisymmetric
rank-two tensor. A \(\gamma_5\) partner acts by the fixed chirality
of \(\Xi^TC\). Thus these choices include the physical parity
partners and the complete open hatted dependence at this degree.

Contract the vector index in (4) with the first original source
\(H^\mu(k)\), and sew the gaugino through the complete propagator
numerator
\(\bar{\slashed k}+\hat{\slashed k}\) and the remaining original
vertex \(\slashed H(p-k)\).

The third and fourth terms vanish by \(k\cdot H(k)=0\).
For the first two terms and the auxiliary-mass term, the barred
propagator contribution is a scalar multiple of (3). The hatted
propagator contribution retains one open hatted momentum and
Clifford letter:

\[
\Xi^TC\,\slashed H(k)\gamma_5
                 \slashed H(p-k)\,\Gamma(\hat k).
\tag{5}
\]

The physical coefficient in (5) is nonzero and is stored.
The scalar denominator and any displayed scalar weight are even
under \(\hat k\mapsto-\hat k\). The integrated expression is zero
by this full change of integration variables.

For the last term in (4), the hatted propagator gives
\[
-\hat k^2\,
\Xi^TC\,\slashed H(k)\bar{\slashed k}
                  \slashed H(p-k)=0.
\tag{6}
\]
The barred propagator gives \(\bar k^2\) times (5), so its integral
also vanishes. No hatted term has been deleted at the open-vertex
stage.

## 4. Complete cubic \(VV\Lambda\) basis

Let the two internal source momenta be \(k,q\), with \(k+q=p\).
The cubic local vertex has two physical vector indices and
momentum degree one. The complete barred basis is

\[
\begin{gathered}
\gamma_\mu k_\nu,\quad
\gamma_\mu q_\nu,\quad
\gamma_\nu k_\mu,\quad
\gamma_\nu q_\mu,\quad
\delta_{\mu\nu}\bar{\slashed k},\quad
\delta_{\mu\nu}\bar{\slashed q},\\
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}\bar k^\rho,\qquad
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}\bar q^\rho .
\end{gathered}
\tag{7}
\]

The antisymmetrization in (7) includes its factor \(1/3!\).
Four-dimensional dual tensors are its \(\gamma_5\) partners.
The hatted derivative basis consists of

\[
\delta_{\mu\nu}\hat{\slashed k},\qquad
\gamma_{[\mu}\gamma_\nu\gamma_{\hat\rho]}\hat k^{\hat\rho},
\tag{8}
\]

and the corresponding \(q\) terms. Since the final external
momentum is physical, \(\hat q=-\hat k\); these terms are odd
under full hatted loop-momentum inversion. Their nonzero open
matrices are retained before that integration.

### The eight barred tensors vanish separately

Feynman parametrization gives barred means
\(\langle\bar k\rangle=t p\),
\(\langle\bar q\rangle=(1-t)p\).
Write the covariance per barred coordinate as an arbitrary
scalar. The certificate evaluates every mean and covariance
term for arbitrary \(p,t\) and this scalar.

The second and third tensors in (7) vanish pointwise by (2).
The fifth and sixth vanish pointwise because
\(H(k)\cdot H(q)=0\).
For the first tensor,

\[
\gamma_\mu k_\nu H^\mu(k)H^\nu(q)
=\slashed H(k)\,[k\cdot H(p)].
\tag{9}
\]

Its product of means is zero by \(p\cdot H(p)=0\); its covariance
is zero by \(H(H(p))=0\). The fourth tensor has the identical
two zero mechanisms.

With the original negative Clifford sign, the rank-three
contraction is exactly

\[
\begin{aligned}
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}
H^\mu(k)H^\nu(q)k^\rho
={}&
\slashed H(k)\slashed H(q)\bar{\slashed k}\\
&+[k\cdot H(q)]\,\slashed H(k).
\end{aligned}
\tag{10}
\]

The full Gaussian expectation of (10) is zero, as is its \(q\)
version. Every entry of the complete \(4\times4\) matrices is
checked before multiplication by \(\Xi^T C\).

Thus every basis element in (7), and every term in (8), has zero
regulated integral separately. Colour contractions, permutations
of the identical source factors, and field equations are not
needed.

## 5. Gauge-kinetic variation: explicit sign check

For the conventional three-vector Lorentz polynomial with leg
momenta \(k,q,-p\), \(p=k+q\), contraction with the two original
source vectors gives the exact identity

\[
\begin{aligned}
H^\mu(k)H^\nu(q)
\bigl[
&\delta_{\mu\nu}(\bar{\slashed k}-\bar{\slashed q})
 +\gamma_\nu(q+p)_\mu
 +\gamma_\mu(-p-k)_\nu
\bigr]\\
&=-2[k\cdot H(p)]\,\slashed H(p).
\end{aligned}
\tag{11}
\]

The right side has zero Gaussian expectation, since
\(\langle k\rangle=t p\) and \(p\cdot H(p)=0\).
Equation (11) fixes the sign and factor for the displayed Lorentz
polynomial. Any original vertex phase or colour coefficient
multiplies this exact zero.

## 6. Antifields and the precise conclusion

The field part of
\((S_d,S_{\rm ct}^{(1)})\) can arise from an action counterterm
containing antifields. After performing that BV bracket, any
resulting ordinary-ghost-free quadratic \(V\Lambda\) or cubic
\(VV\Lambda\) field tensor obeying the stated locality,
dimension and covariance conditions lies in (4), (7), (8).
It is therefore covered by the calculation.

An uncontracted antifield has no ordinary Wick propagator.
Contributions involving the antifield completion of the
composite source, or contacts defined by its BV bracket, require
their own source calculation. The theorem does not set those
terms to zero.

Within the stated field-part double-insertion sector,
\[
\boxed{
\left[
\left.(S_d,S_{\rm ct}^{(1)})\right|_{\Phi^\ddagger=0}
\ \otimes\
\mathfrak f_{\rm field}\mathfrak f_{\rm field}\mathfrak f_{\rm field}
\right]_{\text{one further loop},\,g^3}^{\Lambda,V}
=0 .
}
\tag{12}
\]

The vanishing is an identity of the regulated tensors, so
arbitrary singular, finite and evanescent scalar coefficients of
these local bulk tensors preserve it. This removes this
action-breaking counterterm sector without assigning values to
the remaining full-source or contact terms.

```bash
python stage28/two_loop_delta_counterterms.py
```

The certificate contains 256 exact checks, the complete
field-species attachment census, the retained odd hatted rows
and matrices, and every zero original spinor output.
