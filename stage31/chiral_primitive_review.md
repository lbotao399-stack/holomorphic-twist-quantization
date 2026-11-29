# Independent review of the primitive two-loop chiral integrals

This review independently recalculates all three ordinary primitive
integrals and the matching classical-partner integral in
[the original-source packet](chiral_primitive_sources.py). It imports
none of that packet's calculation modules. The published JSON is used
only for exact comparison after the independent calculation.

The scope is the stated massless, zero-gauge-coupling source with scalar
output momentum zero and full continued fermion momentum \(p\),
\(p^2>0\). The ordinary four-Yukawa denominator is

\[
k^2(k+p)^2r^2(r+p)^2[(k-r)^2]^2.
\]

The auxiliary primitive has the same five factors with the last one
unsquared. The auxiliary propagator is retained in the original graph
normalization. The complete original Wick census and its overall signs
are supplied by the author calculation; this review independently checks
the integrals, full tensor reduction, Gamma functions and the source/
partner tensor distinction.

## 1. Independent full tensor average

Write the original four vectors as \(k,k-r,k-r,-r-p\), and subtract
their components along \(p\) only in the algebraic derivation of their
rotational moments. This is an exact tensor decomposition; both final
spinor indices and all hatted momentum dependence remain. The transverse
dimension is \(3-2\epsilon\).

There are three rank-four metric pairings. Contracting each pairing with
each of the three pairs of metrics gives a matrix with diagonal
\((3-2\epsilon)^2\) and off-diagonal \(3-2\epsilon\). The review
solves this three-by-three trace system, combines all six second-moment
terms and the mean term, and only then contracts the original barred and
hatted tensors. It reproduces all 71 rational monomial coefficients of
each four-Yukawa numerator.

For the auxiliary primitive, the independent rank-two average reproduces
all ten numerator monomials. The mixed open numerator has exactly one
allowed mixed tensor, \(\hat p_M\bar p_N\), because the barred and
hatted metrics have no mixed component. Solving for that coefficient
retains the entire tensor. It does not identify the two final Majorana
outputs or set their hatted momentum to zero.

## 2. Independent boundary integration and the five-propagator master

Every scalar monomial except the single all-positive five-propagator
master has a missing outer propagator or a missing central propagator.
For a missing central propagator the two exact bubbles factorize.
For a missing outer propagator the review combines the remaining two
denominators of that loop, shifts its Gaussian variable, and integrates
the polynomial numerator by the Gaussian heat operator.

For example, after shifting \(k+p\), the squared mean in the missing
\(k^2\) channel is exactly

\[
(1-x)r^2+x p^2-x(1-x)(r+p)^2.
\]

The executable expands this polynomial, integrates each power of \(x\)
with a beta integral, and evaluates the remaining bubble. This is a
separate polynomial-Gaussian calculation; it does not use the author's
recursive triangle routine. Every all-epsilon normalized Gamma quotient
in each ordinary primitive agrees exactly with the published result.

The remaining five-propagator master follows from a single integrated
total-derivative identity. With the common measure and momentum scale
removed, it is exactly

\[
\frac{1}{\epsilon^3(2\epsilon-1)}
\left[
 \frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
      {\Gamma(1-3\epsilon)}
 -\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
       {\Gamma(1-2\epsilon)^2}
\right].
\tag{1}
\]

The two normalized Gamma products have equal quadratic logarithmic
coefficient \(-\zeta(2)\). Their cubic logarithmic coefficients are
\(-32\zeta(3)/3\) and \(-14\zeta(3)/3\), respectively.
Consequently their difference has coefficient \(-6\zeta(3)\) at
epsilon degree three, while the denominator begins with
\(-\epsilon^3\). The finite master is therefore exactly

\[
6\zeta(3).
\tag{2}
\]

The review separately multiplies the normalized Gamma series as short
coefficient arrays. It retains every pole before the final sum and
confirms cancellation of all ordinary primitive poles. Rational
arithmetic is enforced; floating-point atoms are rejected.

## 3. Independent derivation of the local coefficient \(1/6\)

An independent direct Schwinger calculation verifies the local scalar
coefficient without using either the angular scalar reduction or (1).
Set the external hatted momentum to zero only for this separately stated
local coefficient; the complete continued kernels are calculated in
Section 4.

Let \(A\) and \(B\) be the sums of the two parameters on the \(k\)
and \(r\) propagator pairs, and \(C\) the central parameter. The
Gaussian determinant is \(AB+AC+BC\). Its exact covariances are

\[
\langle k_M k_N\rangle_{\mathrm{cov}}
=\frac{B+C}{2(AB+AC+BC)}g_{MN},
\qquad
\langle k_Mr_N\rangle_{\mathrm{cov}}
=\frac{C}{2(AB+AC+BC)}g_{MN},
\]
\[
\langle r_Mr_N\rangle_{\mathrm{cov}}
=\frac{A+C}{2(AB+AC+BC)}g_{MN}.
\]

The scalar part of the original Clifford numerator is
\(-[\bar k\cdot(\bar k-\bar r)]
[(\hat k-\hat r)\cdot(-\hat r)]\).
The barred and hatted Gaussian factors are independent. With their
dimensions \(4\) and \(-2\epsilon\), its ultraviolet covariance
term is precisely

\[
\frac{2\epsilon AB}{(AB+AC+BC)^2}.
\]

The central squared propagator supplies the weight \(C\), and splitting
the two parameter pairs supplies the Jacobian \(AB\). The radial
integral gives \(\Gamma(2\epsilon)\). Since
\(2\epsilon\Gamma(2\epsilon)=\Gamma(1+2\epsilon)\), its finite
residue is one. Fixing \(C=1\) leaves the absolutely convergent period

\[
\begin{aligned}
&\int_0^\infty dA\int_0^\infty dB\,
\frac{A^2B^2}{(AB+A+B)^4}\\
&\quad=\frac13\int_0^\infty\frac{A}{(A+1)^3}\,dA
=\boxed{\frac16}.
\end{aligned}
\tag{3}
\]

The covariance term for the auxiliary primitive instead gives the exact
period

\[
\frac12\int_0^\infty dA\int_0^\infty dB\,
\frac{AB}{(AB+A+B)^3}
=\frac14\int_0^\infty\frac{dA}{(A+1)^2}
=\boxed{\frac14}.
\tag{4}
\]

No auxiliary infrared mass is introduced. Terms with external barred
means are ultraviolet convergent in this local calculation and are
multiplied by the vanishing hatted dimensional factor. The full hatted
external-momentum contributions are calculated separately below.

## 4. All finite hatted-momentum coefficients agree

The independent complete integration yields the same three finite
coefficients as the original calculation:

\[
\begin{aligned}
\text{four-Yukawa scalar:}\qquad
&\frac16
 +\frac{\zeta(3)-2}{5}\frac{\hat p^2}{p^2}
 +\frac{11-8\zeta(3)}{20}\frac{(\hat p^2)^2}{(p^2)^2},\\
\text{four-Yukawa open:}\qquad
&\frac{4\zeta(3)-3}{40}
 +\frac{11-8\zeta(3)}{20}\frac{\hat p^2}{p^2},\\
\text{auxiliary scalar:}\qquad
&\frac14+\left(\frac16-2\zeta(3)\right)\frac{\hat p^2}{p^2}.
\end{aligned}
\tag{5}
\]

The first and third coefficients multiply their own original source
rows and distinct flavour tensors. The second multiplies its original
open row with \(\hat{\slashed p}\bar{\slashed p}/p^2\).
Every coefficient carries \((16\pi^2)^{-2}\) and its original Yukawa
product. The three source tensors are not added as if they were equal.

## 5. Actual partner and its different open tensor

The partner denominator is
\(k^4\ell^2(\ell+p)^2(k-\ell)^2\).
Its exact first vector bubble is followed by the complete hatted
rank-two moment of the outer bubble. In the common normalized measure,
the resulting scalar coefficient is

\[
\boxed{
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)}
\frac{(1-\epsilon)-2(1-2\epsilon)\hat p^2/p^2}
 {2(1+\epsilon)(1-2\epsilon)(1-3\epsilon)(2-3\epsilon)}
}.
\tag{6}
\]

Its finite value is \(1/4-\hat p^2/(2p^2)\).
The two-fermion **vertex** tensor is
\(i\sqrt2\,C_d(1+\gamma_5)/2\). Its Majorana **density** has
one-half the vertex coefficient. Independent antisymmetric Grassmann
differentiation verifies that factor.

The ordinary source's supersymmetry variation instead retains the
source-row/rigid-ghost-row tensor. Its hatted factor has rank one, while
the partner's hatted charge matrix is nondegenerate. This review checks
the rank distinction for open hatted spaces of dimensions two and four,
and independently differentiates the antisymmetric Grassmann density.
The original Clifford words and literal Wick contractions are checked
in `chiral_primitive_sources.py`; those replays are not duplicated in
this independent integral review. Contracting onto the fixed source
state would obscure the tensor distinction and is not used to identify
the two contributions.

Thus the partner coefficient cannot be subtracted from the ordinary
coefficient as two scalar numbers multiplying one assumed tensor.
The complete source and partner terms must keep their actual spinor
indices. This review does not promote either integral to the complete
physical \(Q_2\) or \(Q_3\).

```bash
python stage31/chiral_primitive_review.py --check
```

The review certifies the stated integral and tensor calculations. It does
not independently enumerate the original Wick graphs or close the
remaining source, symmetry-restoring or physical-current requirements.
