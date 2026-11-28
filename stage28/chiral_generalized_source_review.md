# Independent generalized-source pole and normalization review

For the original source
\[
\bar h_i(\bar\phi)
 \bigl(\psi_+^i+i\sqrt2\,\bar F^{\ddagger i}\bigr),
\]
the ordinary one-loop source bubble already has a generally nonzero
coefficient at coupling order \(g\). This contribution vanishes for
\(\bar h_i=\bar\phi_i\) in a semisimple representation, but that
special trace argument does not apply to a nonlinear polynomial.

[chiral_generalized_source_review.py](chiral_generalized_source_review.py)
evaluates the bubble from the original matter and Yukawa vertices.
Its [certificate](chiral_generalized_source_review.json) passes
296 exact checks. The source field component \(a=+\), the
independent \(a=-\) control, every original external spinor entry
and every external momentum coefficient are retained. The
antifield completion displayed above belongs to the \(a=+\)
source.

## 1. The original ordinary source bubble

Exactly one source matter fermion and one source antiscalar are
contracted into the original antichiral Yukawa. The other
antiscalars remain spectators. Differentiating the original
polynomial therefore gives the coefficient
\[
\frac{\partial\bar h_i}{\partial\bar\phi_j}
  (\rho_A)^i{}_j.
\]
The two matter indices stay open in the calculation.
The transposed generator has identically zero coefficient.
No trace identity is used to select either result.

In the existing original four-component packaging, let
\((\gamma^\mu)_{a,\bar\lambda_{\dot b}}\) denote the actual
matrix entry between source component \(a\) and the original
antichiral gaugino output entry. The complete ultraviolet pole is
\[
\left.
\Gamma^{(1)}_{\bar h_i\psi_a^i\;\to\;
              \bar\lambda^A_{\dot b}}
\right|_{\varepsilon^{-1}}
=
\frac{i\sqrt2\,g}{32\pi^2\varepsilon}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
(\rho_A)^i{}_j
(\gamma^\mu)_{a,\bar\lambda_{\dot b}}p_\mu.
\tag{1}
\]
The two chiral gaugino output entries are zero. The minimal
subtraction counterterm has the opposite sign.

The exact bubble calculation also controls the evanescent tail.
The original one-loop engine uses the angular common denominator
\((n+4)(n+6)\), where \(n=-2\varepsilon\) is its existing
hatted dimension variable. Every nonzero numerator entry equals
its coefficient in (1), with the common
\(\sqrt2g/(16\pi^2\varepsilon)\) removed, multiplied by
\((n+4)(n+6)\). The cancellation is exact:
\[
\frac{(n+4)(n+6)}{(n+4)(n+6)}=1.
\]
Consequently this bubble has **no finite contribution generated
by an internal hatted-dimension factor multiplying its pole**.
The ordinary off-shell finite scalar bubble is nonlocal. It
is not assigned a finite value by this ultraviolet calculation.

## 2. Its covariant divergence does not change the two-gaugino coefficient

The coefficient in (1) is an adjoint-covariant polynomial when
\(\bar h_i\) transforms in the same representation as
\(\bar\phi_i\). Its covariant ordinary source completion contains
that polynomial multiplying
\(\nabla_{+\dot a}\bar\lambda^{A\dot a}\).
With the repository's original transformations
\[
Q_-\bar\phi_i=0,\qquad
Q_-V^B_{+\dot a}=-2\bar\lambda^B_{\dot a},
\qquad Q_-\bar\lambda^C_{\dot a}=0,
\]
the potential two-gaugino term in the variation of the covariant
divergence contains
\[
F_{ABC}
\bar\lambda^B_{\dot a}\bar\lambda^{C\dot a}=0.
\tag{2}
\]
Indeed the Grassmann sign and the antisymmetry of the dotted
spinor tensor give
\[
\bar\lambda^B_{\dot a}\bar\lambda^{C\dot a}
=
\bar\lambda^C_{\dot a}\bar\lambda^{B\dot a}.
\]
Equation (2) follows before any colour or equation-of-motion
identification. The certificate verifies the Grassmann product
with independent odd generators and the entire antisymmetric
colour contraction.

This proves the stated covariant divergence has zero
supersymmetry variation in the requested output channel.
It does not replace the calculation of other ordinary source
counterterms or higher-coupling source restoration.

## 3. An explicit homogeneous finite-source ambiguity

The leading nonlinear-source coefficient requires a finite
normalization prescription. The ambiguity can be exhibited
without a projection or an equation of motion.

Take adjoint matter for \(SU(2)\), with the structure constants
equal to the three-index antisymmetric tensor. A cubic covariant
choice is
\[
\bar h_i=\bar\phi_i\,\bar\phi_j\bar\phi_j.
\]
The following finite source addition has the same dimension,
spinor type and matter charge as that source and is gauge
invariant:
\[
\delta\mathcal O
=\hbar g\,F_{Ajk}\,
\bar\phi^k
(\nabla_{+\dot a}\bar\phi^j)
\bar\lambda^{A\dot a}.
\tag{3}
\]
Its gauge invariance is the exact invariance identity of the
three-index structure constant, checked entry by entry.
Its variation is
\[
Q_-\delta\mathcal O
=
-2\hbar g^2 F_{Ajk}F^{j}{}_{Bl}
\bar\phi^k\bar\phi^l
\bar\lambda^B_{\dot a}\bar\lambda^{A\dot a}
\]
\[
=
2\hbar g^2
\bigl[
\delta_{AB}\bar\phi^k\bar\phi^k
-\bar\phi^A\bar\phi^B
\bigr]
\bar\lambda^B_{\dot a}\bar\lambda^{A\dot a}.
\tag{4}
\]
This is nonzero. At \(\bar\phi^1=\bar\phi^2=0\), its coefficient
matrix is
\[
2\hbar g^2(\bar\phi^3)^2
\begin{pmatrix}
1&0&0\\
0&1&0\\
0&0&0
\end{pmatrix}.
\]
Thus the complete representative of the generalized source map
is not independent of homogeneous finite source changes.
The prescribed calculation must fix these terms, as well as
independent finite terms in the classical partner.

Equations (1) and (2) do not generate the ambiguity (3): they
concern a particular covariant divergence whose variation is
zero. Equation (3) is a distinct allowed source normalization.

## 4. The possible order-\(g^2\) ordinary source pole

An ordinary source counterterm with the required scalar spectators
and a hatted vector can contain an open rank-one hatted Clifford
word multiplying the gaugino. Varying its hatted vector inserts
the original second rank-one hatted bilinear from
\(Q_-V_{\hat m}\). At the physical two-gaugino output, both
bilinears have their original constant hatted-spinor endpoints:
\[
(\eta^{\mathsf T}C_{\rm hat}\Gamma^{\hat m}\eta)
(\eta^{\mathsf T}C_{\rm hat}\Gamma_{\hat m}\eta)=0.
\tag{5}
\]
Here \(\eta\), \(C_{\rm hat}\) and \(\Gamma^{\hat m}\) are the
original constant hatted spinor, charge-conjugation matrix and
hatted Clifford matrices used by the continuation.
Each rank-one bilinear is zero individually. This is an exact
endpoint identity, independent of the hatted dimension. A
singular coefficient cannot convert it into a finite contribution.
Varying the gaugino instead gives bosonic output and cannot
contribute to the specified two-gaugino coefficient.

For the corresponding barred-vector–antichiral-gaugino source
tensor, the two-gaugino part of \(Q_-\) is identical in the
continued and four-dimensional theories. The original barred
vector transformation has no hatted-dimension factor. A pole
source term and its partner therefore have the same variation
in this output channel; their cancellation does not leave an
epsilon-dependent finite commutator.

The exclusion of other source-antifield contributions must use
the graph as well as dimensions. For example,
\(V^\ddagger\Xi\,\bar\phi^{r-1}\) is dimensionally allowed for a
degree-\(r\) source. Its original supersymmetry action vertex has
only one internal gaugino leg when \(V^\ddagger\) is external,
so it is a bridge and cannot appear in the one-loop
one-particle-irreducible source cycle. An original source
antifield cannot be an internal propagator endpoint. The
remaining matter-antifield and auxiliary possibilities retain
a matter field or give bosonic output under their single
antibracket. They cannot give two gauginos and exactly the
degree-\((r-1)\) antiscalar spectators in this cycle.

These statements address possible contamination of this one
output coefficient. They do not calculate the unneeded pole
coefficients or declare the complete ordinary source
counterterm to be zero.

## 5. Review of the lowest-coupling pure-SYM source packet

The independent replay of
[two_loop_source_low_order.py](two_loop_source_low_order.py)
passes all 97 checks. Its coupling-order-zero source
self-contractions vanish. At coupling order one, the complete
ordinary vector cubic vertex and the original gaugino-antifield
vertex give the two possible one-loop bubbles; both complete
tensors vanish for unrestricted external barred and hatted
momentum. The nonlinear-source terms give massless source
tadpoles. Through one supersymmetry ghost, the original
gauge-fixing mixing gives no additional one-particle-irreducible
species matching. An antifield-linear quadratic action vertex
has at most one internal leg and is a bridge.

This validates the stated lowest-coupling ordinary source zero.
It does not set its order-\(g^2\) or higher source/partner
counterterms to zero.

## Reproduction

```bash
python stage28/chiral_generalized_source_review.py --check
python stage28/two_loop_source_low_order.py --check
```
