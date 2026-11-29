# Nonlinear chiral sources with both matter indices open

Keep the original massless, anomaly-free, compact semisimple gauge-theory
scope and the manuscript convention \(t_A=i\rho_A\). Let
\(\bar h_i(\bar\phi)\) be any local polynomial transforming like
\(\bar\phi_i\), so that the completed source

\[
\bar h_i(\bar\phi)
\bigl(\psi_+^i+i\sqrt2\,\bar F^{\ddagger i}\bigr)
\tag{1}
\]

is gauge invariant. The leading one-loop coefficient with two original
barred gauginos and all uncontracted barred scalars is

\[
\boxed{
\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
(t_A t_B)^i{}_j
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.}
\tag{2}
\]

The prescription is minimal pole subtraction, the explicitly calculated
ordinary-gauge-restoring source below, and zero independent homogeneous
finite source and classical-partner terms. Nonlinear sources admit finite
changes that alter this representative; an explicit nonzero example is
calculated in [the independent source review](chiral_generalized_source_review.md).
Equation (2) concerns the stated output. It does not give the other
matter outputs or the higher-coupling nonlinear gauge-restoring terms.

## 1. Opening the original Majorana colour contraction

It is not valid to insert a matrix into a trace formula after using
cyclicity. [chiral_open_colour.py](chiral_open_colour.py) instead opens
the two matter indices in every original source vertex before Wick
contraction. It follows the directed indices along each original
matter line and retains all eight possible ordered matrix words:
both orders of \(\rho_A,\rho_B\), with either matrix independently
transposed. The scalar-source endpoint and the fermion-source endpoint
are never identified.

Both matter matchings, both external gaugino assignments, both ring
orientations, the original Grassmann signs and every original spinor
entry are retained. The source is odd, so the source-first breaking
insertion has its original minus sign. Before angular averaging, the
sum over the four barred momentum directions is zero. Each hatted
direction contributes

\[
-2i
\frac{\partial\bar h_i}{\partial\bar\phi_j}
\bigl(\rho_A^T\rho_B+\rho_B^T\rho_A\bigr)^i{}_j
\epsilon^{\dot a\dot b}.
\tag{3}
\]

All entries with an undotted external gaugino vanish. The same open
matrix is derived independently from the full Majorana matrices in
[chiral_generalized.py](chiral_generalized.py), with no ring evaluator
or cyclic trace simplification. The unit-matrix checks span both
source indices and both generator matrices; a further complex-matrix
check retains three separate hatted directions.

The logarithmically divergent radial tensor integral gives
\((d-4)/(4\epsilon)=-1/2\). Thus the finite amputated tensor is

\[
\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
\bigl(\rho_A^T\rho_B+\rho_B^T\rho_A\bigr)^i{}_j
\epsilon^{\dot a\dot b}.
\tag{4}
\]

The two-gaugino density has half this second fermionic derivative.
Since \(\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}\) is
symmetric in \(A,B\), it can be written

\[
\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
(\rho_A^T\rho_B)^i{}_j
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
\tag{5}
\]

## 2. The separately calculated ordinary-gauge source correction

For the ordinary ghost \(c^A(p)\) and gaugino
\(\bar\lambda^B(q)\), the two indices \(A,B\) remain ordered.
The direct BMHV gauge-breaking triangle gives

\[
-\frac{i\sqrt2g^2}{32\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
\bigl[(\rho_A+\rho_A^T)\rho_B\bigr]^i{}_j
(\partial_{+\dot a}c^A)\bar\lambda^{B\dot a}.
\tag{6}
\]

Every coefficient of the gaugino momentum is zero. The full numerator
and denominator Taylor terms are kept; the denominator-shift terms
cancel as an open spinor tensor. The ordinary pole is zero in each
directed word. The direct ring certificate contains 772 exact
word, spinor and momentum comparisons.

Consequently the required leading finite source is

\[
\delta\mathcal O_{\rm restore}
=\frac{i\sqrt2g^2}{32\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
\bigl[(\rho_A+\rho_A^T)\rho_B\bigr]^i{}_j
V^A_{+\dot a}\bar\lambda^{B\dot a}.
\tag{7}
\]

At this coupling degree, its ordinary BRST variation cancels (6)
pointwise. This cancellation occurs before attaching the original
ghost propagator and gauge-fixing supersymmetry mixing. The scalar
polynomial does not alter that cancellation. Nonlinear BRST terms
begin at the next coupling degree and are outside the assertion here.

Using the original transformations
\(Q_-\bar\phi=0\),
\(Q_-V_{+\dot a}=-2\bar\lambda_{\dot a}\) and
\(Q_-\bar\lambda=0\), equations (5) and (7) give

\[
\begin{aligned}
&\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
\bigl[\rho_A^T\rho_B
      -(\rho_A+\rho_A^T)\rho_B\bigr]^i{}_j
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}\\
&\hspace{8mm}=
\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
(t_A t_B)^i{}_j
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
\end{aligned}
\tag{8}
\]

The unwanted transpose cancels before any assumption about a real
representation. The independent certificate checks covariance under
a non-real unitary matter-basis change, transforming the polynomial
Jacobian as well as both generators. The raw expression changes;
the recovered one does not.

## 3. Why the polynomial extension has no omitted contraction

A connected one-loop graph that is one-particle irreducible has one
cycle. Every vertex on it has exactly two internal half-edges; a
vertex away from it would be joined by a bridge. In the requested
output, the original source matter fermion must be internal.
Exactly one scalar in \(\bar h_i\) is therefore internal. The sum
over its choices is precisely
\(\partial\bar h_i/\partial\bar\phi_j\), with the other
scalars unchanged. This proves the polynomial rule at every finite
degree; no bound on that degree is imposed.

The same exclusion also has a count valid for connected graphs with
bridges. A degree-r polynomial source has r+1 original fields, and the
requested output has r+1. The one-loop valence identity therefore
requires the number of cubic vertices plus twice the number of quartic
vertices to equal two; quadratic mixings do not change it. Thus only
two cubic vertices or one quartic vertex can occur.

The two external gauginos use the original matter-breaking vertex
and the original gauge Yukawa. Adding a cubic \(W\) or \(\bar W\)
vertex to this cycle introduces another external field. It cannot
contribute to the same output with its already fixed scalar
spectators. The original free variation cancels, and the remaining
quartic breaking vertices do not have the required species and
engineering dimension. These are the same original variation
vertices whose complete linear-source census is recorded in
[chiral_scope.json](chiral_scope.json).

There are three further subtraction issues.

First, the ordinary one-loop source already has a generally nonzero
order-\(g\) bubble proportional to
\((\partial\bar h_i/\partial\bar\phi_j)(\rho_A)^i{}_j\).
It is evaluated independently in
[chiral_generalized_source_review.md](chiral_generalized_source_review.md).
It has no finite internal-dimension tail. Its covariant source
completion multiplies \(\nabla_{+\dot a}\bar\lambda^{A\dot a}\),
whose supersymmetry variation is exactly zero because

\[
F_{ABC}\bar\lambda^B_{\dot a}\bar\lambda^{C\dot a}=0.
\tag{9}
\]

At order \(g^2\), a possible hatted-vector source counterterm
contains a single open hatted Clifford word. Varying its hatted
vector into a second original gaugino produces two rank-one hatted
bilinears, each between the original constant hatted endpoints.
They vanish exactly. Its gaugino variation gives a bosonic output.
The barred-vector source tensor has its exact four-dimensional
two-gaugino variation, with no epsilon-dependent commutator with
pole extraction. Antifield alternatives additionally require the
one-particle-irreducible species count: the original linear
vector-antifield supersymmetry vertex has one propagating leg and
is a bridge.

Second, the pure-gauge breaking bridge cannot be discarded using
\(\operatorname{tr}\rho_A=0\), since its open polynomial coefficient
need not vanish. Instead its full original spinor numerator is zero.
With one endpoint open, every hatted term in \(\Delta_0\) has at
least one rank-one bilinear between two identical constant hatted
spinors. The barred terms have a common scalar open-hat overlap;
their remaining fully Majorana-symmetrized four-dimensional Fierz
tensor is zero. The certificate checks all original output entries
and every open internal spinor entry in one- and three-hat realizations.

Third, finite bulk brackets cannot supply the target at tree order.
The matter-fermion-antifield multiplier has dimension two and cannot
contain two gauginos. The scalar-antifield multiplier is a single
fermion and leaves the original source matter fermion. Differentiating
the completed auxiliary antifield leaves \(\bar h_i\) and a
dimension-two multiplier. None yields two gauginos and one fewer
barred scalar. Independent finite source or partner terms are fixed
to zero by the prescription stated above.

## 4. Nonzero chiral coupling and the classical partner

The completed original source is not generally closed:

\[
Q_0\!\left[\bar h_i(\bar\phi)
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
=-i\sqrt2\,\bar h_i
\frac{\partial\bar W}{\partial\bar\phi_i}.
\tag{10}
\]

For homogeneous \(\bar h_i\) of degree \(r\), its cubic-potential
partner has \(r+2\) barred scalars. A one-loop cycle can consume only
two, leaving at least \(r\) scalar spectators. The output in (2)
has \(r-1\). Thus the classical partner has no one-loop insertion
in this specified channel; it is retained in the Ward identity.
For a nonhomogeneous polynomial this argument applies separately
at every degree.

An explicit nonlinear source using a nonzero invariant cubic
\(\bar W\) is

\[
\bar W\,\bar\phi_i
(\psi_+^i+i\sqrt2\bar F^{\ddagger i}).
\]

Its classical partner is \(-3i\sqrt2\bar W^2\), and its calculated
one-loop two-gaugino coefficient is

\[
\boxed{\frac{i\sqrt2g^2}{16\pi^2}
\left[
\bar W\operatorname{tr}_{\mathcal R}(t_A t_B)
+\bar\phi_i(t_A t_B)^i{}_j
 \frac{\partial\bar W}{\partial\bar\phi_j}
\right]
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.}
\tag{11}
\]

The second term is the contraction into \(\bar W\) itself. It
would be missed by multiplying the linear-source answer by
\(\bar W\) and imposing a classical product rule.

For context, polynomial Konishi variations were studied in the
superspace framework by [Cachazo, Douglas, Seiberg and Witten](https://arxiv.org/abs/hep-th/0211170).
The coefficients, Majorana transpose cancellation and finite source
prescription here come from the displayed original BMHV amplitudes.

```bash
python stage28/chiral_open_colour.py --check
python stage28/chiral_generalized.py --check
python stage28/chiral_generalized_source_review.py --check
```
