# Exact input for the nonzero order-g³ field-strength–gaugino channel

The code `dr_g3_f_vertices.py` reconstructs the literal Stage 25 vertices for
\(\mathfrak f^A\bar\lambda_{\dot a}^B\longrightarrow
\Lambda_i^C\Lambda_j^D V_\mu^E\), at one loop and order \(g^3\), before any
cohomology reduction. It is input for the separate ring evaluation; the vertex
checks alone are not a claimed amplitude or score increase.

The original completed letter and its field part are
\[
\mathfrak f^A=\frac i2\left(
\partial_{+\dot1}V_{+\dot2}-\partial_{+\dot2}V_{+\dot1}
+g[V_{+\dot1},V_{+\dot2}]\right)^A+\lambda_-^{\ddagger A}.
\]
The coefficient of \(\lambda_-^\ddagger\) is recomputed from the free action:
\[
Q_-\left[\frac i2(\partial_{+\dot1}V_{+\dot2}
-\partial_{+\dot2}V_{+\dot1})\right]
=-\big(C\gamma^\mu\partial_\mu\Lambda\big)_{\lambda_-}.
\]
The exact ratio is one; no comparison coefficient is fitted.

## Vertices and momentum numerators

The matrix indices below are those already used in Stage 25. Derivatives give
\(i p_\mu\). The two field-strength coefficients are
\[
-\frac12\left(
\sigma^\rho_{+\dot1}\sigma^\nu_{+\dot2}
-\sigma^\rho_{+\dot2}\sigma^\nu_{+\dot1}\right)p_\rho,
\qquad
\frac{ig}{2}\sigma^\nu_{+\dot1}\sigma^\rho_{+\dot2}F_{Ayz}.
\]
The evanescent closure is the full hatted covariant equation-of-motion term
\[
E_{\mathfrak f}^A
=\big(C\gamma_5\big)_{\lambda_-,j}\Gamma^m
\left(\widehat\partial_m\Lambda_j^A
+g F_{Ayz}\widehat V_m^y\Lambda_j^z\right).
\]
Its linear term has numerator
\(i(C\gamma_5)_{\lambda_-,j}\widehat p_m\Gamma^m\), and its nonlinear term
has numerator \(gF_{Ayz}(C\gamma_5)_{\lambda_-,j}\Gamma^m\).
Both are included in the source product with \(\bar\lambda_{\dot a}^B\).

The three-gluon vertex is the full dimensional continuation of
\[
-gF_{xyz}(\partial_M V_N^x)V_M^yV_N^z.
\]
Its all-barred numerator is \(-ig\delta_{ac}\delta_{b\rho}p_\rho\).
The code also includes the three hatted branches: the two \(N\) indices hatted,
the \(M\) index hatted, and all three vector indices hatted. Their Clifford,
metric, and momentum labels remain attached to the original slots.

## Complete one-particle-irreducible graph families

The direct closure insertion has a linear source of order zero or a nonlinear
source of order \(g\). It is combined, respectively, with three or two ordinary
cubic vertices. The code enumerates all such sequences using
\(\Lambda V\Lambda\) and \(VVV\); impossible species assignments give zero.
There are 12 candidate sequences before this automatic exclusion.

The action-breaking double insertion contains one \(\Delta_0\), of order
\(g\). The linear field-strength source is combined with two ordinary cubic
vertices and the nonlinear source with one. Every placement of \(\Delta_0\)
is included, giving 16 candidate sequences.

No ghost loop contributes: a ghost cubic with physical external fields has two
internal ghost slots, which cannot connect this ring to its fermionic source.
The supersymmetry ghost–antighost mixing is excluded by the same antighost
imbalance argument as in `dr_g3_scope.md`. A quartic gauge vertex has at least
two external gauge fields in a one-loop one-particle-irreducible ring, whereas
the required channel has only one. Hence no quartic interaction contributes.

The operator \(\mathfrak f\bar\lambda\) is Grassmann odd. With the required
ordering that places \(\Delta_0\) first, the double-insertion answer therefore
has a minus sign relative to the ring's source-first ordering:
\[
\text{Ward residue}=\text{direct }E_{\mathcal O}
-\text{source-first }(\mathcal O,\Delta_0)\text{ residue}.
\]
The sign is the same convention used in `stage25/run_s1.py`; it is not chosen
by agreement with another regulator.

## Finite restoring-action prescription

Unlike the \(\bar\lambda\bar\lambda\) source, this completed source contains
\(\lambda_-^\ddagger\). A finite gaugino kinetic counterterm would contribute
through its BV bracket, including a term with two gauginos and one gauge field.
It must be included or explicitly fixed, not silently discarded.

Stage 25 fixes the difference between the gauge and gaugino finite kinetic
counterterms. In its normalization the restoring condition is
\[
b-a=\frac{c_2}{24\pi^2}.
\]
The common supersymmetric kinetic shift remains free, as explicitly stated in
`stage25/report/dr_composite.tex`. Choose the concrete prescription
\[
\boxed{b=0,\qquad a=-\frac{c_2}{24\pi^2}.}
\]
Here \(c_2\) has precisely the Stage 25 normalization, including its stated
coupling and quadratic-colour factor. The gauge counterterm has no derivative
with respect to a gaugino. Its bracket with the only antifield in this source
is consequently zero. The gaugino counterterm is zero by the declared choice.
No finite redefinition of the displayed coupling or of the composite source
is added, and the finite source terms are
\(\delta\mathcal O_{\rm fin}=\delta P_{\rm fin}=0\).

This prescription lets the direct and double-insertion calculation supply the
complete field-channel Ward residue within the Stage 25 action principle. It
does not make the raw field representative independent of finite source or
action choices. A comparison with another prescription must retain those
finite terms.

## Exact checks

```bash
python stage26/dr_g3_f_vertices.py
```

There are 41 exact checks. The independently reconstructed coefficients,
orders, momenta, hatted words and colour slots agree with the literal Stage 25
model. The check converts its finite dyadic coefficients to rational numbers
without tolerance or fitting. The construction itself uses only the exact
sigma and Clifford matrices and exact rational arithmetic.
