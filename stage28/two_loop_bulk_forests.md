# Ordinary bulk subtractions in the leading field-strength-cubic channel

For the original \(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda,V\)
channel at coupling degree three, the one-loop **antifield-free ordinary
bulk** minimal-subtraction counterterm cographs vanish. This statement
includes the nonlinear source term. It does not set proper source
counterterms, contact counterterms, supersymmetry-restoring terms or
antifield counterterms to zero.

The counterterms must first have their correct full-dimensional
tensors. The result is not permission to omit their hatted components
in a general forest calculation.

## 1. The original scalar-weighted bubble is zero

Use the original linear field-strength coefficient, already calculated
in [two_loop_primitive.md](two_loop_primitive.md):

\[
\frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V_\mu(q)}
=-\frac12
\left(\sigma^\nu_{+\dot+}\sigma^\mu_{+\dot-}
     -\sigma^\nu_{+\dot-}\sigma^\mu_{+\dot+}\right)\bar q_\nu.
\tag{1}
\]

Its hatted vector entries vanish because the original source contains
the four-dimensional field strength. The exact original matrices give

\[
q^\mu\frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V^\mu(q)}=0,
\qquad
\left[C\gamma^\mu\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V^\mu(q)}=0.
\tag{2}
\]

The one-loop \(E_{\mathfrak f}\mathfrak f\to\Lambda\) cograph
has numerator

\[
\left[C_d\hat{\slashed k}
      (\bar{\slashed k}+\hat{\slashed k})\gamma^\mu
\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p-k)}{\delta V^\mu(p-k)}.
\tag{3}
\]

The hatted-propagator part in (3) is

\[
-\hat k^2\left[C_d\gamma^\mu\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p-k)}{\delta V^\mu(p-k)}=0.
\tag{4}
\]

The barred-propagator part retains one hatted momentum and its open
Clifford letter. With unrestricted physical external \(\bar p\),
and zero hatted external momentum, every scalar propagator denominator
and scalar insertion weight is even under \(\hat k\mapsto-\hat k\).
This numerator is odd and its integral is zero. The executable stores
its nonzero original row before integration; it is not discarded as
an evanescent operator.

The zero also holds with a full external hatted momentum before the
last sewing. Write the coefficient matrix in (1) as
\(T_{\mu\nu}\bar q^\nu\) only for this identity. Tensor integration
of the odd branch can leave the following two four-dimensional rows,
multiplied by the retained open \(\Gamma(\hat p)\) and scalar
coefficient functions:

\[
\begin{aligned}
&\left[C\gamma_5\gamma^\mu\gamma^\nu\right]_{\lambda_-,a}
  T_{\nu\mu}=0,\\
&\left[C\gamma_5\bar{\slashed p}\gamma^\mu\right]_{\lambda_-,a}
\frac{\delta\mathfrak f_{\rm lin}(p)}{\delta V^\mu(p)}=0.
\end{aligned}
\tag{5}
\]

Every original spinor entry of (2), (4) and (5) is checked
symbolically. The covariances and scalar coefficient functions need
not be evaluated because they multiply these exact zero rows.

## 2. Full ordinary two-point and three-point insertions

The ordinary gaugino pole is the full open tensor from
[chiral_open_selfenergy.md](chiral_open_selfenergy.md), with
\(\bar{\slashed q}+\hat{\slashed q}\). Its insertion between the
two original fermion propagators uses

\[
(\bar{\slashed q}+\hat{\slashed q})^3
=-(\bar q^2+\hat q^2)
 (\bar{\slashed q}+\hat{\slashed q}).
\tag{6}
\]

Thus it changes only a scalar weight in (3). The identity follows
from the full Clifford anticommutator in any dimension. An independent
open eight-by-eight matrix replay retains a symbolic hatted momentum.

The vector pole from [chiral_open_gauge.md](chiral_open_gauge.md) has
tensor

\[
(\bar q^2+\hat q^2)\delta_{MN}-q_Mq_N.
\tag{7}
\]

Contracting (7) with the internal source (1) eliminates its
longitudinal term by (2); the remaining insertion again changes only
the scalar weight in (3). An auxiliary-mass metric counterterm has
the same scalar-weight property. All hatted momentum dependence in
the scalar weight is retained.

The ordinary gaugino-gauge vertex pole is momentum independent and
has the full \(\gamma_M\) tensor. Its cograph is (3), multiplied
by its counterterm coefficient. This tensor statement concerns the
ordinary pure-SYM action, which contains no \(\gamma_5\) coupling;
its full-dimensional Clifford and vector contractions do not
distinguish barred and hatted Lorentz indices. It does not apply to
the finite supersymmetry-restoring vertex tensors.

A vector cubic counterterm forces the unique source fermion to be
the physical external gaugino. The source
\(E_{\mathfrak f,\rm lin}=C_d\hat{\slashed\partial}\Lambda\)
then vanishes through its external hatted momentum. No
one-particle-irreducible ordinary ghost cograph has the required
field species. These claims are checked by actual slot matching and
edge-deletion connectivity in the certificate.

## 3. Nonlinear source: the additional necessary case

At coupling degree one in the source there are two types.

For \(E_{\mathfrak f,\rm lin}\mathfrak f_{\rm nl}
\mathfrak f_{\rm lin}\), the only one-particle-irreducible
ordinary two-point counterterm cograph has its source fermion
external. Its external hatted derivative is zero as above.

For \(E_{\mathfrak f,\rm nl}\mathfrak f_{\rm lin}
\mathfrak f_{\rm lin}\), the source's evanescent covariant
derivative contains one hatted gauge field. The gaugino is external;
one original linear field strength is also external. The remaining
hatted vector and linear-source vector connect to the ordinary
vector two-point counterterm. Its mixed tensor is

\[
-\hat q_m\bar q_\nu.
\]

Its contraction is identically

\[
-\hat q_m\bar q_\nu
 \frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V_\nu(q)}=0.
\tag{8}
\]

The hatted momentum is retained in (8). A metric auxiliary-mass
counterterm has no mixed hatted/barred entry, so it gives zero too.
This case cannot be justified merely by citing a linear-source
bubble; it uses the mixed tensor in (8).

## 4. Exhaustion and scope

At order \(g^3\), a marked one-loop ordinary two-point counterterm
costs \(g^2\), and a marked one-loop ordinary cubic counterterm
costs \(g^3\). The remaining one-loop cograph therefore has exactly
one of the following contents:

| source coupling degree | marked counterterm | other ordinary vertex |
|---:|---|---|
| 0 | two-point, degree 2 | cubic, degree 1 |
| 0 | cubic, degree 3 | none |
| 1 | two-point, degree 2 | none |

A quartic counterterm or an additional ordinary interaction exceeds
the coupling degree. The executable enumerates all field-species
contractions in this table, including the ordinary ghost candidates
and both nonlinear-source types. No trace, colour-rank restriction or
equation of motion is imposed on the output.

Consequently these ordinary antifield-free bulk subtractions do not
alter the leading direct-source result. The missing denominators
identified in [chiral_forest_audit.md](chiral_forest_audit.md) still
have to be repaired in the **proper source** subgraphs. Their outer
cographs are different and are not covered by (3). The other
action-breaking family, antifield terms and finite restoring/source
terms also retain their separate calculations. This result is not
a complete \(Q_2\) value.

```bash
python stage28/two_loop_bulk_forests.py --check
```

The recorded certificate contains 107 exact checks and the complete
cograph species census for the displayed coupling degree.
