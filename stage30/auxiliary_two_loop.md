# Original two-loop off-shell auxiliary two-point function

This note calculates the complete massless coefficient of
\(y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}\) in the original
\(F^i,\bar F_j\) two-point function. It includes the full hatted momentum
of the inner scalar self-energy, its strict pole counterterm, and the
one-loop quadratic scalar restoration. The auxiliary fields remain
independent fields. This supplies a bulk input to the two- and three-loop
source Ward identities; it is not the complete \(Q_2\).

## 1. Original action, signs, and complete graphs

Use the manuscript's weight \(\exp(S)\), with

\[
\begin{aligned}
\mathcal L={}&-\partial_M\bar\phi_i\partial^M\phi^i
 +i\bar\psi_{i\dot a}\bar\sigma^{\mu\dot a a}\partial_\mu\psi_a^i
 +\bar F_iF^i
\\
&+\frac12y_{ijk}F^i\phi^j\phi^k
 +\frac12y_{ijk}\phi^i\psi_a^j\psi^{ka}
 +\frac12\bar y^{ijk}\bar F_i\bar\phi_j\bar\phi_k
 -\frac12\bar y^{ijk}\bar\phi_i\bar\psi_{j\dot a}\bar\psi_k^{\dot a}.
\end{aligned}
\tag{1}
\]

The fermion kinetic term has the original full BMHV Majorana
continuation. Its propagator is \(-i\slashed kC_d^{-1}/k^2\).
The scalar propagator is \(1/k^2\), and the original auxiliary propagator
is \(-1\). No auxiliary field equation is used.

At the specified coupling degree there are four cubic action vertices.
The external \(F\) and \(\bar F\) require one holomorphic and one
antiholomorphic auxiliary vertex. The only additional compatible pairs
are the auxiliary pair or the Yukawa pair. The full labelled census is:

| Additional action pair | Disconnected | Connected, one-particle reducible | One-particle irreducible |
| --- | ---: | ---: | ---: |
| Auxiliary pair | 4 | 4 | 16 |
| Yukawa pair, including all Majorana pairings | 6 | 4 | 8 |

Every one-particle-irreducible auxiliary graph contains the original
subloop

\[
-\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}\frac1{(k-q)^2}=0.
\tag{2}
\]

This is an original massless scaleless tadpole; no infrared rearrangement
mass has been introduced. The eight remaining labelled graphs are the
two scalar lines of the original one-loop \(F\bar F\) bubble with the
complete original fermion scalar self-energy inserted on either line.
The complete edge-subgraph census gives exactly one proper ultraviolet
divergence per graph: this scalar self-energy. Every other proper
one-particle-irreducible subgraph is superficially convergent.

The one-loop \(F\bar F\) coefficient is
\(y_{imn}\bar y^{jmn}/2\). The two interchangeable scalar lines and
the inner Majorana coefficient give

\[
\frac12\times2\times\left(-\frac12\right)=-\frac12,
\qquad
y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}.
\tag{3}
\]

The flavour order in (3) is retained; it is not replaced by the square of
a flavour trace. The complete original one-loop one-particle-irreducible
\(F\phi\phi\) vertex census is empty in this pure-superpotential sector.
Its independent homogeneous finite coupling term is fixed to zero.

## 2. Exact inner tensors before outer integration

Keep independent barred and hatted components of every momentum,
\(q^2=\bar q^2+\hat q^2\). The complete inner scalar self-energy from
the original Yukawa vertices is

\[
-\frac{y_{imn}\bar y^{jmn}}{16\pi^2}
\frac{(3-\epsilon)\bar q^2+2\hat q^2}{2(3-2\epsilon)}
\frac{e^{\gamma_{\rm E}\epsilon}(\mu^2/q^2)^\epsilon
\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
{\epsilon(1-2\epsilon)\Gamma(1-2\epsilon)}.
\tag{4}
\]

Its singular counterterm is therefore

\[
\frac{y_{imn}\bar y^{jmn}}{16\pi^2\epsilon}
\left(\frac{\bar q^2}{2}+\frac{\hat q^2}{3}\right).
\tag{5}
\]

Its finite ordinary quadratic restoring term, with zero independent
homogeneous kinetic change, is

\[
\frac{y_{imn}\bar y^{jmn}}{96\pi^2}\bar q^2.
\tag{6}
\]

Equations (4)-(6) are rederived from the original contractions in
[the one-loop chiral calculation](chiral_quadratic.md).
The hatted coefficient in (5) differs from the barred coefficient. It
must be retained in a subgraph whose momentum is another loop momentum.

For clarity reuse \(B_1,B_2\), the dimensionless scalar integrals of
[Stage 29](../stage29/nested_forests.md), with the factors
\((16\pi^2)^{-1}\) and \((16\pi^2)^{-2}\) suppressed:

\[
\begin{aligned}
B_1&=\frac{e^{\gamma_{\rm E}\epsilon}(\mu^2/p^2)^\epsilon
\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
{\epsilon(1-2\epsilon)\Gamma(1-2\epsilon)},\\
B_2&=\frac{e^{2\gamma_{\rm E}\epsilon}(\mu^2/p^2)^{2\epsilon}
\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
{2\epsilon^2(1-2\epsilon)(1-3\epsilon)\Gamma(1-3\epsilon)}.
\end{aligned}
\tag{7}
\]

The tensor ratio needed for the actual nested graph is exactly

\[
\frac{\displaystyle\int d^{4-2\epsilon}q\,
 \frac{\hat q^2}{(q^2)^{2+\epsilon}(p-q)^2}}
{\displaystyle\int d^{4-2\epsilon}q\,
 \frac{1}{(q^2)^{1+\epsilon}(p-q)^2}}
=\frac{\epsilon\left[-(1-\epsilon)
 +2(1-2\epsilon)\hat p^2/p^2\right]}
{(1+\epsilon)(2-3\epsilon)}.
\tag{8}
\]

The corresponding ratio in the contracted graph is

\[
\frac{\displaystyle\int d^{4-2\epsilon}q\,
 \frac{\hat q^2}{(q^2)^2(p-q)^2}}
{\displaystyle\int d^{4-2\epsilon}q\,
 \frac{1}{q^2(p-q)^2}}
=\frac\epsilon2\left(\frac{\hat p^2}{p^2}-1\right).
\tag{9}
\]

These follow by Feynman parametrization and the complete tensor Gaussian.
The certificate independently compares the two Gamma-function tensor
coefficients with the rational expressions, keeping \(\hat p^2/p^2\)
independent throughout.

## 3. Complete meromorphic sum and proper subtraction

All following expressions multiply the explicit tensor
\(y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}/(16\pi^2)^2\).
The complete bare two-loop coefficient is

\[
-\frac{B_2}{2(3-2\epsilon)}
\left[
3-\epsilon
-(1-\epsilon)
\frac{\epsilon\left[-(1-\epsilon)
 +2(1-2\epsilon)\hat p^2/p^2\right]}
{(1+\epsilon)(2-3\epsilon)}
\right].
\tag{10}
\]

The complete strict proper-counterterm insertion is

\[
\left[\frac1{2\epsilon}
 +\frac{1-\hat p^2/p^2}{12}\right]B_1.
\tag{11}
\]

The insertion of (6) adds

\[
\left[\frac16
 +\frac\epsilon{12}\left(1-\frac{\hat p^2}{p^2}\right)\right]B_1.
\tag{12}
\]

Equations (10)-(12) are exact meromorphic expressions, so the positive
powers of \(\epsilon\) needed for later forests are also determined.
There is no uncomputed integral in this original graph family.

The coefficients through epsilon degree zero are:

| Sum | \(\epsilon^{-2}\) | \(\epsilon^{-1}\) | \(\epsilon^0\) |
| --- | --- | --- | --- |
| Bare | \(-1/4\) | \(\tfrac12\log(p^2/\mu^2)+\hat p^2/(12p^2)-11/8\) | \(-\tfrac12\log^2(p^2/\mu^2)-\tfrac{\hat p^2}{6p^2}\log(p^2/\mu^2)+\tfrac{11}{4}\log(p^2/\mu^2)+\tfrac{19\hat p^2}{72p^2}+\tfrac{\pi^2}{24}-\tfrac{259}{48}\) |
| Strict proper subtraction | \(1/4\) | \(-7/24\) | \(-\tfrac14\log^2(p^2/\mu^2)-\tfrac{\hat p^2}{12p^2}\log(p^2/\mu^2)+\tfrac53\log(p^2/\mu^2)+\tfrac{7\hat p^2}{72p^2}-\tfrac{155}{48}\) |
| Including the quadratic restoring insertion | \(1/4\) | \(-1/8\) | \(-\tfrac14\log^2(p^2/\mu^2)-\tfrac{\hat p^2}{12p^2}\log(p^2/\mu^2)+\tfrac32\log(p^2/\mu^2)+\tfrac{\hat p^2}{72p^2}-\tfrac{45}{16}\) |

Both prepared poles are independent of the external momentum magnitude
and its barred/hatted direction. The overall singular counterterm for
the last row is

\[
\frac{y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}}{(16\pi^2)^2}
\left(-\frac1{4\epsilon^2}+\frac1{8\epsilon}\right)
\bar F_jF^i.
\tag{13}
\]

This is the counterterm in the stated original BMHV continuation and
one-loop normalization. It does not determine the remaining two-loop
finite supersymmetry-restoring action or a change to another prescription.

## 4. A concrete lost term if the inner hatted momentum is discarded

Replacing the entire inner momentum by its barred part before sewing
would instead give, including the same barred finite restoration,

\[
-\frac{3-\epsilon}{2(3-2\epsilon)}B_2
 +\left(\frac1{2\epsilon}+\frac16\right)B_1.
\tag{14}
\]

Its simple pole is \(-1/(6\epsilon)\). The exact full result differs by

\[
-\frac1{8\epsilon}+\frac1{6\epsilon}
=\boxed{\frac1{24\epsilon}}.
\tag{15}
\]

Thus the inner hatted momentum affects an ordinary local ultraviolet
counterterm even when the eventual external momentum has no hatted
component. Keeping only a four-dimensional inner scalar self-energy
would produce the wrong two-loop bulk input.

## 5. Verification and scope

`auxiliary_two_loop.py` retains all 42 labelled original contractions,
classifies every proper ultraviolet subgraph of every one-particle-
irreducible graph, independently evaluates the tensor Feynman-parameter
ratios, compares the separate Gamma-function bubble products, and checks
all displayed Laurent coefficients and pole locality. Its 137 exact
checks pass.

```bash
python stage30/auxiliary_two_loop.py --check
```

The finite formulas assume zero physical masses and nonzero Euclidean
\(p^2\). They isolate the pure-superpotential coupling coefficient of a
general theory; gauge contributions and other coupling tensors are not
included. The complete three-loop source Ward identity needs this bulk
counterterm alongside its other bulk, antifield, source, and contact
terms. No value of the complete \(Q_2\) or \(Q_3\) is assigned here.
