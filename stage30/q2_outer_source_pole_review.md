# Independent radial check of the open two-loop source pole

The original source and open output tensor are specified in
[the complete graph calculation](q2_outer_source_pole.md).
This review independently integrates its mixed external-momentum
coefficient. It leaves every source colour and output spinor tensor
to the original graph calculation.

The external hatted vector carries barred momentum \(p\), and the
external gaugino carries barred momentum \(r\). The internal vector
momentum \(q\) enters the finite triangle; the remaining fermion
propagator has momentum \(r-q\). The hatted vector index is retained
even though its external momentum is barred.

## 1. Exact inner coefficient

Expand the exact all-\(\epsilon\) triangle only to first order in
the external barred momentum \(p\). Its original parameter numerator
is \(x_0x_2(p\cdot q)\), and its zeroth-order denominator is
\([x_2(1-x_2)q^2]^{1+\epsilon}\).
The first parameter integral is

\[
\int_0^{1-x_2}x_0x_2\,dx_0
=\frac{x_2(1-x_2)^2}{2}.
\tag{1}
\]

The remaining parameter integral is consequently

\[
\frac12\int_0^1x_2^{-\epsilon}(1-x_2)^{1-\epsilon}\,dx_2
=\frac{\Gamma(1-\epsilon)\Gamma(2-\epsilon)}
       {2\Gamma(3-2\epsilon)}.
\tag{2}
\]

No parameter endpoint is dropped. The hatted numerator
\(q_{\hat n}\) and the open rank-three source tensor remain.

## 2. Outer angular and radial coefficients

The hatted numerator of the remaining propagator is
\(-q_{\hat r}\). The linear term of its denominator is
\[
\frac{1}{(q-r)^2}
=\frac1{q^2}+\frac{2q\cdot r}{(q^2)^2}
+\text{terms of higher degree in }r.
\tag{3}
\]

For barred \(p,r\), the complete rank-four isotropic average of
\(q_{\hat n}q_{\hat r}(p\cdot q)(r\cdot q)\) has exactly one
nonzero metric pairing:
\[
\frac{\widehat g_{nr}(p\cdot r)}
{(4-2\epsilon)(6-2\epsilon)}(q^2)^2.
\tag{4}
\]

The radial integral with a positive auxiliary infrared mass has
the factor
\[
\frac{\Gamma(4-\epsilon)\Gamma(2\epsilon)}
{\Gamma(2-\epsilon)\Gamma(4+\epsilon)}.
\tag{5}
\]

In (4)–(5),
\[
\frac{\Gamma(4-\epsilon)}
{\Gamma(2-\epsilon)(4-2\epsilon)(6-2\epsilon)}
=\frac14.
\tag{6}
\]

Combining the original triangle's factor \(-2\), the propagator's
hatted sign \(-1\), the denominator factor \(2\), (2), and (6)
gives the positive scalar coefficient

\[
\boxed{
\frac{\Gamma(2\epsilon)\Gamma(1-\epsilon)\Gamma(2-\epsilon)}
{2(1+\epsilon)(2+\epsilon)(3+\epsilon)\Gamma(3-2\epsilon)}
}.
\tag{7}
\]

Its residue is
\[
\frac12\cdot\frac12\cdot
\frac1{2\cdot1\cdot2\cdot3}
=\boxed{\frac1{48}}.
\tag{8}
\]

The remaining ordered Clifford sign and original Majorana/Wick
weights are separate from this scalar integration and are recorded
for all original attachments in the graph certificate.

## 3. Positive powers of the regulator

Let the auxiliary infrared mass in (5) be \(M\). Restoring the
modified-minimal-subtraction measure multiplies (7) by
\(e^{2\gamma_{\rm E}\epsilon}(\mu^2/M^2)^{2\epsilon}\).
The coefficient of its simple pole is \(1/48\), its finite
coefficient is

\[
\frac1{288}-\frac1{24}\log\frac{M^2}{\mu^2},
\tag{9}
\]

and its coefficient of \(\epsilon\) is

\[
\frac{97}{1728}+\frac{\pi^2}{288}
-\frac1{144}\log\frac{M^2}{\mu^2}
+\frac1{24}\log^2\frac{M^2}{\mu^2}.
\tag{10}
\]

The executable review also records the coefficient of
\(\epsilon^2\). Equations (9)–(10) belong to this specified
infrared-rearranged moment. They are not the finite part of the
unexpanded two-loop source amplitude.

## 4. Proper-subgraph scope

The original degree-zero two-gaugino source counterterm has no
external-momentum dependence. After it is contracted, its remaining
bubble depends only on \(p\); its coefficient of \(p\cdot r\) is
therefore zero. The zero bosonic-source pole and the ultraviolet-
convergent third cycle contribute no proper pole either. The
complete graph census verifies these cycles before using this
kinematic observation. Thus the scalar pole (8) survives proper
subtraction in the stated open ordinary-source coefficient.

This statement does not subtract the distinct \(p^2\) coefficient
or identify the finite two-loop Ward operation. The open classical
partner, source variations and current normalization remain in that
recovery problem.

## 5. Independent nonzero colour and dotted-index check

For \(F_{ABC}=\epsilon_{ABC}\), the complete first active-pair
colour tensor evaluates exactly:

\[
\sum_{x,y}
(F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}
=2\delta_{AB}\epsilon_{ECD}
-\delta_{BD}\epsilon_{ECA}
-\delta_{AD}\epsilon_{ECB}.
\tag{11}
\]

The executable review checks all \(3^5\) colour assignments
against this independently contracted expression. In particular,
take \(A=B=1,E=2,D=1,C=3\) and original dotted indices
\((\dot a,\dot b,\dot e,\dot c)=(+,-,+,+)\), with
\(\epsilon_{+-}=-1\), as in the original action. The three
active-pair terms of the complete source tensor give \(0+0+1=1\).
Thus summing the three original source-pair choices does not
cancel the open pole.

Run the independent exact calculation:

    python stage30/q2_outer_source_pole_review.py --check
