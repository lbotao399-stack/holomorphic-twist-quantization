# Complete lower primitive finite term on the SU(3) witness

This is the unmarked incoming antifield/vector amplitude of the
first relative holomorphic covariant derivative, at order \(tg^2\)
on the color projection used in the [single-longitudinal
test](open-derivative-su3-single-longitudinal.md).
Take input colors \(T_3,T_8\) and antifield/vector colors \(T_3,T_8\)
in the orthonormal Gell-Mann basis. Let \(q,p\) denote the
independent antifield and vector momenta, and put
\[
 a=q_{+\dot1},\qquad b=p_{+\dot1},
 \qquad F=p_{+\dot2} V_{+\dot1}-p_{+\dot1} V_{+\dot2}.
\]
Use the [barred radial convention](open-derivative-barred-finite-radial.md)
at nonexceptional Euclidean momenta. Stripping
\(i\lambda_{\rm engine}^{\ddagger-}F\,tg^2/(4\pi)^2\), the
finite primitive result is
\[
 \boxed{\frac{-9a+14b}{4}\log\frac{\mu^2}{p^2}
       +\frac{-18a+12b}{4}\log\frac{\mu^2}{q^2}
       +\frac{-162a+157b}{12}} .
\]

The opposite vertex in each source-antifield bubble carries momentum
\(p\); in each rigid bulk antifield bubble it carries \(q\).
After combining two denominators the only invariant inside the
parameter logarithm is \(x(1-x)p^2\) or \(x(1-x)q^2\), respectively,
so the corresponding scale logarithm has the directly integrated
[ordinary-pole coefficient](open-derivative-incoming-antifield-quadratic.md).
One-vertex tadpoles are scaleless in DR. The checker enumerates
the 48 allowed triangle Wick color layouts in each ordering and
annihilates every one of them on these Cartan colors before doing
any momentum integral, so no convergent triangle remainder is assumed
away. The signed source lifts admit no explicit hatted term at this
order, as checked in the [explicit hatted replay](open-derivative-explicit-hat-balance.md).
These statements about the triangle are restricted to this probe.

The remaining rational constants were integrated directly.
For a bubble with a numerator of total degree two, the radial
excess is zero or one. The integrands of both residue terms are
polynomials in \(x\) of degree at most two, including the variance
\(x(1-x)\) for excess one. For the rational constant the weight
is \(-\log[x(1-x)]\) for excess zero and
\(1-\log[x(1-x)]\) for excess one, from the \(H_1=1\) term in
the Laurent expansion. Both weights are integrated using their
exact first three moments, with two different node sets. All seven
nonzero bubble graph records and their 20 color polynomials agree
exactly across the two node sets. The following are the six nonzero
projected terms:

| Bubble source placement | Scale log coefficient | Rational constant |
| --- | ---: | ---: |
| Antifield at differentiated source letter, plain derivative | \(-9a/4\) | \(-9a/2\) |
| Antifield at other source letter, plain derivative | \(9b/4\) | \(9b/2\) |
| Antifield at other source letter, connection | \(5b/4\) | \(31b/12\) |
| Bulk antifield, derivative on linear curvature | \(3b\) | \(6b\) |
| Bulk antifield, derivative on nonlinear curvature | \(-3a\) | \(-6a\) |
| Bulk antifield, source connection | \(-3a/2\) | \(-3a\) |

In particular the source connection constant is not twice its
pole: the difference is \(b/12\). It would be missed by multiplying
the full lower pole by a universal bubble constant.

In the cubic Ward test, the nonlinear Euler variation replaces \(q\)
here by \(q_{\rm gluino}+p_{\rm longitudinal}\), *including* in the
second logarithm, and multiplies the above expression by the signed
Euler spin insertion and spectator curvature. The result is a lower
source input to the finite Ward identity, not the finite Ward sum.

The two-node-set [replay](replay-open-derivative-lower-bubble-finite.py),
[exact checker](check-open-derivative-lower-finite.py), and
[graph table](out/open-relative-lower-finite/edge.json) are included.
