# Nonlinear BV completion of one optional finite bb source change

This is a check on the **scheme dependence** of the physical BMHV
result. Nothing in the fixed source or its loop amplitudes is changed.
In particular this calculation does not identify a heat-kernel source
or replace a missing BMHV loop calculation.

Let \(t\) be the commuting rigid ghost, set
\(V_a=V_0+iV_3,\ V_b=V_1-iV_2\), and use the same linear
combinations on derivatives. The pairing is the invariant color pairing.
At the insertion point, multiply the following primitive by \(g^2/(4\pi)^2\)
and subtract its classical BV variation to obtain the optional change:
\[
 \frac{t}{12}\left(
 \langle V_b,\partial_a\lambda^{\ddagger-}\rangle
 -\langle V_a,\partial_b\lambda^{\ddagger-}\rangle
 -g\langle[V_a,V_b],\lambda^{\ddagger-}\rangle\right).
\]
The derivative and curvature rewriting is
\[
 \frac{t}{12}\left(
 \partial_a\langle V_b,\lambda^{\ddagger-}\rangle
 -\partial_b\langle V_a,\lambda^{\ddagger-}\rangle
 -\langle F_{ab},\lambda^{\ddagger-}\rangle\right),\qquad
 F_{ab}=\partial_a V_b-\partial_b V_a+g[V_a,V_b].
\]
The equality is pointwise, not modulo integration by parts. Neither
derivative of the pairing is dropped at nonzero source transfer.

## Gauge and rigid components

The gauge variation of the curvature pairing vanishes by invariance;
on each current only the inhomogeneous gauge-variation term survives.
Thus the primitive's gauge variation is exactly
\(t(\langle\partial_b c,\partial_a\lambda^{\ddagger-}\rangle
-\langle\partial_a c,\partial_b\lambda^{\ddagger-}\rangle)/12\).
There is no \(g^3\) shift for the mixed ghost/minus-antifield/vector row.
Among completions obtained by multiplying the displayed cubic term
by a scalar, this is the unique scalar choice with this property.
It does not imply that the fixed mixed \(g^3\) amplitude vanishes.

The same cubic term gives \(-1/6\) times
\(i\bar\lambda_{\dot1}V_b-\bar\lambda_{\dot2}V_a\) for exterior
colors \((1,2,3)\) ordered as gluino, antifield, vector, after stripping
\(t^2g^3/(4\pi)^2\). This follows from the two rigid vector rules
\(s_0V_a|_{\rm rigid}=-2it\bar\lambda_{\dot1}\) and
\(s_0V_b|_{\rm rigid}=-2t\bar\lambda_{\dot2}\).
The conjugate gluino slot of the rigid antifield couplings gives no second
term in this exterior sector. Thus the fixed \(5/4\) in the
[two ordinary polarization matrices](bmhv-bb-g3-minus-antifield-polarization-basis.md)
would become \(17/12\) **only** after this subtraction.

## Correlated fields-only Euler component through the quartic term

From the pinned Majorana kinetic and cubic vertices, the physical
Euler variation of \(\lambda^{\ddagger-}\) is
\(i(\nabla_b\bar\lambda_{\dot1}+i\nabla_a\bar\lambda_{\dot2})\),
where \(\nabla_j X=\partial_j X+g[V_j,X]\) for \(j=a,b\).
For example its free Fourier row, using \(\partial_j\mapsto i p_j\),
is \(-(p_1-ip_2)\bar\lambda_{\dot1}-i(p_0+ip_3)\bar\lambda_{\dot2}\).
Keep the variation of the antifield *before* projecting to pure fields.
Since the vector variations do not give a pure-fields, one-rigid term
here, the full Euler component of this primitive follows by replacing
\(\lambda^{\ddagger-}\) by this row in the pointwise primitive.
In particular, in units \(t g^3/(4\pi)^2\) the contribution being
subtracted is
\[
 \frac{i}{12}\left(
 \left\langle V_b,\partial_a([V_b,\bar\lambda_{\dot1}]
                            +i[V_a,\bar\lambda_{\dot2}])\right\rangle
 -\left\langle V_a,\partial_b([V_b,\bar\lambda_{\dot1}]
                            +i[V_a,\bar\lambda_{\dot2}])\right\rangle
 -\left\langle[V_a,V_b],\partial_b\bar\lambda_{\dot1}
                              +i\partial_a\bar\lambda_{\dot2}\right\rangle
 \right).
\]
All derivatives here act at the insertion, including on the products.
In units \(t g^4/(4\pi)^2\) the quartic contribution being subtracted is
\[
 -\frac{i}{12}\langle[V_a,V_b],
                  [V_b,\bar\lambda_{\dot1}]+i[V_a,\bar\lambda_{\dot2}]\rangle .
\]
In the [rank-four projection](bmhv-bb-g4-ordinary-rank-four-separated.md),
independent assignment of the three exterior vectors to this
polynomial gives \(1/3,-1/6,-1/6\) at the three listed color tuples.
The fixed ordinary \(3/2\) at \((1,1,2,2)\) would therefore become
\(7/6\). The other two fixed values \(-3/4,-3/4\) are marked targets
only, and the corresponding shifted marked targets are
\(-7/12,-7/12\). In particular the optional source subtraction cannot
be implemented by changing only a rigid antifield coefficient.

## Replay

Run in this directory with SymPy:

    python check-bb-nonlinear-source-change.py

The script checks the polynomial gauge cancellation with independent
first jets, the rigid variation on 108 color/polarization assignments,
the two fixed BMHV polarization receipts, and the quartic Euler shift
with all six assignments of distinct exterior-vector slots.
