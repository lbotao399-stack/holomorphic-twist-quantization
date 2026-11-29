# Independent review of the off-shell auxiliary two-loop coefficient

Reviewer: the `q3_original_dr` agent, separate from the author of
`auxiliary_two_loop.py`.  This is an internal mathematical and executable
review, not external peer review.

**Result:** no error was found in the declared massless, pure
\(y^2\bar y^2\), \(F_i,\bar F^j\) two-loop coefficient, its complete
proper scalar pole subtraction, or its specified finite quadratic
restoration insertion.  This does not establish complete multiplet
restoration or a full \(Q_2\).

## 1. Original graph completeness and normalization

The two external auxiliary fields require one original
\(F\phi\phi\) and one original
\(\bar F\bar\phi\bar\phi\) vertex.  At the specified coupling degree,
the two remaining vertices comprise one holomorphic and one
antiholomorphic cubic interaction.  I regenerated compatible pairings of
all original slots for all four possibilities:

| Additional vertices | Original labelled pairings |
| --- | ---: |
| Auxiliary / auxiliary | 24 |
| Auxiliary / fermion | 0 |
| Fermion / auxiliary | 0 |
| Fermion / fermion | 18 |

The two mixed pools have an unmatched auxiliary field and give no graph.
The 24 auxiliary graphs split into four disconnected, four reducible,
and sixteen one-particle-irreducible graphs.  Each of the latter contains
an actual auxiliary/scalar subloop.  Its auxiliary propagator is \(-1\),
and its single scalar denominator gives a shifted massless tadpole, so
the subloop is scaleless.  No auxiliary field is eliminated.

The 18 fermion graphs split into six disconnected, four reducible, and
eight one-particle-irreducible graphs.  The surviving graphs are precisely
the original scalar self-energy inserted on either scalar line of the
one-loop auxiliary bubble.  The auxiliary bubble has Wick factor
\((1/2)^2\,2=1/2\); the two possible lines give a factor two.  Thus its
coefficient is exactly the original one-loop scalar self-energy, with
the unreduced flavour factor

\[
\sum_{m,n,k,p,q}
y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}.
\]

The finite independent \(F\phi\phi\) vertex is fixed to zero in the
declared prescription.  A separate original-slot enumeration also
confirms that its one-loop pure-superpotential one-particle-irreducible
graph census is empty.  This graph statement does not remove the
freedom to choose a homogeneous finite vertex normalization.

## 2. Full hatted inner momentum

The original mixed scalar self-energy from the independently calculated
one-loop packet is, before its scalar bubble factor,

\[
-\frac{3-\epsilon}{2(3-2\epsilon)}\bar k^2
-\frac{1}{3-2\epsilon}\hat k^2
=-\frac{3-\epsilon}{2(3-2\epsilon)}k^2
+\frac{1-\epsilon}{2(3-2\epsilon)}\hat k^2.
\]

The inserted momentum \(k\) is integrated over the full continued
dimension.  I independently derived the hatted tensor integral by
contracting the metric and momentum terms of the complete rank-two
bubble from the three-loop source calculation.  Relative to the scalar
bubble with first propagator power \(1+r\epsilon\), the ratio is

\[
\frac{\epsilon\left[
 -(1-\epsilon)
 +(r+1)(1-(r+1)\epsilon)\hat p^2/p^2
 \right]}
 {(1+r\epsilon)(2-(r+2)\epsilon)}.
\]

This agrees identically with the target's independent Feynman-parameter
calculation.  The strict inner counterterm has numerator
\((\bar k^2/2+\hat k^2/3)/\epsilon\); the declared finite quadratic
restoration has numerator \(\bar k^2/6\).  Retaining these two complete
numerators reproduces both of the target's insertion factors.

## 3. Independent exact integration

I expanded the literal sequential one-loop Gamma-function product,
using a separate formal \(\log\Gamma\) calculation.  The review does
not use `stage29/nested_forests.py` to obtain its Laurent coefficients.
All raw, proper-subtracted, and restored coefficients through epsilon
degree zero agree with the target.

After the stated finite restoration, in units
\(y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}/(16\pi^2)^2\), the poles are

\[
\boxed{\frac{1}{4\epsilon^2}-\frac{1}{8\epsilon}}.
\]

Its complete finite coefficient at unrestricted continued momentum is

\[
-\frac14\log^2\frac{p^2}{\mu^2}
-\frac{\hat p^2}{12p^2}\log\frac{p^2}{\mu^2}
+\frac32\log\frac{p^2}{\mu^2}
+\frac{\hat p^2}{72p^2}-\frac{45}{16}.
\]

Both poles are independent of the momentum scale and of
\(\hat p^2/p^2\), as required for a local auxiliary counterterm.
Replacing the inner momentum by its barred part would change the
simple pole; it is not an admissible shortcut in this calculation.

## 4. Reproduction and scope

```bash
python stage30/auxiliary_two_loop.py --check
python stage30/q3_auxiliary_review.py --check
```

The author calculation passed all 137 checks.  The separate review
regenerates all 42 original slot pairings, checks the previously empty
vertex pool, and independently checks the full tensor ratio, Gamma
products, nine Laurent coefficients, and locality.  It preserves the
author's qualification: the specified quadratic restoration has been
inserted, while the complete interaction-vertex and multiplet
restoration, other coupling monomials, composite source Ward identity,
and physical supercharge identification remain separate obligations.
