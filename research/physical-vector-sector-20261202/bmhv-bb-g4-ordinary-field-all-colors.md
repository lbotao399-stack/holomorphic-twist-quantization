# Ordinary quartic field Ward comparison in the full exterior-color basis

Use the one-rigid-ghost, dotted-gluino/three-vector component of the
contracted \(bb\) insertion in physical Majorana BMHV. This is the
same off-shell Cartesian projection as the
[separated rank-four comparison](bmhv-bb-g4-ordinary-rank-four-separated.md)
and its [second exterior-color probe](bmhv-bb-g4-ordinary-field-second-color.md).
All momenta, polarizations and the gluino component are kept fixed,
including nonzero transfer into the composite. Only the third
exterior-color assignment \((1,2,2,1)\) is new here. Source partners,
nonlinear lower terms, and both four-field and lower-valence bulk
loops are evaluated separately at those colors.

## Fixed projection

Write \(C,D,E,G\) for the exterior adjoint indices in the order of
the gluino and three vectors. For these connected color networks,
the three orderings \(\operatorname{tr}_{\rm ad}(CDEG)\),
\(\operatorname{tr}_{\rm ad}(CDGE)\),
\(\operatorname{tr}_{\rm ad}(CEDG)\) span the color tensor.
This follows by resolving quartic vertices into pairs of structure
constants, absorbing tree branches as nested commutators on the
one-cycle core, and using cyclicity and transpose reversal.
The three rows \((1122),(1212),(1221)\) evaluate those words by
\[
  \begin{pmatrix}1&1&0\\0&1&1\\1&0&1\end{pmatrix}.
\]
The matrix is computed with the adjoint matrices, not fit to the
marked result. Its determinant is \(2\). After computing every probe
independently, invert the matrix to obtain the three ordinary trace
coefficients. This only completes the exterior-color dependence;
the ordinary calculation does not thereby establish arbitrary
momenta or polarizations. The [marked local tensor](bmhv-bb-g4-field-bose-trace-tensor.md)
has unrestricted exterior color and physical polarization.

## Third independent comparison and trace result

The new \(1221\) computation has 26 independently reduced ordinary
groups and 206 explicit doubled-route soft checks. The pure-vector
upper pole in the signed source normalization is \(-8\) in both
the routed and full-dimensional local replays; the independent tree
projection is \(2\). The new complete ordinary poles, barred finite
terms, and explicit evanescent finite terms are \((0,-7/8,31/8)\).
Thus the coefficient of the literal \(bb\), including the \(-1/4\)
operator conversion, is \(-3/4\) in units \(t g^4/(4\pi)^2\).
The separately projected marked diagrams agree after the ordinary
sum has been taken.

The grouped ordinary coefficients were also inverted as polynomials
in the independent nonlocal labels, before adding the ordinary
families. Across the trace basis there are 27 box labels, 25 triangle
labels, 15 subset logarithms and the subtraction-scale logarithm.
Each of their complex rational coefficients cancels in each trace.
The local remainder in literal \(bb\) units is:

| Adjoint trace | Pole | Barred finite | Explicit evanescent finite | Sum |
|---|---:|---:|---:|---:|
| \(CDEG\) | 0 | \(-7/32\) | \(31/32\) | \(3/4\) |
| \(CDGE\) | 0 | \(-7/32\) | \(31/32\) | \(3/4\) |
| \(CEDG\) | 0 | \(7/16\) | \(-31/16\) | \(-3/2\) |

These are independent ordinary color coefficients at the specified
momentum and polarization projection, not projections of an assumed
local answer. The [trace-basis receipt](out/rank-four-separated/ordinary-field-trace-complete.json)
includes the separate nonlocal polynomials of each ordinary family.

## Replay

[Materialize the pinned scripts](prepare-bmhv-g2-fields-replay.py).
Follow the second probe's [replay](bmhv-bb-g4-ordinary-field-second-color.md#replay)
substituting `--probe 2` for `--probe 1`. For efficiency the
upper barred Wick numerators can be reduced in the tagged basis
while the independent local angular calculation is running:
first pass `--stage raw` to the upper driver, then evaluate
`--stage hat` and run the tagging command. An untagged finite
reduction is optional. With all three compact receipts in place, run:

```sh
OPENBLAS_NUM_THREADS=1 python combine-bb-g4-ordinary-field-traces.py
```

The three original receipts are
[1122](out/rank-four-separated/compact-trace-receipt.json),
[1212](out/rank-four-separated/1212/compact-trace-receipt.json), and
[1221](out/rank-four-separated/1221/compact-trace-receipt.json).
