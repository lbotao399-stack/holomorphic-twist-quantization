# Independent ordinary bulk completion of the mixed four-field probe

This calculation tests the one-rigid-ghost part of the physical, untwisted
Majorana BMHV Ward row of contracted \(bb\). The exterior order is
\(c^C,\lambda^{\ddagger-,D},V^E,V^G\). The finite coefficient of
\(t g^4/(4\pi)^2\) is **zero on the specified off-shell SU(2) probe**,
independently of the marked calculation. This is not an all-polarization
ordinary Ward calculation, nor does it close other antifield components
or the full one-loop operator.

## The probe and diagrams

Use colors \((1,2,1,2)\), momenta
\((1,0,2,0),(0,1,0,0),(1,-1,1,0),(0,1,0,4)\), and vector polarizations
\(e_0,e_1\). All four momenta are incoming and nonexceptional. The
composite receives their nonzero sum in the source convention; at each
bulk loop the joined momentum is minus the sum of the other bulk
momenta, so there is no transfer at the bulk loop itself.

For the classical tree, differentiate either the two-curvature piece or
the curvature-times-minus-antifield piece of
\[
   \sum_A b_A b_A,\qquad
   b_A=-\frac14(\bar f_{++,A}+2it\lambda_A^{\ddagger-}).
\]
The replay carries through the same source normalization as the upper
and lower source calculations. It evaluates the tree derivative by
summing labeled contractions of each linear and quadratic curvature
monomial, with actual momenta, open exterior colors and polarizations.
The joined vector-antifield bracket has the minus action sign; the
joined gluino bracket has the plus sign. The code reproduces the
previous independent cubic mixed bulk sum, including its pole,
finite nonlocal terms and explicit evanescent term, before the quartic
comparison.

| Spectators on the tree | Field on the loop joined to the tree | Loop vertex supplying exterior antifield(s) |
|---|---|---|
| Minus antifield alone, or minus antifield and a vector | Vector antifield | Gauge variation of the vector |
| One or both vectors | Gluino | Gauge variation of the gluino |
| One or both vectors | Vector antifield | Gauge variation of the vector, with rigid curvature or gauge-gluino antifield vertex and quadratic ghost–gluino mixing |

The ordinary gauge ghost cannot be a tree spectator. A source with two
minus antifields is of second rigid-ghost degree and does not enter this
row. A tree with three spectators would leave a two-field loop; the
possible curvature-squared quartic tree has three vector spectators,
which the exterior packet cannot supply. The nonlinear curvature tree
requires two vector entries before differentiation and gives just the
two-spectator rows in the table. The nonlinear tree with the minus
antifield and the second vector as spectators vanishes on the chosen
color assignment. This construction includes both cubic and quartic
ordinary interaction vertices at the loop, with the exterior antifield
vertex fixing the cyclic start.

There are 436 local and 292 barred color-weighted Wick attachments,
with 140 and 116 projected-versus-full numerator replays, respectively.
Exact reduction visits 30 routed entries across the nonzero sewings.
The doubled routes retained after Wick contraction have a vanishing
numerator at the coincident soft point. For each sewing the UV pole from
the full-dimensional local Taylor calculation equals the pole from the
routed barred reduction.

## Cancellation

Only two nonlinear-tree sewings have nonzero individual poles or
explicit evanescent finite terms. The two (pole, evanescent) pairs are
\((1,-1/2)\) and \((-1,1/2)\) in signed engine units. The bulk sum
therefore carries neither a pole nor an explicit evanescent finite
remainder. Its barred finite part cancels the six endpoint scalar
boxes, fifteen scalar triangles, and eleven logarithms left by the
ordinary upper-plus-lower source sum, with no residual rational term.
There is no numerical evaluation of scalar integrals in this
cancellation. The direct marked tensor is read only **after** the
ordinary diagrams have been assembled and agrees on this probe.

See the [ordinary lower-source subtotal](bmhv-bb-g4-ordinary-mixed-ghost-antifield-lower.md),
the [independent marked tensor](bmhv-bb-g4-marked-mixed-ghost-antifield.md),
and the [exact ordinary bulk receipt](out/g4-mixed-ordinary-upper/complete-bulk.json).

## Replay

Prepare a fresh calculation directory using
[the replay materializer](prepare-bmhv-g2-fields-replay.py), then enter its
`stage36/ch3_2_3_5` directory and run:

```sh
OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-mixed-ghost-antifield-bulk.py --calibrate
OPENBLAS_NUM_THREADS=1 python check-bb-g4-ordinary-mixed-ghost-antifield-bulk.py \
  --output out/g4-mixed-bulk-reproduced
cmp out/g4-mixed-bulk-reproduced/complete-bulk.json \
    out/g4-mixed-ordinary-upper/complete-bulk.json
```

The exact bulk receipt SHA-256 is
`171a7af141262107527d607800d191257bd18666ac79ef98cce9e89b02acfc8f`.
