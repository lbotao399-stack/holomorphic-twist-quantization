# Ordinary BMHV vector hexagons: scalar-box sector at \(g^5\)

This calculation continues the fixed open-color SU(2) projection of
[the ordinary incoming five-cubic vector ring](open-derivative-g5-ordinary-vector-hexagons.md).
The source is \(-[(\nabla_{+\dot1}\widehat f)_A\widehat f_B-
\widehat f_A(\nabla_{+\dot1}\widehat f)_B]/4\), with
\(\widehat f_A=\bar f_{++,A}+2i\lambda_A^{\ddagger-}\) at unit rigid coefficient.
Multiply the signed curvature-source answer by \(-1/4\) for the literal
relative two-\(b\) operator. The other incoming and outgoing Ward diagrams
are not included. In particular, the box coefficients below are not a
nonlocal remainder of the complete one-loop differential.

## Four-cut calculation

For each four-denominator subset set \(q=\ell+r_0\), with \(r_0\) any
one of the cut shifts. On the two four-dimensional complex solutions,
\(2q\cdot(r_i-r_0)=-|r_i-r_0|^2\) for the three remaining cuts.
The three linear constraints fix the component of \(q\) in the span of
the shift differences. The condition \(q^2=0\) gives opposite values for
the remaining component. Evaluate the full numerator divided by the
uncut inverse propagators and average the two roots in exact rational
arithmetic. This computes the scalar-box coefficient. The box functions
at this Euclidean nonexceptional point have no poles, so the explicit
evanescent local term from the previous step is separate.

The full table contains **141 nonzero scalar-box coefficients**. The
480 unpinched hexagon cuts agree exactly, after summing in the scalar
basis, with 840 cuts of the affine-pinch pentagons. The coefficient key
is the lexicographically minimum six-tuple of pairwise squared distances
over all relabelings of a box; congruent Euclidean scalar integrals share
one key. A third calculation reduces the full dimensionally regulated
tensor integrals on journaled pentagons and checks each of their box
coefficients against those cuts. The compact receipt includes the number
of these exact comparisons (105 across 21 pentagons at publication)
and the exact signed coefficients in units
\(g^5/(4\pi)^2\).

## Checks beyond the box cut

The original raw slot Wick replay retained 15,552 color-surviving
contractions at exterior order \((1,3,2,4,0)\) (zero-based), reproducing
all 482 nonzero barred numerator monomials at that order. Every grouped
pentagon numerator also has an exact reflected partner: 84 polynomial
identities, with unchanged poles after reversing and shifting the loop
coordinate. This reduces the remaining tensor integrations from 168 to
84 without assuming that different box shapes are independent.

A direct finite-part calculation for one pinched pentagon uses Feynman
parameters without scalar reduction. With the usual \(\overline{\rm MS}\)
normalization and \(\mu^2=1\), the rank-eight tensor numerator yields a
\(\Gamma(-1+\epsilon)\) term, which has finite part
\(\Delta(\log\Delta-1)\) after the simplex shift. The lower centered
numerator moments use \(-\log\Delta\) at rank six and the convergent
gamma integral at lower ranks. The order-refinement receipt compares
this independently integrated finite part with the scalar-master
value. At the highest tested order the absolute deviation is
`1.82e-10` for the complex finite part and `4.14e-15` for the pole.
This is one sample, not an all-route finite result.

## Replay

Run the original hexagon replay **without** the optional raw Wick check
to reproduce the hash used in these journals. Run it separately with
the check to reproduce the Wick census.

    python replay-open-derivative-g5-ordinary-vector-hexagons.py out/hexagons.json
    python check-open-derivative-g5-ordinary-vector-pentagon-reflections.py out/hexagons.json out/reflections.json
    python replay-open-derivative-g5-ordinary-vector-hexagon-masters.py out/hexagons.json out/hexagon-masters.jsonl out/masters.json --workers 6 --limit 6 --verified-reflections out/reflections.json
    python check-open-derivative-g5-ordinary-vector-hexagon-boxes.py out/hexagons.json out/boxes.json --master-journal out/hexagon-masters.jsonl
    python check-open-derivative-g5-ordinary-vector-pentagon-parameter.py out/hexagons.json out/hexagon-masters.jsonl out/parameter-sample.json --orders 10 14 19

The scalar-box sector is complete for this topology and projection.
A complete regular finite sum, including lower scalar masters and
rational pieces, still requires the remaining journaled reductions.
