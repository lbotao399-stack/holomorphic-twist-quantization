# Complete finite linear pure-vector incoming packet at \(g^5\)

The ordinary one-loop BMHV graphs for the **linear pure-vector
incoming replacement** in the relative open-color two-\(b\) source
have now been reduced through the finite term at the fixed SU(2)
projection of the [hexagon calculation](open-derivative-g5-ordinary-vector-hexagons.md).
The source is
\[
(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,
\qquad b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}).
\]
The external channel is one physical gluino and four physical vector fields.
The gluino comes from the linear ordinary sewing; the incoming source
loop in this packet has vector propagators. The vector-antifield, shifted
antighost, nonlinear incoming replacements, outgoing terms, and bulk
terms are **not** in this packet.

For the literal relative two-\(b\) source and units \(g^5/(4\pi)^2\),
the pole is \(7/(3\epsilon)\); the scale logarithm has coefficient \(7/3\).
The explicit hatted components contribute the local finite term
\(293/480\). The **total** finite coefficient including this term, at
\(\mu^2=1\) in the squared momentum units of the probe, is numerically
\(-6.18433648+3.59483773i\). The numerical value is only a presentation
of the [exact Laurent coefficients](open-derivative-g5-ordinary-vector-complete-receipt.json),
which are given in signed curvature-source units. Multiply each by
\(-1/4\) for the literal source. Scalar box and triangle conventions are
the dimension-zero-in-regulator simplex integrals in the
[hexagon finite note](open-derivative-g5-ordinary-vector-hexagon-finite.md).

## Lower-topology verification

The lower numerator packet has 792 nonzero oriented word-route entries.
After summing numerators at identical translated shift sets, there are
10 bubbles, 108 triangles, 234 boxes, and 168 pentagons. All these sets
are affinely independent at the fixed probe; reflection reduces the
520 sets to 265 independent integrations. Each result was checked
against the original barred UV residue and its scale logarithm.
All 402 box/pentagon shift sets, counting the reflected partners, have
an independent box-cut comparison as well. The separate direct
parameter check integrates one lower box and one lower pentagon
numerator without tensor reduction. The finite terms agree to absolute
deviations of \(1.66\times10^{-13}\) and \(7.23\times10^{-12}\), respectively
([parameter receipt](open-derivative-g5-ordinary-vector-lower-parameter-receipt.json)).

Both the lower packet and the hexagon packet have coefficients
for all of the same 141 boxes and 81 triangles. **None** of those
coefficients vanishes when the two packets are added. Locality of the
full supercharge cannot be inferred from this incomplete Ward sum.
No twisted amplitude or expected Ward coefficient is used as an input.

## Replay

Generate the raw lower packet with the
[local replay](open-derivative-g5-ordinary-vector-lower-local.md) and
the hexagon master table with the
[hexagon finite replay](open-derivative-g5-ordinary-vector-hexagon-finite.md),
then run:

    python reduce-open-derivative-g5-ordinary-vector-lower.py out/local.json out/lower-masters.json --journal out/lower-masters.jsonl
    python check-open-derivative-g5-ordinary-vector-lower-parameter.py out/local.json out/lower-masters.jsonl out/lower-parameter.json
    python combine-open-derivative-g5-ordinary-vector.py out/lower-masters.json out/masters.json open-derivative-g5-ordinary-vector-hexagon-finite-receipt.json out/complete-vector.json
    python sample-open-derivative-g5-vector-hexagon-total.py out/complete-vector.json out/numeric.json

The aggregation step factors all positive integer bubble logarithms
before writing the table. The use of Euclidean invariants and
generic nonzero transfer here does not constitute a general
external-momentum or unprojected BV result.
