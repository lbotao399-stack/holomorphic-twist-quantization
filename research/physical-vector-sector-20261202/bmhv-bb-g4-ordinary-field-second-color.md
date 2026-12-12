# Independent ordinary quartic field result at exterior colors 1212

Compute the physical Majorana BMHV one-loop Ward row of the
contracted \(bb\), with ordered exterior fields
\(\bar\lambda,V,V,V\), all at the same rank-four nonexceptional
kinematics and spin/polarizations as the
[separated first color probe](bmhv-bb-g4-ordinary-rank-four-separated.md).
Only the ordered exterior adjoint colors change, from
\((1,1,2,2)\) to \((1,2,1,2)\). No coefficient from the marked
calculation or the previous ordinary color probe is used in
computing the new ordinary diagrams.

## Independent graph sums

All 26 ordinary groups are recomputed, including nine nonzero
lower source sewings, six four-field bulk terms, and the combined
lower-valence bulk diagrams. Equal-color zeros and the joined
tree phase are recomputed for this assignment. Retain the 30
possible box channels, 25 triangle channels and 15 individually
labeled squared-subset logs without requiring any relations
among them. Before the final family sum 18 boxes, 23 triangles,
15 subset logs, and the scale log are nonzero in at least one
ordinary family; every one cancels. Of the grouped routed
numerators, 206 are checked to vanish at their doubled soft
denominator.

| Ordinary contribution | Pole | Explicit evanescent finite |
|---|---:|---:|
| Upper source terms | \(-8\) | \(-25/8\) |
| Lower source terms | \(12\) | \(1\) |
| Four-field bulk terms | \(0\) | \(0\) |
| Lower-valence bulk terms | \(-4\) | \(6\) |
| Sum | \(0\) | \(31/8\) |

These numbers use the signed source-engine normalization.
The pure-vector upper calculation independently gives pole
\(-8\): the 116 routed numerator reduction and the local
\(d\)-dimensional angular replay agree. The quartic tree
projection is \(2\), so this pole also passes the independent
ordinary relation to minus four times the tree projection.
The final barred finite remainder is \(-7/8\), so the signed
sum is \(3\). With the \(-1/4\) conversion to the literal
source used by the article, the result is **\(-3/4\)** in
units \(t g^4/(4\pi)^2\). The independently marked groups
are read only after the ordinary calculation and give the same
result. On this projection the [marked topology coefficients](bmhv-bb-g4-field-bose-trace-tensor.md)
are \(-3/2,\ 29/24,\ -11/24\) for cycles of length three,
four, and five.

The previous ordinary \((1,1,2,2)\) result remains \(3/2\).
This note computes one additional color assignment at the
same kinematic projection. The third faithful trace probe
\((1,2,2,1)\) still has only a marked result at this point.
The ordinary proof at arbitrary momenta, arbitrary polarizations,
or two open **input** colors is not supplied here.

## Replay

[Materialize](prepare-bmhv-g2-fields-replay.py) the pinned
script layout, enter `stage36/ch3_2_3_5` in the temporary
directory, and run in any order subject to generating each
upper family before its tagged reduction:

```sh
export OPENBLAS_NUM_THREADS=1
for f in vector source-minus bulk-plus bulk-minus; do
  python replay-bb-g4-ordinary-rank-four-upper.py --probe 1 --family "$f"
  python replay-bb-g4-ordinary-rank-four-sewings.py tag --probe 1 --upper "$f"
done
python replay-bb-g4-ordinary-rank-four-sewings.py lower --probe 1
python replay-bb-g4-ordinary-rank-four-sewings.py bulk-lower --probe 1
for i in 1 2 3; do
  python replay-bb-g4-ordinary-rank-four-sewings.py gluino --probe 1 --slot "$i"
  python replay-bb-g4-ordinary-rank-four-sewings.py transverse --probe 1 --slot "$i"
  for channel in Euler rigid; do
    python replay-bb-g4-ordinary-rank-four-sewings.py bulk --probe 1 --slot "$i" --channel "$channel"
  done
done
python assemble-bb-g4-ordinary-field-trace-probe.py --probe 1 --require-complete
```

[Exact grouped receipt with per-packet checksums](out/rank-four-separated/1212/compact-trace-receipt.json) ·
[Marked color projection from the independent tensor](out/rank-four-separated/marked-traces.json).
