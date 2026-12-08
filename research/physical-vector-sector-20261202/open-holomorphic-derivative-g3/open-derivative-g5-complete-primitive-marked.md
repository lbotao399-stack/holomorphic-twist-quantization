# Complete terminal primitive marked contribution at one open-color g⁵ probe

The operator is the literal first relative derivative
`(∇_{+dot1} b)_A b_B − b_A (∇_{+dot1} b)_B`,
with `b_A = −(bar f_{++,A} + 2i λ_A^{‡−})/4` at unit rigid
coefficient. The exterior fields are a dotted gluino and four
barred vectors. The benchmark uses SU(2) input colors `(1,2)`
and exterior colors `(1,2,3,1,2)` in gluino-first order.
The Cartesian exterior projectors are
`(0,0,1,0), (1,0,0,1), (0,1,1,−1), (0,0,1,1), (1,1,1,−1)`.
The original nonexceptional transfer is `(−3,−2,−1,−4));
see the [mixed-triangle receipt](out/open-relative-g4-g5-marked-mixed.json)
for the individual momenta.

The [cycle census](open-derivative-g4-g5-marked-census.md)
has 157 ordered rows (77 nonempty before the color
projection). There are 490,820 color-surviving labeled
contractions and 57 rows with nonzero finite part.
The Cartesian Taylor-angular and denominator-first Dirichlet
computations give identical receipts on all 157 ordered
rows. The Wick engine is shared, so this comparison checks
the integrations, not independent derivations of all vertex
tensors. [Cycle reversal](open-derivative-marked-cycle-reversal.md)
pairs the ordered rows into 96 representatives; opposite
rows retain their individual half weights. Some ordered
pairs were also evaluated directly in both directions.
[Degree counting](open-derivative-g5-leading-degree.md)
shows the marked local residue in this channel cannot
depend on the exterior momenta; the projector and color
dependence remain. No twisted value enters.

| Cycle | Signed curvature-source partial derivative | Signed curvature-source connection |
|---|---:|---:|
| Bubble | 0 | 0 |
| Triangle | 0 | 29/2 + 25i/2 |
| Box | −2/3 + 4i/3 | −25/12 + 9i/2 |
| Pentagon | 45/8 + 19i/8 | 67/12 + 17i/4 |
| Hexagon | −53/16 − 19i/12 | 0 |

The signed curvature-source sum is `943/48 + 187i/8`.
The literal two-b source is −1/4 of that normalization.
Its complete **primitive marked** value for these exterior
colors and projectors is

```text
(−943/192 − 187i/32) g⁵/(4 pi)² .
```

Neither the fixed projections nor the primitive marked diagram
sum exhaust the renormalized off-shell `s1`. Ordinary source
partners, bulk Ward amplitudes, and counterterms are not
included here, and no result is asserted for other BV
exterior sectors. In particular the nonzero result must not
be used in place of an independent ordinary Ward computation.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-complete-marked.py 5 taylor out/open-relative-g5-complete-marked-taylor.json --leading-g5 --pair-reverse --workers 3
python replay-open-derivative-g4-complete-marked.py 5 simplex out/open-relative-g5-complete-marked-simplex.json --leading-g5 --pair-reverse --workers 3
python audit-open-derivative-g4-g5-marked-census.py 5 out/open-relative-g5-complete-marked-{taylor,simplex}.json
python check-open-derivative-g4-g5-marked-results.py 5
```

The two raw receipts are byte-identical (SHA-256
`eefeb36386afb4a83a36226251ae51f188fa85f77df30e4552b551f20f04331f`).
The [combined audit](out/open-relative-g5-complete-marked-verified.json)
preserves the complete ordered list and the polygon sums.
