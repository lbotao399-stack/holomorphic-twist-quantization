# Lower linear mixed incoming BMHV amplitudes at the alternate SU(2) colors

Use the literal relative insertion
`(nabla_{+ dot 1} b)_A b_B - b_A (nabla_{+ dot 1} b)_B`,
with `b_A = -(bar f_{++,A} + 2 i lambda_A^{ddagger -})/4`.
The input colors are `(2,3)`; the exterior colors are
`(1,1,1,2,2)`, at the same nonexceptional fixed kinematics and
polarizations as the [alternate pure-vector pass](open-derivative-g5-alternate-color-vector-complete.md).
This packet includes the linear incoming shifts to the
vector antifield and shifted antighost at lower topology,
not their upper topology or the remaining Ward insertions.

All 7,648 candidates are accounted for, including 616 species-allowed
jobs, with 570 nonzero ordered word placements. Integer replay
checks 1,422 routed numerator records for loop reversal, rank,
and soft behavior, and 838 grouped records. The canonical
doubled-line grouping gives 141 shifted-antighost and 171
vector-antifield integrands, using 172 shared scalar geometries.
Their polynomials were generated at the alternate colors, not
obtained by multiplying the original benchmark by a tree color ratio.
The Cartesian UV check gives zero pole and satisfies the doubled-line
soft constraint in every canonical group. The hatted part is absent
by the same degree/soft criterion as the [original lower pass](open-derivative-g5-mixed-complete-finite.md).

All values are in literal two-b normalization, in units
`g^5/(4 pi)^2`. The scale logarithm vanishes.

| Incoming lower family | Pole coefficient | Finite coefficient |
| --- | ---: | ---: |
| Shifted antighost | 0 | 1.662863381962 - 1.692467583928 i |
| Vector antifield | 0 | -1.444006640789 - 0.573928180436 i |
| Sum | 0 | 0.218856741173 - 2.266395764364 i |

The last two scalar-mesh orders, 29 and 35, differ by less than
`2e-12` in each family. An independent direct doubled-simplex
integration, with no scalar-master reduction, agrees at mesh 21
to within `4.34e-8` and `3.16e-8` respectively. The exact master
coefficients are available [here](g5-alt-mixed-lower-masters.json);
see the [numeric receipt](g5-alt-mixed-lower-numeric.json) and the
[integer replay receipt](g5-alt-mixed-lower-int-audit.json).
The complete bare mixed amplitude and finite Ward assembly
remain separate.

## Replay

In the replay directory, set the color flag on the lower enumerator
and keep separate journals for this probe. The flag is included in
the raw journal signature.

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g5-ordinary-mixed-lower-color-local.py 5 \
  g5-alt-mixed-lower.json --colors 2 3 1 1 1 2 2 --journal g5-alt-mixed-lower.jsonl
python check-open-derivative-g5-mixed-lower-integer.py g5-alt-mixed-lower.json \
  g5-alt-mixed-lower-int-audit.json g5-alt-mixed-lower-polys.json
python group-open-derivative-g5-mixed-upper-integer.py \
  g5-alt-mixed-lower-polys.json g5-alt-mixed-lower-pinches.json
python check-open-derivative-g5-mixed-grouped-uv.py \
  g5-alt-mixed-lower-pinches.json g5-alt-mixed-lower-uv.json
python integrate-open-derivative-g5-mixed-upper-grouped.py g5-alt-mixed-lower-pinches.json \
  g5-alt-mixed-lower-masters.json g5-alt-mixed-lower-masters.jsonl
python evaluate-open-derivative-g5-alternate-mixed.py \
  g5-alt-mixed-lower-masters.json g5-alt-mixed-lower-uv.json g5-alt-mixed-lower-numeric.json
```

Use `integrate-open-derivative-g5-mixed-lower-direct.py` with
`--channel antighost` and `--channel vector-antifield` for the two
independent numerical checks. Their receipts can be passed to the
last command via `--direct`.
