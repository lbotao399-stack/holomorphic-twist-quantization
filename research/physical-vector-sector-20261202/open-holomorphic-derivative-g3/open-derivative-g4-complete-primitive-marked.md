# Complete primitive marked contribution at one open-color g⁴ probe

The insertion is the literal relative derivative
`(∇_{+dot1} b)_A b_B - b_A (∇_{+dot1} b)_B`,
with `b_A = -(bar f_{++,A} + 2i λ_A^{‡-})/4` at unit rigid
coefficient. The external fields are one dotted gluino and
three barred vectors. This uses the same fixed nonexceptional
SU(2) probe as the [mixed-triangle replay](open-derivative-g4-g5-marked-mixed.md):
input colors `(1,2)`, exterior colors `(1,2,3,3)`, exterior
momenta `(1,0,2,0), (0,1,0,1), (1,-1,1,0), (0,1,0,2)`, and
projectors `(0,0,1,0), (1,0,0,1), (0,1,1,-1), (0,0,1,1)`
in the Cartesian engine basis. The insertion transfer is
`(-2,-1,-3,-3)`. No twisted value enters the calculation.

All 65 ordered source and vertex rows in the
[typed census](open-derivative-g4-g5-marked-census.md) have
now been evaluated. Forty have admissible typed paths; 22,372
labeled contractions survive the SU(2) color test. Both loop
orientations and both locations of the derivative insertion
are included in the ordered receipts. Cartesian large-loop
Taylor expansion and denominator-first shifted Dirichlet moments
agree on **every** row, not just their sum. In the marked
calculation the one-hat sector supplies the finite UV residue,
and the zero-hat coefficient is zero on every row.

| Cycle | Signed curvature-source partial derivative | Signed curvature-source connection |
|---|---:|---:|
| Bubble | 0 | 4 - 4i |
| Triangle | -13/3 + 25i/3 | 181/12 + 49i/4 |
| Box | 9/4 - 41i/12 | 31/8 + 61i/24 |
| Pentagon | -11/12 + 7i/12 | 0 |

The sum in the signed curvature normalization is
`479/24 + 391i/24`. Multiplying by `-1/4` to convert
to the literal two-b operator, the complete **primitive
marked** value at this probe is

```text
(-479/96 - 391i/96) g⁴/(4 pi)² .
```

This is not the renormalized off-shell `s1`. The ordinary
source partners, bulk Ward terms, and input/action/output
counterterms at this projection require their own computations;
a fixed color, spin, and kinematics cannot determine the
general tensor. Other external BV sectors are not covered.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-complete-marked.py 4 taylor out/open-relative-g4-complete-marked-taylor.json
python replay-open-derivative-g4-complete-marked.py 4 simplex out/open-relative-g4-complete-marked-simplex.json
python audit-open-derivative-g4-g5-marked-census.py 4 out/open-relative-g4-complete-marked-{taylor,simplex}.json
python check-open-derivative-g4-g5-marked-results.py 4
```

The two raw receipts are byte-identical (SHA-256
`51e43b9f12563372a86badcffbcb9b89cb15689beff30b3283dec1355d955df4`).
The [combined audit](out/open-relative-g4-complete-marked-verified.json)
preserves every ordered row and the cycle sums. Redirect a replay
to a dedicated log in the working directory to keep completed
rows. If stopped, append `--resume-log PATH` using a log from
the identical coupling, engine, and probe, with stdout redirected
to a different file.
