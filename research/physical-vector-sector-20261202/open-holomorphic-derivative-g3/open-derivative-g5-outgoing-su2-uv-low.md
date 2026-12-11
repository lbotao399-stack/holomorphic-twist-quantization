# Direct outgoing BMHV residues at open SU(2) color: two and three internal lines

The insertion is `(∇_{+dot1}b)_A b_B − b_A(∇_{+dot1}b)_B`, with
`b_A = −(bar f_{++,A} + 2 i lambda_A^{‡−})/4` as in the fixed-color
closure. The interaction vertices are those of the
ordinary gauge/ghost and rigid outgoing partners; the contribution of an
outgoing partner enters the Ward expression with a minus sign. External
momenta and polarizations are unchanged from the fixed-color closure. The
two input colors and all five exterior colors are retained.

For each oriented Wick assignment we first prune only if its maximum
loop degree is below the logarithmic threshold. A Majorana numerator or
an internal derivative supplies at most one loop component, whereas an
external derivative cannot supply one. The barred Taylor coefficient and
the explicit hatted coefficient are then accumulated separately against
the integer SU(2) color tensor. The calculation chooses 15 independent
color evaluations for the antisymmetric insertion. It does not sum an
omitted physical exterior color. The local explicit evanescent finite
entry is obtained with the factor `−2` from `d − 4 = −2 epsilon`;
this is distinct from the finite barred contribution.

All 12 species-allowed words with two or three original internal lines
(10 rigid and two gauge) were computed: 360 complex pole/evanescent
coordinates, of which 193 are nonzero. At the historical color
`(1,2,1,2,3,1,2)`, all 24 entries agree exactly with the older
per-route calculations. The following sums are in literal
`g^5/(4 pi)^2` units; the sign from putting the outgoing term on the
opposite side of the Ward comparison has not yet been applied.

| Partner restricted to two or three internal lines | Pole coefficient | Explicit hatted finite |
| --- | ---: | ---: |
| Rigid | `3/4 + 15i/8` | `−3/4 − 3i/4` |
| Gauge/ghost | `−1/2 − i/2` | `1/4 + i/4` |

Two nonzero words were recomputed with canonical dummy-index
contraction at all 15 color points (60 complex entries). Separately, the
unshared scalar Wick implementation with denominator-first integration
and angular replay recomputed the same words at two color points other
than the historical reference (eight further exact entries). The
denominator-first calculation also verifies the corresponding angular
coefficient before summing routes.

This closes only the stated outgoing ultraviolet and explicit
evanescent packet. No finite barred master reduction or full ordinary
Ward cancellation at all colors is asserted. The four-, five-, and
six-line outgoing packets are replayed separately. Nor does this
determine the full off-shell BV differential.

Reproduction commands, where `out` contains the earlier fixed-color
receipts and the antisymmetric basis:

```sh
OPENBLAS_NUM_THREADS=1 python replay-open-derivative-g5-outgoing-su2-uv.py \
  out/su2-antisymmetric-g5-color-basis.json out out/g5-outgoing-su2-uv-n2-n3.json \
  --journal out/g5-outgoing-su2-uv-n2-n3.jsonl --count 2 --count 3 --parts 1
OPENBLAS_NUM_THREADS=1 python verify-open-derivative-g5-outgoing-su2-uv.py \
  out/g5-outgoing-su2-uv-n2-n3.json out/g5-outgoing-su2-uv-n2-n3-controls.json
```
