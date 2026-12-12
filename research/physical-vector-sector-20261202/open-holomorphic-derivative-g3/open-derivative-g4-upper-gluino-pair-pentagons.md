# Two-gluino incoming ordinary pentagons at g⁴

Use the same fixed nonexceptional open SU(2) sample as the
[ordinary vector and rigid antifield pentagons](open-derivative-g4-rigid-antifield-pentagons.md).
The source is the relative derivative of two linear barred
curvatures, equivalent to the two-slot part of
`(∇_{+dot1} b)_A b_B − b_A (∇_{+dot1} b)_B`
in the normalization of that note. The loop source itself
has two internal vector sockets. Two ordinary gluino-gluon
vertices supply the two exterior Majorana slots, one of which
is sewn to a physical exterior vector by the ordinary linear
rigid curvature variation. The other exterior Majorana slot
is kept as the dotted gluino. The two remaining ordinary
vertices can be gluino-gluon or the Yang–Mills cubic.

All 11 sequences of four ordinary cubic vertices with at
least two gluino-gluon vertices are considered for each of
the three varied exterior vector slots, including type and
color nulls and both orientations. In the Wick engine the
external ordering is the surviving gluino, the varied
Majorana slot, and then the other exterior vectors in their
physical order. The color labels and projections are attached
to the same physical legs as their momenta. No extra
fixed-color exchange sign is inserted. As a direct calibration,
summing the two vector choices at g³ recovers both coefficients
in the corrected exact [earlier table](out/open-relative-g3-box-corrected-validated.json),
including the physically exchanged color and momentum.

| Varied exterior vector | Ordered routes | Nonzero barred monomials | Barred assignments | Full BMHV assignments |
|---|---:|---:|---:|---:|
| First | 12 | 2356 | 3456 | 4448 |
| Second | 12 | 2193 | 1792 | 2240 |
| Third | 12 | 2224 | 1792 | 2240 |

The **barred pole and the explicit hatted finite term are
both zero** on each route of each varied vector slot at this
probe. The pole was computed twice, using a direct
BMHV Taylor-angular expansion and using the ordinary
unexpanded barred numerator. For the former the hats
are evaluated in the full Majorana/Clifford rules
before the `d−4 = −2 epsilon` factor.
The orbit under reversal is tested directly on the raw
barred routes. Vanishing local pole and hat terms do not
imply vanishing finite barred amplitudes.

The independently integrated finite amplitudes are recorded
by varied vector slot in the
[scalar-master receipt](out/open-relative-g4-upper-gluino-pair-primitive-amplitudes.json).
The direct maximal box cuts use the one-denominator
decomposition of the full-rank pentagon and are checked
against the exact full tensor reduction separately for each
varied slot (180 ordered cuts altogether). The sum over the
three varied choices has 21 nonzero scalar box coefficients
and 24 nonzero scalar triangle coefficients. Adding the
ordinary vector and two rigid-antifield pentagon families
still leaves 21 boxes and 24 triangles. This is not a Ward
cancellation or a result for the renormalized differential.

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-gluino-pair-pentagons.py 4 /tmp/pair-wick.json --journal /tmp/pair-wick.jsonl --workers 8
python check-open-derivative-g4-ordinary-gluino-pair-amplitudes.py 4 /tmp/pair-wick.json /tmp/pair-amplitudes.json --journal /tmp/pair-amplitudes.jsonl --workers 7
```
