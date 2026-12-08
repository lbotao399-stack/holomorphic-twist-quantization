# Ordinary relative-derivative g³ source: added barred finite terms

This extends the [independent exact box cancellation](open-derivative-g3-ordinary-box-census.md)
at the same nonexceptional noncommuting SU(2) configuration.
The added linear incoming source variations are evaluated with the
full unexpanded Cartesian barred numerators, not by inferring their
lower masters from the Ward identity. The vector-label exchange
permutes the actual exterior colors; it does not multiply by the
old contracted-color exchange factor a second time.

The result uses the signed completed-curvature engine units
g³/(4 pi)² with unit rigid coefficient. Multiply by -1/4 for
the literal relative two-b source. The barred finite entries
below include the continued angular averages but exclude
explicit hatted numerators.

| Incoming term after linear tree variation | Routed groups | Pole | Barred finite at mu²=1 |
|---|---:|---:|---:|
| Two gluinos, one varied by the linear curvature map | 8 | 0 | 0.5406508753 - 0.1022357653i |
| Plus gluino antifield, linear Euler map | 10 | 0 | -6.4707383482 - 0.6793766646i |
| Vector antifield, linear Euler map | 12 | 0 | 23.4008382946 - 4.4664662850i |
| Shifted antighost, linear gauge-fixing map | 12 | 0 | -6.2744705224 - 3.8282017464i |
| Gauge gluino antifield, either spin component | 0 | 0 | 0 |

The ordered Wick records are combined only at identical routed
denominator multisets, retaining doubled denominators. The 42
nonzero grouped poles agree exactly between scalar-master
and direct shifted-parameter reduction. For finite parts
the independent simplex quadratures agree with scalar-master
evaluation to 4.7e-14 or better. Each four-distinct-route group
is separately checked against a maximal residue; the summed
box coefficient in each family reproduces the previous box table.
The two gauge-gluino-antifield candidates have no nonzero barred
primitive contribution in this test.

## Partial Ward combination

Add the independently integrated incoming three-vector and linear
minus-antifield terms, then subtract both outgoing insertions.
The summed upper **barred** subset has pole 151/3 - 27i/2.
Every scalar box vanishes, as do three of the previously nonzero
triangle coefficients. Exactly three simple triangle masters
remain (the labels are the ordered canonical squared route differences):

| Triangle | Coefficient |
|---|---:|
| (6,10,26) | (219846 - 262222i)/1715 |
| (6,20,26) | 403/10 - 1027i/120 |
| (6,6,20) | 213/2 - 32i |

The complete barred subtotal, including its rational and logarithmic
terms, is in the [summary](out/open-relative-g3-additional-upper/summary.json).
The missing terms are not assigned by subtraction: the nonlinear
tree variation of the separately integrated lower antifield source,
and the ordinary one-loop bulk bracket, must still be evaluated on
the same source and routed momenta. Explicit hatted terms of the
added linear source rows are also not included here. This is a
fixed-probe partial amplitude, not the full finite differential.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
mkdir -p /tmp/open-upper
for row in gluino-pair bulk-plus vector-antifield antighost gauge-plus gauge-minus
do
  python replay-open-derivative-g3-additional-upper.py "$row" "/tmp/open-upper/$row.json" \
    --amplitudes "/tmp/open-upper/$row-amplitudes.json"
done
python check-open-derivative-g3-additional-upper.py /tmp/open-upper /tmp/open-upper/summary.json
```
