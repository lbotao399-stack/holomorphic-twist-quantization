# Ordinary gauge outgoing amplitude at the open-color g⁴ probe

This packet is the ordinary gauge variation of the relative holomorphic covariant derivative of two BV-completed `b` insertions, at the same fixed open-color SU(2) projection as the [rigid outgoing amplitude](open-derivative-g4-ordinary-outgoing-rigid.md). It is calculated directly in untwisted Majorana DR–BMHV. It is not the separate bulk Ward amplitude.

The source varies both open color slots, retaining the partial derivative and holomorphic connection in the operator. The source terms are selected by both valence and coupling order. The ordinary words include one order-zero rigid mixing vertex at every admissible placement. Each nonzero loop has one doubled massless denominator. The grouped barred numerator vanishes at the doubled-line soft point, and the rank-zero-hat part of the explicit hatted numerator passes the same check. A term with positive hat rank already vanishes there. This rules out the doubled-line soft pole in the grouped amplitude.

## Verification

The earlier cubic gauge outgoing amplitude is reproduced, including its barred finite and explicit hatted terms. The independent shifted-simplex formula and the Cartesian Wick–Taylor formula agree route by route for the local residues. Finite scalar reductions are checked by differentiating the maximal triangle and box cuts at the repeated propagator, and by independent parameter-space quadrature of representative original integrals. Exchanging two noncommuting external vectors, with their colors and momenta, leaves the amplitude unchanged.

The 64 grouped routes have 2, 3 and 4 distinct denominators in 2, 18 and 44 cases, respectively. There are 64 exact word/route residue checks and 88 checks of exterior-index contraction against the full Wick tensor. All 18 differentiated triangle cuts and 44 differentiated box cuts agree with the scalar-master reduction, for both orders of the exterior vectors. The six independent [finite quadrature checks](open-derivative-g4-ordinary-outgoing-gauge-quadrature.json) agree within an absolute difference of `6e-12`.

## Result

The [exact gauge amplitude and partial Ward combination](open-derivative-g4-ordinary-outgoing-gauge.json) give the outgoing gauge pole `5 + 3i` and the explicit hatted finite contribution `-223/96 - 113i/96` in units of `g^4/(4π)^2`, before subtracting this outgoing amplitude. After the subtraction, four more box coefficients and eight more triangle coefficients vanish. The ordinary incoming-minus-outgoing combination retains **2 box and 6 triangle** coefficients. Its pole and explicit hatted finite part in the same signed source convention are `6 + 10i` and `837/160 + 329i/480`. To use the original relative two-`b` operator, multiply by `-1/4`. The two surviving box coefficients are `(9013 + 4969i)/80` for `box_3_5_10_6_17_5` and `(144421 + 2983593i)/10000` for `box_3_5_6_14_5_17`. These give independent targets for the complete bulk calculation, not inputs for the missing diagrams. The full Ward sum and renormalized `s_1` remain open.

## Replay

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-outgoing-gauge.py 3 out/gauge3-control.json \
    --calibrate out/open-relative-g3-outgoing-generic-probe-amplitudes.json
python replay-open-derivative-g4-ordinary-outgoing-gauge.py 4 out/gauge4.json
python replay-open-derivative-g4-ordinary-outgoing-gauge.py 4 out/gauge4-exchanged.json --flip
python combine-open-derivative-g4-ordinary-outgoing-gauge.py \
    open-derivative-g4-ordinary-outgoing-rigid.json out/gauge4.json out/gauge4-exchanged.json out/gauge4-partial-ward.json
python check-open-derivative-g4-ordinary-outgoing-gauge.py \
    out/gauge4.json out/gauge4.wick.jsonl out/gauge4-quadrature.json
```
