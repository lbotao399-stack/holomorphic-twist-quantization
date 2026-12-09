# Ordinary rigid outgoing amplitude at the open-color g⁴ probe

The source is the rigid outgoing variation of the open-color relative holomorphic covariant derivative of two BV-completed `b` insertions, in the same signed completed-curvature convention as the [cubic outgoing calculation](open-derivative-g3-outgoing-generic-probe.md). The insertion and all four exterior assignments use the [fixed SU(2) Cartesian probe](open-derivative-g4-complete-primitive-marked.md) of the independent marked calculation. No twisted answer or Ward cancellation enters the evaluation.

The outgoing source term supplies at least one power of the coupling. At order four we enumerate all allowed ordinary words of remaining coupling order at most three, including cubic and quartic Yang–Mills, gluino–gluon and ghost–gluon vertices. The source terms are selected by both order and number of slots. Both ring orientations are included. The calculation here is the rigid part only: it does not contain the separate gauge-variation insertion with its order-zero mixing vertex.

## Checks and result

There are 46 grouped nonzero routes: 6 bubble, 24 triangle and 16 box routings. The result reproduces the cubic outgoing calibration, including the finite barred and explicit hatted coefficients. At order four, 68 explicit full-tensor checks compare contracting the external polarizations before and after the Wick tensor evaluation. On 64 word/route packets the Cartesian Wick–Taylor pole and explicit hatted finite term agree with independently shifted simplex moments. All 24 triangle and 16 box cuts agree exactly with the scalar-master reduction. Exchanging two noncommuting exterior vectors, including their colors, momenta and polarizations, leaves the coefficients unchanged. An independent [parameter-space finite integration](open-derivative-g4-ordinary-outgoing-rigid-quadrature.json) checks six full routed amplitudes, two of each topology, with maximum absolute deviation below `3e-11`.

The [rigid outgoing amplitude and partial subtraction](open-derivative-g4-ordinary-outgoing-rigid.json) give outgoing pole `3/2 + i` and explicit hatted finite term `17/12 + i`, in units of `g^4/(4π)^2`. The literal relative two-`b` insertion multiplies these results by `-1/4`. Before this subtraction the incoming sum retained 8 box and 17 triangle coefficients. Subtracting the computed rigid outgoing amplitude cancels two further box coefficients and three triangle coefficients, leaving **6 boxes and 14 triangles**. The remaining pole and explicit hatted finite term in the signed convention are `11 + 13i` and `349/120 - 59i/120`. This is not a renormalized value of the one-loop differential. Outgoing gauge, separate bulk Ward and counterterm amplitudes are still needed.

## Replay

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-outgoing-rigid.py 3 out/rigid3-control.json \
    --calibrate out/open-relative-g3-outgoing-generic-probe-amplitudes.json
python replay-open-derivative-g4-ordinary-outgoing-rigid.py 4 out/rigid4.json
python replay-open-derivative-g4-ordinary-outgoing-rigid.py 4 out/rigid4-exchanged.json --flip
python combine-open-derivative-g4-ordinary-outgoing-rigid.py \
    open-derivative-g4-nonlinear-incoming.json out/rigid4.json out/rigid4-exchanged.json out/rigid4-residual.json
python check-open-derivative-g4-ordinary-outgoing-rigid.py \
    out/rigid4.json out/rigid4.wick.jsonl out/rigid4-quadrature.json
```
