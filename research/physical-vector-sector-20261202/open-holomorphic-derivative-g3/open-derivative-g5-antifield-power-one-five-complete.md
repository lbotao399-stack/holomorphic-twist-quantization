# Ordinary incoming linear gaugino-antifield pentagons with a quadratic source vertex

The insertion is the literal fixed-color relative derivative
\[
(\nabla_{+\dot 1}b)_1 b_2-b_1(\nabla_{+\dot 1}b)_2,
\qquad b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}).
\]
This packet is the original five-denominator linear gaugino-antifield packet with one power of \(g\) at the composite source. It does not include the original five-denominator packet with no power of \(g\) there, nor five-denominator terms obtained by reducing the original hexagons.

There are 18 Wick words: eight ordinary rigid-action words for each spin component and two words where the minus antifield is explicitly in the source. There are 28 distinct canonical geometries, 50 nonzero geometry/component entries, and 309 distinct master representatives in the reduction audit. The UV pole and the finite contribution from explicitly evanescent terms are both zero, route by route.

At \(\mu^2=1\), in units of \(g^5/(4\pi)^2\):

| Component | Reduced finite amplitude | Original routed integrals |
| --- | ---: | ---: |
| Rigid action, minus spin component | \(14.642411930174-36.710039545090i\) | 22 |
| Rigid action, plus spin component | \(-1.730898701593-1.282430636757i\) | 22 |
| Explicit minus antifield in source | \(-12.100965230589-2.007028352014i\) | 6 |
| Total | \(0.810547997992-39.999498533861i\) | 50 |

Direct Schwinger integration of the 50 unreduced component/route entries reproduces the reduced total to an absolute difference of \(5.31\times10^{-12}\) at quadrature order 22. No full-transfer box or triangle survives in this packet. This is an ordinary incoming Ward contribution, not the finite local BRST differential; it must be combined with the outgoing and bulk terms with their respective signs.

The streamed reducer can be invoked with `run-g5-antifield-power-one-five.sh` after producing the incoming Wick journal. To replay the independent numerical check, run:

```sh
python check-open-derivative-g5-antifield-power-zero-five-direct.py \
  out/g5-antifield-power-one-five-grouped.json \
  out/g5-antifield-power-one-five-numeric.json \
  out/g5-antifield-power-one-five-direct.jsonl \
  out/g5-antifield-power-one-five-direct.json \
  --expected-routes 50 --channels rigid-minus rigid-plus source-minus
```
