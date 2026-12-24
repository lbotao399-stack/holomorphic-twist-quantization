# Incoming three-vector pole from the covariant-derivative connection

Consider the first relative covariant derivative of the open-color
two-\(b\) insertion. Use the Stage 36 \(e^S\) convention and the
source normalization in [the marked calculation](relative-general-jets.md).
The result here is the ordinary \(g^3/[(4\pi)^2\epsilon]\) residue at zero
rigid degree from the **connection in the differentiated source**,
before computing its BV variation. This retains independent physical
exterior vector polarizations, all three exterior momenta and nonzero
source transfer. It is not the pole of the plain-derivative source
and not the finite \(s_1\).

For this three-vector 1PI source amplitude the source ends are both
vector legs. A ghost or gluino line cannot enter the ring without a
species change at an action vertex bearing an exterior ghost or gluino.
The two-vector source factors are the linear or nonlinear curvature,
with the connection vector included as a separate source slot. That
slot can be on or off the ring. The nonzero families have one Yang–Mills
cubic, one Yang–Mills quartic, or two Yang–Mills cubics. Taylor expansion
of the propagators and combining denominators then shifting on the
simplex give identical exact rationalized tables (15 ordered graph
records, 120 graph/color entries, 42 raw color tensors and 48 nonzero
fundamental trace words). The methods share the Wick-slot census but
differ in the UV integration.

## A cancellation before taking the BV variation

Set \(C_{123}=1\) in \(SU(2)\), input colors \((1,2)\), and all three
exterior colors to \(3\). Let \(p_i\) and \(V^{(i)}\), \(i=0,1,2\), be
the exterior momenta and polarizations. Define the linear curvature
polynomial
\[
 F_i=(p_i)_{+\dot2}V^{(i)}_{+\dot1}-(p_i)_{+\dot1}V^{(i)}_{+\dot2}.
\]
Foregoing any restriction on source transfer, the complete projection
of this incoming connection piece is
\[
 \frac74\sum_{i=0}^2 V^{(i)}_{+\dot1} F_{i+1} F_{i+2},
 \qquad\text{indices modulo \(3\)} .
\]
This form does not hold family by family. For example, the following
entries share the polarization product \(\prod_i V^{(i)}_{+\dot1}\):

| Ordinary vertices | \((p_0)_{+\dot2}(p_1)_{+\dot2}\) | \(((p_0)_{+\dot2})^2\) |
| --- | ---: | ---: |
| One cubic | \(3/2\) | \(-5/3\) |
| One quartic | \(2/3\) | \(-1/3\) |
| Two cubics | \(-5/12\) | \(2\) |
| Sum | \(7/4\) | \(0\) |

After replacing the first vector slot by its rigid BV variation,
\(s_0 V_{+\dot a}=-2t\bar\lambda_{\dot a}\), and making one other
vector longitudinal, the coefficient in the previous [neutral
Ward probe](open-derivative-neutral-longitudinal-pole-match.md)
is \(-7/2\), including the combination of mixed but not pure-square
terms. The new tensor was computed without the earlier restriction
on the exterior jets.

## Replay

The [ordinary residue table](out/open-relative-vvv/simplex-connection.json)
has SHA-256
`0b7f4940772bc3b39b993f39ed3be28a00b9b951f422de138c7a9ee73ead9991`.
Use the pinned Stage 25/35/36 engines as in the other open-derivative
replays. With `dir` the directory containing this note, run:

```sh
export OPENBLAS_NUM_THREADS=1
python "$dir/replay-open-derivative-incoming-vector.py" taylor /tmp/taylor-connection.json \
  --part connection --checkpoint /tmp/bmhv-incoming-three-vectors
python "$dir/replay-open-derivative-incoming-vector.py" simplex /tmp/simplex-connection.json \
  --part connection --checkpoint /tmp/bmhv-incoming-three-vectors
python "$dir/check-open-derivative-incoming-vector.py" /tmp --part connection
```
