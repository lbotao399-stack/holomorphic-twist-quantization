# Nonlinear tree sewings of the incoming relative-derivative source

Use the [same open-color probe](open-derivative-g3-outgoing-generic-probe.md)
and signed completed-curvature source at order g³. Denote the
three exterior momenta by p for the gluino and q,r for the two
vectors, in the order of that probe. A nonlinear tree Ward map
sends two exterior fields into one label of an ordinary two-exterior
g² source loop. In particular the source transfer is retained.

- The nonlinear Majorana Euler variation replaces the antifield
  by the cubic gluino–vector action with the exterior gluino and
  either vector. The first assignment has identical gluino/vector
  colors and is zero. The second inserts a color-2 antifield with
  momentum p+r. The original minus antifield, both rigid curvature
  antifield spins, and both gauge antifield spins are enumerated.
- The nonlinear rigid curvature variation of a gluino in the
  ordered two-gluino source replaces the second gluino by the
  antisymmetrized two-vector tensor, including the odd-slot sign.
  The two vectors enter at momentum q+r and color 2.
- In the gluino/vector-antifield source the ordered BV variation
  of the vector antifield is sewn to the derivative of the actual
  signed cubic Yang–Mills vertex at the same q+r. The explicit
  Cartesian derivative agrees with the six-permutation vertex
  computation. The gauge-fixed linear antighost map has no
  nonlinear two-vector term in this packet.

Individual graphs are generated and integrated before summing.
The two independent integrations agree on every routed barred
pole, and the hatted Taylor–angular replay also reproduces each
grouped pole. The two gauge-antifield rows vanish at Wick level
on this probe. The explicit hatted finite term is zero in each
lower row, not assumed from the earlier Cartan example.

## Triangle cancellation before the bulk bracket

Two nonzero triangles in the
[upper-minus-outgoing barred calculation](open-derivative-g3-upper-barred.md)
carry the full source-transfer invariant 26. The separately
computed lower rows give:

| Triangle squared differences | Lower coefficient |
|---|---:|
| (6,10,26), gluino and sewn vector pair | (-219846 + 262222i)/1715 |
| (6,20,26), vector and sewn gluino–vector pair | -403/10 + 1027i/120 |

Each cancels its upper-minus-outgoing coefficient exactly. No
bulk loop is used in either cancellation. The barred source
subtotal (linear incoming plus nonlinear incoming minus outgoing)
has pole -7+i, and its sole remaining scalar triangle has
squared differences (6,6,20) and coefficient 213/2-32i.
The rational and logarithmic terms are retained in the
[exact replay](out/open-relative-g3-nonlinear-lower.json).
These numbers use the signed curvature engine normalization
with common g³/(4 pi)² and unit rigid coefficient; the literal
two-b relative derivative multiplies this table by -1/4.

This is the ordinary *source* subtotal on one noncommuting
off-shell projection. The independently integrated one-loop
bulk bracket, the hatted terms of recently added upper rows,
the finite renormalization audit, and comparison to the actual
marked amplitudes are separate steps.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g3-nonlinear-lower.py /tmp/lower.json
python check-open-derivative-g3-lower-hat.py /tmp/lower.json /tmp/lower-hats.json
```
