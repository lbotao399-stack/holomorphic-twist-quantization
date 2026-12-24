# Outgoing gauge variation dressed by one ghost–gaugino mixing

This is the independent companion to the [rigid outgoing pole](open-derivative-outgoing-rigid-pole.md).
Use the same relative derivative source, Majorana spinor
polarization, open colors, and Stage 36 signed convention.
At rigid degree zero the gauge variation acts on both open source
indices. Any derivative of the local gauge parameter from the
plain derivative is canceled by the ordinary gauge variation of
the connection. Expand this **gauge-rotated source** with its
relative sign and add exactly one quadratic shift vertex
\(c'\partial^\mu(s_0 V_\mu)|_{t^1}\), where \(c'\) is the
antighost. The quadratic vertex carries no power of \(g\).
In the engine the antighost is ordered before the Majorana
field and the derivative momentum is assigned to the
antighost by conservation at that bulk vertex.

The cycle contains a ghost segment and a gluino segment.
The source curvature can supply an exterior spectator;
ordinary action vertices can extend the segments or connect
them to a vector line. Run each position of the quadratic
mixing, both rotations of the relative source indices and each
physical exterior attachment. Of 36 ordered bulk sequences,
six give nonzero ordinary poles: two sequences with one
gaugino–vector vertex and the shift, and four sequences with
the shift and two cubic bulk vertices. There are **16 ordered
graph records and 80 graph/color polynomials**, with 14 raw
color tensors in the sum. The UV integration is done
independently by the Cartesian Taylor route and by combining
denominators first. This computes the \(1/\epsilon\) pole,
not the \(d-4\) numerator coefficient or the full finite
form factor of the unmarked outgoing insertion.

## Neutral test of the two outgoing contributions

Choose \(SU(2)\), \(C_{123}=1\), and open/exterior colors
\((A,B,C,D,E)=(1,2,3,3,3)\). To express the amplitude, put
\[
F_i=(p_i)_{+\dot2} V^{(i)}_{+\dot1}-(p_i)_{+\dot1}V^{(i)}_{+\dot2},
\qquad
B(q)=q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2},
\]
where \(p_i,V^{(i)}\) label the two vectors and \(q,\bar\lambda\)
the exterior gluino. Retain all independent momenta. In units
\(tg^3/[(4\pi)^2\epsilon]\), the neutral outgoing poles are:

| Insertion | Coefficient of \(\bar\lambda_{\dot1}F_1 F_2\) | Coefficient of \(B(q)(V^{(1)}_{+\dot1}F_2+V^{(2)}_{+\dot1}F_1)\) |
| --- | ---: | ---: |
| Rigid connection variation | \(-5\) | \(-1/2\) |
| Gauge rotation and shifted mixing | \(+5/2\) | \(-1/4\) |
| Sum of the two outgoing terms | \(-5/2\) | \(-3/4\) |

The two terms partially cancel in the first column but **add**
in the second. Replacing the first polarization by its own
momentum leaves \(-3(p_1)_{+\dot1}B(q)F_2/4\) in the sum.
This gives a nontrivial off-shell target for the incoming
and source-antifield pieces. There is no conclusion that the
full sourced Slavnov identity fails: the longitudinal term
is proportional to an exterior equation of motion, and the
incoming differential acts on antifield terms before field
projection. The finite restoring/source choices have not
been determined by this outgoing pole check.

The exact replay verifies the tensor symmetries before color
specialization, the ordinary Cartan form factor at nonzero
gluino momentum, and the old \(q=0\) coefficient. The raw
exports retain every physical momentum and polarization
component as an independent variable before simplification.

## Data and replay

The [gauge companion graph table](out/open-relative-outgoing-gauge-simplex.json)
has SHA-256
`2bec9bba9cd5b62f95b9a5819d17a1775d11daec5b8a024663faf1b0ab929b99`
in both integrations. The [sum tensor](out/open-relative-outgoing-sum-color-polynomial.json)
has 22 original color contractions and SHA-256
`30958f65ce38927930ac674812bc2c96eaa2db818b4ffd48beffb8b1fd6592ef`.
It contains 33 ordered graph records and 150 pole polynomials
before summing by color.

From the repository root, with the pinned Stage 25/35/36 engine,
run the [two-method driver](replay-open-derivative-outgoing.sh):

```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH=stage36/ch3_2_3_5 OPENBLAS_NUM_THREADS=1
bash "$dir/replay-open-derivative-outgoing.sh" /tmp/outgoing-poles
```
