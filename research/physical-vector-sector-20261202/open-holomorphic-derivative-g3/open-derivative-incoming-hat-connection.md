# Explicit hatted-vector finite term of the incoming connection

In the same source normalization as the [three-vector ordinary
pole](open-derivative-incoming-vector-full-pole.md), retain hatted
vector lines and hatted derivatives in the Yang–Mills vertices.
Here the differentiated source is its covariant-derivative
connection part, with all its fields prescribed in the physical
four-dimensional subspace. This is an unmarked source loop, not
the evanescent SUSY-breaking insertion.

There is one nonzero vertex family: two Yang–Mills cubic vertices,
each with two barred vector slots, one hatted vector slot and a
hatted derivative. The single hatted internal vector joins the
two cubics. The hatted derivatives pair, producing one factor
\(d-4\) from the transverse-index trace. The residue of the radial
integral multiplies this by \(1/\epsilon\); their product is \(-2\).
The Taylor method and the shifted-simplex method give exactly the
same finite tensors (6 ordered records, 36 graph/color entries and
36 trace words). Terms with two powers of \(d-4\) cannot contribute
to this one-loop finite term.

As a sample, in the neutral \(SU(2)\) case of the ordinary-pole
note, the coefficients multiplying the polarization product
\(\prod_i V^{(i)}_{+\dot1}\) are \(-1/4\) for the mixed
\((p_0)_{+\dot2}(p_1)_{+\dot2}\) monomial and \(1/6\) for
\(((p_0)_{+\dot2})^2\), in units of \(g^3/(4\pi)^2\).
The ordinary pole in this channel has no pure square after summing
the families; its residue cannot be substituted for the finite term.

Take the rigid variation of vector slot 0 and replace both other
polarizations by their momenta. For the terms independent of the
gluino momentum \(q\), let
\(\Delta=(p_1)_{+\dot1}(p_2)_{+\dot2}-(p_1)_{+\dot2}(p_2)_{+\dot1}\).
With inputs \((1,2)\), this yields
\[
 \frac{t g^3}{(4\pi)^2}\bar\lambda_{\dot1}\Delta^2
 \times
 \begin{cases}
  1/12, & \text{exterior colors }(3,3,3),\\
  1/48, & \text{exterior colors }(1,1,3).
 \end{cases}
\]
The nonzero neutral value is compatible with the earlier
double-longitudinal marked projection vanishing at \(q=0\):
they are different contributions. Neither value is the
renormalized \(s_1\). The plain derivative, the outgoing partner
and the remaining finite source and BV contacts must be combined
first.

The [finite table](out/open-relative-vvv/hat-simplex-connection.json)
is checked by [this exact replay](check-open-derivative-incoming-hat-connection.py).
Integrate using the three-vector driver with
`--hat-local --part connection --bose-representative` for each method.
