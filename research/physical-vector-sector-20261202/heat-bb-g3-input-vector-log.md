# One ordinary input-log predecessor of the physical three-field Ward packet

Use the standard unsplit physical heat kernel and the historical source
`tr((lambda_H^{ddagger-} + (i/2) f_{++})^2)`. The exterior input is
`V_1(p1), V_1(p2), V_0(p3)` with matrix colors E01, E10, E00 and
independent exterior momenta. This is an ordinary source graph coefficient,
not the bare marked row. Put d(p)=i p_0-p_3. Factoring out
(g³ log(L/t_min)/(4π)^2), the sum of diagrams is

| Source and bulk topology | Coefficient of d(p1)-d(p2) |
|---|---:|
| Quadratic source, three cubic bulk vertices | 3/4 |
| Cubic source, two cubic bulk vertices | -3 |
| Quadratic source, one cubic and one quartic bulk vertex | -3/4 |
| Quartic source, one cubic bulk vertex | 9/2 |
| Cubic source, one quartic bulk vertex | 9/2 |
| Total | 6 |

The box uses all three orders up to reversal; the two distinct input
polarization assignments were contracted with full gauge-fixed cubic
vertices. The UV projection of each raw box numerator of loop degree at
most five was independently evaluated by symbolic double Laplacian and
by summing sparse fourth derivatives, both at the weighted Gaussian
centroid ((3p_1+2p_2+p_3)/4), with factor (1/192).
The attached compressed JSON retains both expanded box numerators and
the topology coefficients. For replay, unpack its
`ordinary_box_numerators` member to the corresponding JSON files in
`stage31/oneloop/out`, then run `assemble_box_input_vector_log.py`
alongside the four prior bubble and triangle archives.

The free BV differential maps (V_1(p_2)) to
(-barred gaugino dotted 2(p_2)) in the selected component. Hence this
predecessor contributes (-6[d(p_1)-d(p_2)]) to the coefficient of the
ordinary UV logarithm in the variation on
(V_1(p_1),barred gaugino dotted 2(p_2),V_0(p_3)). This is the sign of the
variation of the ordinary graph, not a convention for adding its
counterterm. The other free predecessors, the nonlinear variation of
the two-field terms, and finite, outgoing and bulk Ward terms are not
included. The result is separate from the finite (log(3/2)) and
(log(4/3)) coefficients in the marked row.
