# Ordinary source UV logarithm: all middle-slot predecessors on one Ward packet

Use the unsplit standard physical heat kernel and the historical source
\(\operatorname{tr}((\lambda^{\ddagger-}_{\rm H}+(i/2)f_{++})^2)\).
For the physical packet \(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\),
use exterior colors \(E_{01},E_{10},E_{00}\) and independent momenta.
Write \(d_i=i(p_i)_0-(p_i)_3\). The units are
\(g^3\log(L/t_{\min})/(4\pi)^2\).

In the free gauge-fixed BV differential, the middle \(\bar\lambda_{\dot2}\)
has exactly five possible inputs. Holding the first and third fields
fixed, the ordinary input logarithms and their variations are:

| Middle exterior input | Ordinary source log | Variation on the physical packet |
|---|---:|---:|
| \(V_1\) | \(6(d_1-d_2)\) | \(-6(d_1-d_2)\) |
| \(V_2\) | \(-6i(d_1-d_2)\) | \(-6(d_1-d_2)\) |
| \(\lambda^{\ddagger-}_{\rm H}\) | \(-12\) | \(-12d_2\) |
| Other left gaugino antifield | \(0\) | \(0\) |
| Auxiliary scalar | \(0\) | \(0\) |
| Sum of middle-slot variations | | \(-12d_1\) |

The two vector inputs were computed in the
[three-vector analysis](heat-bb-g3-three-vector-log-reduction.md).
For the minus gaugino antifield input the graph-family sums are
\(-3,+9,0,-12,-6\), in the order quadratic-source box,
cubic-source triangle, quadratic-source triangle, quartic-source
bubble, cubic-source bubble. The ordinary log of the other left
gaugino antifield and of the auxiliary scalar vanishes attachment
by attachment. The nine new box contractions used full gauge-fixed
vertices before imposing exterior fields; their ordinary logarithms
were evaluated by sparse and symbolic double Laplacians.
The tree coefficient for the minus gaugino antifield input is \(+g\),
since \(ig\,\operatorname{tr}([-iE_{00},E_{01}]E_{10})=g\);
its stripped log/tree ratio is \(-12=-3C_{\rm adj}\) in this color
realization, the same ratio as for the separate three-vector term.

The replay enumerates all five inputs directly from the free BV
matrix and checks the combined polynomial. The compressed evidence
contains each topology and the degree-four and degree-five loop
terms of the nine new boxes, which suffice for a logarithm.
Unpack the new box rows as the named JSON files in
`stage31/oneloop/out`. Run `assemble_box_input_vector_log.py`
with the appropriate `--middle` option on the new packets, then
`check_box_middle_input_predecessors.py` with the two prior vector
outputs and the three new outputs.

The sign here is for the variation of the ordinary graph before
the sign of the counterterm. This does not compute variations in
the other exterior slots, nonlinear variations of lower-source
terms, finite Ward terms, or a renormalized one-loop differential.
