# Ordinary three-field heat UV Ward cancellation on a physical packet

Use the historical contracted source \(\operatorname{tr}((\lambda_{\rm H}^{\ddagger-}+(i/2) f_{++})^2)\) and the unsplit standard physical heat covariance. The exterior packet is \(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\) with colors \(E_{01},E_{10},E_{00}\), and \(d_i=i(p_i)_0-(p_i)_3\). All three source momenta remain independent. In units \(g^3\log(L/t_{\min})/(4\pi)^2\), the ordinary **bulk bracket is \(+4d_1\)**. It equals the independently evaluated incoming variation on this packet.

## Direct cubic bulk calculation

A quadratic-source bracket through a vector would require a bulk cubic term containing a vector antifield, a vector, and a barred gluino. Its dimension is five even with its required rigid ghost. Only the source gluino antifield can be cut for this UV contact, so compute the ordinary bulk gluino–gluon vertex logarithm. Its momentum polynomial is constant by dimension. The unmarked calculation can therefore set its three bulk momenta to zero when extracting the logarithm at fixed upper heat scale. This does not set any external momentum to zero in the source bracket.

The three-vertex ring has a standard gauge–gluino current at each exterior gluino. At the exterior vector the final vertex can be a gauge–gluino current (QED-like triangle) or the cubic Yang–Mills vertex (non-Abelian triangle). The remaining full BV terms are retained as a control and give zero. A two-vertex graph with a quartic gauge-action vertex and both gluinos at the cubic current has a bridge, not a primitive 1PI cubic contribution. A lone tadpole would require a quintic vertex.

Two independent internal matrix routes contribute. On each, the sparse Wick contractions agree exactly with the legacy sequential BV contractions. The ordinary log is the Gaussian double-derivative trace on the loop numerator divided by eight (first Laplacian, three edges), also checked by the general proper-time integrator. There are no power terms. The three bulk expansion signs and the three article propagator signs cancel in the Stage 31 stored bulk-log convention; this is the same expansion sign as in its two-cubic bulk bubble. The ratios to the actual tree coefficient, with \(g^2/(4\pi)^2\) and the UV logarithm removed, are \(-2\) and \(-6\). Their magnitudes independently agree with the adjoint specialization of the [ordinary vertex residues in Davydychev, Osland and Saks, Eq. (3.32)](https://arxiv.org/pdf/hep-ph/0008171#page=19). No vertex residue was used to infer either Wick numerator.

## Bracket and cancellation

The direct classical quadratic-source/cubic-bulk bracket on this exterior packet is \(-g d_1\). Bracketing the two bulk logarithms therefore gives:

| Bulk piece | Contact |
|---|---:|
| QED-like cubic bulk triangle | \(+2d_1\) |
| Non-Abelian cubic bulk triangle | \(+6d_1\) |
| [Bilinear bulk on cubic source](heat-bb-g3-input-log-and-bilinear-bulk-contact.md) | \(-4d_1\) |
| Total ordinary bulk bracket | \(+4d_1\) |
| Independently assembled ordinary incoming variation | \(+4d_1\) |

Thus the difference entering the ordinary UV Ward lock vanishes on this exterior component. This does not establish the finite Ward sum, a heat/BMHV finite equivalence, or a Ward identity on all exterior channels.

Replay with `bulk_cubic_gaugino_uv.py` and `check_box_cubic_bulk_contact.py` in `stage31/oneloop`. The second script also reads the independently generated bilinear contact export from `check_box_bulk_bilinear_contact.py`.
