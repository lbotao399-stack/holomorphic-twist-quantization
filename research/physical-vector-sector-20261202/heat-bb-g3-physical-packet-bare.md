# Direct marked heat-kernel graphs on one physical three-field packet

Pure SYM, standard unsplit physical gauge. Use the historical source
`tr((lambda_H^{ddagger-} + (i/2) f_{++})^2)` with its covariant
curvature completion, equal to four times literal contracted bb in
the paired convention. Exterior fields in order are
`V_1(p1), bar_lambda_dot-(p2), V_0(p3)`; exterior colors are
`E01, E10, E00`. The momenta are independent, and the source supplies
their negative sum. This is one projection of the **bare marked source
graphs**, not a Ward-subtracted coefficient of the differential.

Write d(p) = i p_0 - p_3, L3 = log(3/2), L4 = log(4/3). In units
g^3/(4 pi)^2, the coefficients of (d(p1),d(p2),d(p3)) are:

| Source and bulk topology | d(p1) | d(p2) | d(p3) |
|---|---:|---:|---:|
| Quadratic source, three cubic bulk vertices, all three unoriented box orders | 7/12 + 3 L4/2 | -7/12 + 3 L4/2 | 1/3 |
| Cubic source, two cubic bulk vertices, all three source spectators | -1/6 + 3 L3 | 5/3 - 4 L3 | 1/2 - L3 |
| Quadratic source, one cubic and one quartic bulk vertex | 1/2 - 3 L3 | 1 | 1/2 - 3 L3 |
| Quartic source / cubic bulk, and cubic source / quartic bulk bubbles | 0 | 0 | 0 |
| Bare marked sum | 11/12 + 3 L4/2 | 25/12 - 4 L3 + 3 L4/2 | 4/3 - 4 L3 |

No cutoff power term survives. The cubic-source triangle and the
quadratic-source triangle cancel their L3 terms on the first momentum,
but the complete bare sum still contains L3 and L4. Nothing here
requires those logarithms to survive a renormalized Ward sum.

Each box exterior order is selected only after building the full,
opposite-mode gauge-fixed cubic vertices. Its four marks are integrated
via the direct Gaussian Laplacian evaluation and checked against the
general edge moments at p1=e0, p2=2e1, p3=3e2 (32 finite/power coefficient
checks, including the reflected partner). For the order
V1 / barred gaugino / V0 and its independently contracted reversal,
all four raw numerators and all four nonzero integrated coefficients
satisfy the reflected momentum and color-sign identity. The packed JSON
records the four box packets, all terms used in the assembly, and the
total. The ordinary numerator in this exterior packet vanishes by
parity; this does not eliminate the ordinary source UV logarithms in
other channels whose BV variations enter the Ward subtraction.

The calculation does not include independent nonlinear input-source,
outgoing-operator, or bulk-restoring Ward terms. It does not establish
the full g^3 tensor or a comparison with BMHV.
