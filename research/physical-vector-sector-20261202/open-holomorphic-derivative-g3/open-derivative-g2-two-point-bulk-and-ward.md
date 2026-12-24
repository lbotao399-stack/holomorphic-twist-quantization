# Open first relative derivative: ordinary bulk sewing and bare two-field Ward sum

The insertion is
\[
(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad
b_A=-\frac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-}).
\]
We keep the two source colors open in the physical Majorana BMHV
rules, with fixed chiral rigid ghost and \(d=4-2\epsilon\). Let \(p\)
be the exterior gluino momentum, \(q\) the exterior vector momentum,
and \(-p-q\) the source transfer. Use the signed curvature-source
normalization of the incoming and outgoing replays. Strip
\(t g^2/(4\pi)^2\), with \(t\) the rigid-ghost coefficient; multiply
the resulting amplitude by \(-1/4\) for the literal source.

## Independent bulk sewing

In the 1PI antibracket of the tree source with the one-loop bulk
action, exactly one slot is contracted. At two exterior fields and
zero exterior antifields, the quadratic tree source can supply a
vector spectator, with either the linear vector curvature in the
joined slot or the minus gluino antifield there. They respectively
select the rigid vector-antifield/gluino form factor and the ordinary
gluino self-energy. Leaving the source antifield exterior does not
contribute to this packet. At order \(g^2\) a cubic tree source could
also meet a linear one-loop bulk term; such a term is zero by the
adjoint color trace and the single massless route. No auxiliary or
Faddeev--Popov slot occurs in the tree source.

The bulk momentum in both nonzero sewings is \(p\). In the
[ordinary gluino self-energy](../bmhv-ordinary-gluino-two-point.md),
take the first fermion derivative of the ordered two-spinor
coefficient at momenta \((-p,p)\); this yields \(+C_{\rm adj}\)
times the classical free gluino Euler row. In the
[rigid vector-antifield form factor](../bmhv-ordinary-rigid-vector-antifield-two-point.md),
differentiate the first, odd antifield slot, reversing the order
relative to the action written as rigid variation followed by
antifield. This yields \(+C_{\rm adj}\) times the tree rigid vector
variation. The replay checks these two identifications at symbolic
four-momentum for both dotted exterior spins. It then constructs the
literal quadratic source tensor and contracts each derivative into
it, retaining source transfer and the two open indices.

The poles and logarithms of the two bulk contributions cancel because
the two corresponding variations of the source's quadratic curvature
completion are opposite. The ordinary finite terms are *not* opposite:
the scalar factor relative to the pole has constant \(2\) for the
rigid form factor, and \(1\) for the kinetic form factor. These
constants include the evanescent numerators and are not fitted to the
source amplitudes.

## Exact ordinary assembly

Use \(SU(2)\) with \(f_{123}=1\), colors \((A,B,\lambda,V)=(1,2,2,1)\),
\(q=(1,0,2,1)\), and vector polarization \((1,0,0,0)\).
At \(p=(2,1,0,-1)\) and the first dotted gluino component, the
constant parts after stripping the common pole-plus-scale-log factor
are as follows. The incoming constant already includes its explicit
hatted contribution.

| Ordinary contribution | Constant |
|---|---:|
| [Incoming source Ward sum](open-derivative-incoming-g2-gluino-antifield.md) | \(-341/72+127i/72\) |
| Bulk rigid vector-antifield sewing | \(-4+8i\) |
| Bulk gluino self-energy sewing | \(2-4i\) |
| [Outgoing rigid insertion](open-derivative-outgoing-rigid-g2-bubbles.md), subtracted below | \(-10/3+5i/3\) |
| [Outgoing gauge insertion](open-derivative-outgoing-gauge-g2-repeated.md), subtracted below | \(-4/9+31i/18\) |

The two outgoing amplitudes are evaluated independently from their
graph/color polynomials, including the gauge inverse-variance and
evanescent terms. Incoming **plus** bulk **minus** outgoing removes
the pole and its remaining \(\log(\mu^2/p^2)\) with exactly the same
coefficient. At this projection the bare local Ward coefficient is
\(-71/24+19i/8\), or \(71/96-19i/32\) for the literal source.
For the second momentum \(p=(1,-1,1,3)\) and both dotted components
at each momentum, there is again no nonlocal remainder. The four
literal coefficients are recorded in the [exact ordinary receipt](out/open-relative-g2-bare-ward-assembly.json).
One must not identify this bare Ward polynomial with a prescription-
independent renormalized \(s_1\). The one-loop local counterterm
brackets for the open differentiated input and output, and the
extension to every external tensor channel, are separate questions.

    OPENBLAS_NUM_THREADS=1 python check-open-derivative-g2-two-point-bulk-sewing.py


## Independent marked-trace comparison

The ordinary values above were fixed before computing the marked trace
comparison. The separate replay evaluates the insertion of the BMHV
evanescent source variation at the differentiated and spectator slots,
and separately enumerates the same-cycle integrated bulk defect.
All marked poles vanish. Fourteen nonzero graph/color records come
from the partial-derivative source. The connection part and the
same-cycle bulk-defect part yield no local entry in this two-field
sector. The physical projection of the latter is also excluded by
species: its three gluino slots cannot connect to the purely
vector quadratic source using just the one other available ordinary
vertex in a primitive cycle. The flat source BV divergence vanishes
because the source contains \(V,\lambda^\ddagger\), but no respective
conjugates.

The exact difference between the ordinary bare sum and the sum of
the independently calculated marked traces is **zero at all four
probes**. No finite source normalization was fitted to impose this
equality. The direct trace table contains full two-field polynomials;
this ordinary-versus-marked comparison has only been performed on
the stated projections, not at unrestricted kinematics.

[Marked graph table and exact differences](out/open-relative-g2-direct-marked-ward.json).

    OPENBLAS_NUM_THREADS=1 python check-open-derivative-g2-marked-ward-comparison.py
    OPENBLAS_NUM_THREADS=1 python check-open-derivative-g2-marked-ward-comparison.py --check-saved
