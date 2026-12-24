# Physical heat-kernel bb at order-g³: cubic-source triangle

The insertion is \(ig\,\operatorname{tr}([V_{+\dot1},V_{+\dot2}]
\widehat f_{\rm lin})\), and both bulk vertices are the full cubic
pure-SYM BV vertex in the physical, unsplit standard gauge. The
two bulk vertices carry exterior colors \(E_{01}\) and \(E_{10}\)
and the insertion spectator carries \(E_{00}\). Route the loop as
\(q,q-b,q-b-c\), where \(b,c\) are the bulk exterior momenta and
\(r\) is the independent spectator momentum. Neither insertion
transfer nor any external component was set to zero. The numerical
example below is only a probe of the unrestricted polynomial.

| Contraction | Raw field coefficients | Integrated local coefficients |
| --- | ---: | ---: |
| Ordinary | 346 | 72 UV-log coefficients |
| First marked edge | 109 | 109 finite coefficients |
| Second marked edge | 106 | 106 finite coefficients |
| Third marked edge | 109 | 109 finite coefficients |
| Sum of three marked edges | | 112 finite coefficients |

Two internal matrix-color routings contribute. Each marked edge
has zero power divergence after integration and color summation.
There is also no ordinary power or double-power divergence. The
ordinary data refer to the UV logarithm, not the full unmarked
finite form factor.

For example, on \(V_1(b)\), \(\bar\lambda_{\dot2}(c)\),
\(V_0(r)\) in the slot order above, with
\(b=(1,0,0,0),\,c=(0,1,0,0),\,r=(0,0,1,0)\), the three marked
local coefficients in historical \(g^3/(4\pi)^2\) units are
\[
2i\log(3/2),\qquad -i/3,\qquad i/6-3i\log(3/2).
\]
Their sum is \(-i/6-i\log(3/2)\) on this packet, before any other
family or counterterm. The ordinary log coefficient of this
particular packet is zero.

The exact replay checks reversal of the loop, interchanging the
two bulk packets and factors for their BV parity and antisymmetric
color tensor. It compares 561 raw and 287 integrated coefficients
on the corresponding independent checks. An independent
unmarked UV-log extraction uses one Gaussian Wick pair: each raw
numerator has loop degree at most three, so the log is
\((1/8)\Delta_q\) of that numerator at the simplex centroid
\(q=(2b+c)/3\). This reproduces the ordinary log from all 346
unmarked numerator entries. The source and both bulk vertices
decouple a central exterior color. For \(\mathfrak{gl}_2\) the
color dependence of any three-slot coefficient is therefore
proportional to \(\operatorname{tr}(A[B,C])\), the unique invariant
trilinear on the interacting \(\mathfrak{sl}_2\) block. Other
spectator placements can be obtained by permuting the external
packets, with the Koszul sign where needed. This argument does
not extend the tensor to a different theory.

Run the adjacent Stage 31 checker on the archived gzip export or
rerun the Wick runner with its old \(g^2\) regression; the export
contains all raw numerators and the integrated data. SHA-256 of
the uncompressed export:

    7685d8ec47036d4333ebf0118dba57d70120e2620153842ef3c6ca35e89b150a

This does not close the order-\(g^3\) Ward row. The quadratic-source
triangle and box, the bulk bridge and counterterms, and the finite
BMHV transport still have to be combined. In particular the
logarithm in a single marked family is not evidence for a
renormalized logarithmic difference.
