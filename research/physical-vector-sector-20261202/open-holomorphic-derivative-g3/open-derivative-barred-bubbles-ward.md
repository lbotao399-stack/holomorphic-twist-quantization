# Barred finite source bubbles on the SU(3) Ward witness

Take the [same source and color projection](open-derivative-su3-single-longitudinal.md)
with inputs \((T_3,T_8)\), exterior gluino/vector/vector colors
\((T_2,T_1,T_8)\), and the first vector polarization replaced by its
momentum. The second vector has unrestricted polarization. Let
\(q,p_1,p_2\) be the independent Euclidean momenta for these exterior
legs, and keep the corresponding source transfer. Use
\[
\begin{split}
 a&=(q+p_1)_{+\dot1},\qquad b=(p_2)_{+\dot1},\\
 F_2&=(p_2)_{+\dot2}V^{(2)}_{+\dot1}
            -(p_2)_{+\dot1}V^{(2)}_{+\dot2},\\
 E_1&=(p_1)_{+\dot2}\bar\lambda_{\dot1}-
                 (p_1)_{+\dot1}\bar\lambda_{\dot2},\qquad
 E_q=q_{+\dot2}\bar\lambda_{\dot1}-q_{+\dot1}\bar\lambda_{\dot2}.
\end{split}
\]

Consider the actual two-propagator source graphs, before reducing any
higher-propagator graph to scalar masters. Include the three-vector
incoming source (both derivative placements), the upper incoming
antifield after its linear Euler variation, the [lower incoming
antifield](open-derivative-lower-finite-su3.md) after its nonlinear
Euler variation, and subtract the rigid and shifted gauge outgoing
source partners. These are the **barred finite** terms; explicit
hatted terms and the marked insertion are not counted.

The common \(tg^3/(4\pi)^2\) is stripped. The result of just this
source-bubble assembly is
\[
 F_2\left[
    \frac{3}{8}(2q_{+\dot1}E_1-3(p_1)_{+\dot1}E_q)
       \log\frac{\mu^2}{q^2}
   -\frac38(3a-2b)E_1\log\frac{\mu^2}{(q+p_1)^2}
   -\frac34\Big((q_{+\dot1}+3(p_1)_{+\dot1}-2b)E_1
                   +3(p_1)_{+\dot1}E_q\Big)
 \right].
\]
In particular, the \(\log(\mu^2/p_2^2)\) term disappears *within this
assembly*. The sum of the upper graphs gives
\((9a-14b)E_1F_2/4\) for that logarithm and the nonlinear lower source
gives its negative. The other two logarithms still separate and
cannot be dropped merely because the complete ordinary pole cancels.
This is not a claim about the renormalized finite amplitude. Triangles,
boxes, remaining finite BV contacts and source subtractions still
enter the Ward comparison.

## Direct calculation and replay

In each graph the scale \(P^2\) in the bubble logarithm is the squared
sum of the momenta attached to the bulk vertex opposite the insertion.
The graph label retains these placements and the logarithm coefficient
is the ordinary pole on those same slots. The other finite terms
follow from the [barred radial normalization](open-derivative-barred-finite-radial.md),
not from multiplying the entire pole by a single constant. Separate
the \(-\log[x(1-x)]\) weight and add the extra \(H_1=1\) weight only
to the radial excess-one term. Quadrature weights integrate the first
three moments exactly at both node sets, \((0,1/2,1)\) and
\((1/4,1/2,3/4)\), with rational coefficient replay. The two tables
agree graph by graph at each sector.

| Upper source sector | Nonzero ordered bubble records | Graph-color polynomials |
| --- | ---: | ---: |
| Incoming plain derivative | 9 | 72 |
| Incoming connection | 9 | 84 |
| Incoming antifield | 11 | 56 |
| Outgoing rigid | 7 | 30 |
| Outgoing shifted gauge | 0 | 0 |

The [barred bubble driver](replay-open-derivative-barred-bubble-finite.py)
takes a sector and output path; pass `--interior` for the second
quadrature. The [tables](out/open-relative-all-finite-bubbles) hold
the endpoint data. The [exact checker](check-open-derivative-barred-bubbles-ward.py)
takes the encompassing output directory and compares with the
`interior-` prefixed tables before testing the logarithms and constants.
