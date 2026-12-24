# Lower incoming antifield pole feeding the nonlinear Ward variation

This is the ordinary two-exterior \(t g^2/[(4\pi)^2\epsilon]\) pole of
the first relative covariant derivative source with one minus gaugino
antifield and one physical vector. Its source and phases are the ones
in the [three-exterior calculation](open-derivative-incoming-antifield-pole.md).
It is needed separately: the connection term of the gaugino equation
of motion inserts another vector and therefore contributes to the
\(t g^3\) Ward image. This term vanishes when the relevant exterior
colors commute; dropping it before checking noncommuting colors would
not be valid.

Let \(q,p\) denote the antifield and vector momenta, with no special
value imposed on source transfer. Write
\(F=p_{+\dot2}V_{+\dot1}-p_{+\dot1}V_{+\dot2}\) for the linear vector
curvature polynomial. Let \(A,B\) be the open source colors, and \(C,D\)
the antifield and vector colors. Use orthonormal color generators and
let \(C_{ABC}\) be the cyclic structure constants. Below \(a=q_{+\dot1}\)
and \(b=p_{+\dot1}\) are momentum components (not the operator \(b\)
from the definition of the insertion).

After stripping \(t g^2/[(4\pi)^2\epsilon]\), the grouped result is
\[
\begin{split}
i\lambda_{\rm engine}^{\ddagger-} F\bigg[
 &-\frac{9a-14b}{12}\big(\delta_{AC} C_{BIJ}C_{DIJ}
                              -\delta_{BC} C_{AIJ}C_{DIJ}\big)\\
 &-\frac{3a-2b}{4}\big(C_{ACI}C_{BDI}-C_{ADI}C_{BCI}\big)\\
 &+\frac{3a-2b}{2}\big(\delta_{AD} C_{BIJ}C_{CIJ}
                              -\delta_{BD} C_{AIJ}C_{CIJ}\big)
\bigg].
\end{split}
\]
The antifield here has the same sign as the exterior engine antifield
in the three-exterior calculation. In \(SU(2)\), with \(C_{123}=1\),
all six raw color rows reduce to
\[
 i\lambda_{\rm engine}^{\ddagger-}F
      (\delta_{AC}\delta_{BD}-\delta_{AD}\delta_{BC})
       \frac{-63a+58b}{12}.
\]
In particular every row vanishes if the vector polarization is replaced
by its momentum. The ordinary integrations were performed on the
Cartesian tensor and externally converted after residue extraction.
Direct Taylor and parameter-first integrations give byte-identical
results for 9 ordered graph records and 24 graph-color entries. The
[exact check](check-open-derivative-antifield-quadratic.py) verifies the
six grouped polynomials and all 81 \(SU(2)\) assignments. This verifies
the incoming coefficient, not the full nonlinear Ward sum.

The [residue table](out/open-relative-incoming-antifield-quadratic-simplex.json)
and [replay](replay-open-derivative-antifield-quadratic.py) use the pinned
Stage 25/35/36 engines. Replay with a first argument of `taylor` or
`simplex` and a second argument of the desired JSON output path.
