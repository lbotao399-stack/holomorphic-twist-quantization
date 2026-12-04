# Finite \(g^2\) matching of the two-field heat and BMHV \(bb\) rows

This compares two separately renormalized local four-dimensional
representatives, not their raw regulated graph integrands. Use the
contracted pure-SYM source, the selected chiral rigid ghost set to one,
and keep independent source transfer. The conclusion is for the **two-field
order-\(g^2\) row**, in the ordered matrix-color test \(E_{01},E_{10}\)
of the standard-gauge heat calculation. It does not establish matching
at \(g^3\), \(g^4\), with exterior hatted fields, or for general operators.

## Linear dictionary

On a Fourier mode \(e^{ip\cdot x}\), the two holomorphic derivative
symbols in both bases are
\[
d_1=p_0+ip_3,\qquad d_2=i(p_1-ip_2).
\]
The corresponding vector components are \(V_{+\dot1}=-iV_0+V_3\) and
\(V_{+\dot2}=V_1-iV_2\). Hence the common linear curvature is
\(f_{++}^{\rm lin}=d_1V_{+\dot2}-d_2V_{+\dot1}\).

Write \(c_{\rm H}\) and \(\lambda^{\ddagger-}_{\rm H}\) for the historical
heat coordinates and use unadorned symbols for the current BMHV
coordinates. The vector and barred gaugino are unchanged on the
subcomplex used here. The Stage 22/31 free transformation is
\(\partial_{+\dot a}c_{\rm H}-2\bar\lambda_{\dot a}\) on \(V_{+\dot a}\);
the current BMHV transformation is \(-\partial_{+\dot a}c-2\bar\lambda_{\dot a}\).
Thus \(c_{\rm H}=-c\). The linear curvature completions are
\[
\widehat f_{\rm H}=\lambda^{\ddagger-}_{\rm H}+\tfrac i2 f_{++}^{\rm lin}
=\tfrac i2\widehat f,\qquad
\widehat f=f_{++}^{\rm lin}+2i\lambda^{\ddagger-},\qquad
\lambda^{\ddagger-}_{\rm H}=-\lambda^{\ddagger-}.
\]
The two antifield expressions have identical free variation after this
conversion. In particular on the heat side the elementary antifield
varies as \(i(d_1\bar\lambda_{\dot2}-d_2\bar\lambda_{\dot1})\).
The replay checks the transformations on the full exported rows, not
just on the free class.

For the matrix test the bulk bilinear form is
\(\kappa(X,Y)=-\operatorname{tr}(XY)\). Thus
\(\kappa(E_{01},E_{10})=-1\) and the interacting block has
\(C_{\rm adj}=4\), from
\(\operatorname{Tr}_{\rm ad}(\operatorname{ad}X\operatorname{ad}Y)
=4\operatorname{tr}(XY)\) on \(\mathfrak{sl}_2\).
The center in the historical \(\mathfrak{gl}_2\) color representation
does not interact. The input of the historical export,
\(+\operatorname{tr}(\widehat f_{\rm H}^{\,2})\), is \(4bb\), since the
present \(bb\) is \(-\operatorname{tr}(\widehat f^2)/16\). Dividing
only the final result by four is necessary if reporting the \(bb\)
rather than historical source. A sign inferred by comparing the two
unconverted ghost coordinates is wrong.

## Local finite change of source

Below all two-field amplitudes and primitives are in the historical
source normalization and units \(g^2/(4\pi)^2\), with the ordered
color pairing applied. Let \(M\) be the free BV differential. The
common class representative is
\[
4\,[u(p)v(q)-v(p)u(q)]\,
 [c_{\rm H}(p)\widehat f_{\rm H}(q)-\widehat f_{\rm H}(p)c_{\rm H}(q)],
\quad u=p_0+ip_3,\quad v=p_1-ip_2.
\]
This is the whole ten-entry free class in
[the heat export](../../stage31/oneloop/out/covariant_bb_g2_free_ward.json).
It follows on the BMHV side by using
\(\bar\lambda_{\dot a}=(\partial_{+\dot a} c_{\rm H}-M V_{+\dot a})/2\)
in its four-dimensional \(g^2\) result, with the stated metric and
source scaling. The part involving \(M V_{+\dot a}\) is exact.

In heat coordinates the BMHV representative is this common row plus
the free variation of the following local two-field primitive, with
both assignments of the two exterior packets included:
\[
-4i\,(\partial_{+\dot a}\widehat f_{\rm H}) V_+{}^{\dot a}
+\tfrac{4i}{3}\,f_{++}^{\rm lin}\lambda^{\ddagger-}_{\rm H}
-\tfrac{2i}{3}\,V_{+\dot a}\partial_+{}^{\dot a}\lambda^{\ddagger-}_{\rm H}.
\]
The first term is the exact correction for the gaugino-to-ghost
replacement. The other two are the converted BMHV local BV primitive.
The heat representative is the same common row plus the variation
of the two stored **free_primitive** entries, the rational one and
the \(\log(3/2)\) one multiplied by \(\log(3/2)\). Therefore a finite
input redefinition taking the heat row to the BMHV row on this sector
is the BMHV primitive just displayed minus those two heat primitives.
This statement uses that the completed input is classically closed;
it is not a prescription for an independently renormalized outgoing
operator in other channels.

For example, on the \(c_{\rm H}(p)\lambda^{\ddagger-}_{\rm H}(q)\)
packet with \(p=(1,0,0,0)\), \(q=(0,1,0,0)\):
- the two raw local representatives are \(8/3+4\log(3/2)\) (heat)
  and \(2/3\) (BMHV, converted);
- their common projected coefficient is \(4\).
The raw difference is nonzero and its whole variation is accounted
for by the finite local source change. No identification of the heat
lower cutoff with dimensional \(\epsilon\) is made.

Run **node replay_heat_bmhv_bb_g2_transport.js**. It checks the
complete rational and logarithmic row on the 165 integer simplex
nodes, unisolvent for total degree at most three in the eight
external momentum components. It independently computes the free
variation on Cartesian vectors, ghosts, barred gauginos and the
gaugino antifield. It checks the two heat primitives, the converted
BMHV primitive, both free classes and the finite difference. This is
an exact local comparison, not a proof of a finite map of the full
interacting BV differential.
