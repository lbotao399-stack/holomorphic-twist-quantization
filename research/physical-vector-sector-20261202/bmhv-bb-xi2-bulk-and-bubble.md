# Two BV contributions to pure BMHV \(s_1(bb)\) at total rigid degree two

Consider the fresh off-shell row with exterior
\(\bar\lambda(p),\lambda^{\ddagger-}(q)\) in pure
\(\mathcal N=1\) SYM, at \(g^2\), before finite source matching.
Restore the commuting rigid ghost parameter \(t\) by
\(\xi=t\xi_0\) and set
\(\widehat f_A(t)=\kappa_{AB}\bar f_{++}^B+2it\lambda_A^{\ddagger-}\).
The insertion is \(O_b(t)=\kappa^{AB}\widehat f_A(t)\widehat f_B(t)/16\).
Here bars on the curvature and gamma matrices restrict their
external components to four dimensions, but \(d=4-2\epsilon\) in
the loop. All momenta are nonexceptional. We use the shifted
Feynman-gauge BMHV action in
[eq. (bmhv-full-action)](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex)
and the external spinor projection in
[the BMHV spinor lemma](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_dr_oneloop.tex).
The source remains the full homogeneous BV representative.

## 1. Bulk \(\Delta_0\): zero for the two-field \(t^2g^2\) primitive

Put \(\gamma_5\xi_0=\chi\xi_0\), \(\chi=\pm1\).
In the Majorana convention, \(\bar\xi_0\gamma_5=\chi\bar\xi_0\)
since \(C_d\) intertwines the transposed chirality matrix.
In the \(\lambda^\ddagger\) part of
\(\Delta_0=\{S_d,S_d\}_d/2\) the two rank-one terms with opposite signs
cancel:
\[
 -\xi_0(\bar\xi_0\slashed\nabla\lambda)
 +(\gamma_5\xi_0)(\bar\xi_0\gamma_5\slashed\nabla\lambda)=0 .
\]
Also \(\bar\xi_0\gamma^M\xi_0=0\): for a physical index use
chirality, and for a hat index use the antisymmetry of
\(\widehat C\Gamma^m\) on the common commuting hat spinor.
The possible cubic terminal with the external gaugino antifield
therefore uses
\[
 t^2\lambda^\ddagger\,
  (\gamma^M\gamma^N\xi_0)(\bar\xi_0\gamma_N\lambda)
\]
times the gauge connection. In the triangle with two linear
curvature legs at \(O_b\), the vector on this terminal is
**barred** (\(M=\mu\)): its other endpoint is the physical
curvature Hessian and the ordinary gauge covariance is diagonal
between bar and hat. For barred \(N\) the spin sum is identically
zero. Indeed in a Weyl block
\(\sum_\nu(\sigma^\nu)_{a\dot a}(\sigma_\nu)_{b\dot b}
\propto\varepsilon_{ab}\varepsilon_{\dot a\dot b}\),
and the two commuting chiral \(\xi_0\) components annihilate
their antisymmetric tensor. The common hat projection is only
an overall factor for this part; the internal fermion is not put
on shell. For hatted \(N=m\) the first spin factor, at the
projected exterior antifield, is proportional to
\(s_0^T\widehat C\Gamma^m s_0=0\) in the manuscript's notation
for the hat reference spinor. Thus the cubic terminal itself is
zero in this triangle, **before any integration or UV reduction**.

The endpoint census here is for the bulk term, not the whole
one-loop Ward identity. In a bridgeless one-loop graph each
vertex on the cycle needs two internal ends. The quadratic
\(\lambda^\ddagger\partial\lambda\) defect cannot meet this rule
with an exterior \(\lambda^\ddagger\), and an interior
\(\lambda^\ddagger\) or \(D^\ddagger\) has no ordinary shifted
covariance. The \(t^2D^\ddagger\lambda\lambda\) terminal cannot
supply the chosen exterior antifield. If \(t\lambda^{\ddagger-}\)
is supplied by \(O_b\), a \(t\)-linear bulk Fierz vertex has
only gaugino legs and cannot receive the remaining source vector
ends at \(g^2\). More explicitly a linear \(f\) at that source
leaves a bridge; a nonlinear \(f\) uses one \(g\) and leaves only
the cubic Fierz vertex, which has no vector slot. If the second
\(t\) instead comes from the gauge-fixing \(c'\lambda\) mixing,
the only ordinary \(g\)-vertex that could supply
\(\lambda^\ddagger\) is the BRST \(c\lambda\lambda^\ddagger\)
vertex. Neither it, the mixing, nor the Fierz defect supplies
an endpoint for the two barred vectors of the source.
These considerations remove the remaining bulk placements
in this row. So \( -\Delta_0 O_b/\hbar\) contributes zero to this
primitive \(t^2g^2\) projection; it is not an assertion about
marked insertions or finite subtraction terms.

## 2. A nonzero marked hat bubble with a source antifield

Next keep the unvaried \(2it\lambda^{\ddagger-}\) at the source
and vary the other letter literally. Write \(H_f\) for its
evanescent marked variation with \(t\) stripped:
\[
 H_{f,A}=-2i\Gamma^m(\widehat\nabla_m\lambda_+)_A,\qquad
 H^{\rm conn}_{f,A}=-2ig\, C_{ABC}\widehat V^B_m e_+\Gamma^m\lambda^C .
\]
Here \(e_+\) picks the physical chiral component and its hat
projection. Work in a \(\kappa\)-orthonormal basis. The
connection part has two propagating legs and makes a bubble
with the hat-vector gaugino current, leaving the antifield
at the mark. The derivative part would give one propagating
leg at the mark in this exterior placement; its momentum is
physical at a source bridge and its hat derivative does not
supply a primitive bubble.

The linearized ordinary action current, ordered with the
internal fermion on the left and the exterior fermion on the
right, is \(+g C_{DBF}\widehat V^B_m
\lambda^{DT}C_d\widehat\gamma^m\lambda_{\rm ext}^F\).
Its contribution in the Wick expansion is the negative of
this action coefficient. The usual two placements of the
linearized Majorana current cancel the half in the action.
With the ordered covariance \(-i\not k C_d^{-1}/k^2\), this
gives \(2g^2 C_{ABC}C_{CBF}=-2g^2 C_A^{\rm adj}\delta_{AF}\)
before the spin contraction. \(C_A^{\rm adj}\) denotes the
adjoint Casimir, not the free index on \(H_f\).

Let \(h=d-4\), and let \(p\) be the exterior gaugino momentum.
With \(\widehat\gamma^m=\gamma_5\otimes\Gamma^m\),
the term with one loop hat slash is odd; the remaining
contraction is \(-\chi h\,e_+\bar{\not k}\).
The loop numerator after the color and spin contractions is
therefore \(2\chi h g^2 C_A^{\rm adj}e_+\bar{\not k}\), with
denominator \(k^2(k-p)^2\). Its parameter mean is \(xp\):
\[
 \int \frac{d^d k}{(2\pi)^d}\frac{h\,\bar k_\mu}{k^2(k-p)^2}
 =h\,p_\mu\int_0^1dx\,x I_2\big(x(1-x)p^2\big)
 \longrightarrow -\frac{p_\mu}{(4\pi)^2}.
\]
No \(d=4\) substitution is made before the radial pole.
In the pinned physical component normalization
\(E_A=(\partial_{+\dot a}\bar\lambda^{\dot a})_A
     =\chi e_+\bar{\not p}\lambda_A\), as also follows from
\(s_0\lambda^{\ddagger-}_A=-iE_A\) and the same
\(C\gamma_5\) row used in \(H_f\).
The single-letter hat bubble is thus
\(-2g^2 C_A^{\rm adj} E_A/(4\pi)^2\).
Unlike the field-only row this multiplies the **unvaried source
antifield**. The two sides of \(O_b\) give equal contractions,
because that antifield is commuting in BV. The contribution
to the coefficient of \(t^2\) is
\[
 \boxed{\left.[t^2]s_1(O_b)\right|_{\text{source antifield, marked bubble}}
       =-\frac{i g^2 C_A^{\rm adj}}{2(4\pi)^2}\,
         \lambda_A^{\ddagger-}E^A .}
\]
This is one signed marked-insertion family, not the residual
after adding the entire Ward identity. In particular it cannot
be discarded by setting \(E=0\) in an off-shell calculation.

## 3. Remaining work in this row

The configurations with a gauge-fixing \(c'\lambda\) mixing
and an exterior antifield at the ordinary BRST vertex do not
have the same numerator as this source-antifield bubble.
Neither have they been shown to cancel it. Finite operator-map
terms in the chosen prescription must still be included before
identifying a full local representative. The attached
[exact replay](replay-bmhv-bb-xi2-bulk-zero.js) verifies the
barred chiral Clifford identity used in the bulk triangle in a
Majorana-compatible Euclidean Weyl basis.
