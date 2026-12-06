# Nonlinear antifield and bulk pole cancellation on an SU(3) witness

Use the pinned physical-projected Majorana BMHV conventions for
the first relative holomorphic derivative of the two-\(b\)
source. This is an ordinary \(1/\epsilon\) comparison, not a
finite \(s_1\) result. The [double-longitudinal test](open-derivative-incoming-vector-full-pole.md)
does not see the lower incoming antifield pole; this test makes
only one vector longitudinal and retains the nonlinear term.

## The lower pole on an antisymmetric color pair

Let \(A,B\) be the open input colors and \(C,D\) the lower
antifield and vector colors. Let \(a,b\) denote their
respective \(+\dot1\) momentum components. With a compact
simple Lie algebra and orthonormal color metric, put
\[
 I_{AB,CD}=\delta_{AC}\delta_{BD}-\delta_{AD}\delta_{BC},
 \qquad J_{AB,CD}=\sum_i C_{ABi}C_{CDi}.
\]
After omitting the common \(i\lambda_{\rm engine}^{\ddagger-}
[(p)_{+\dot2}V_{+\dot1}-(p)_{+\dot1}V_{+\dot2}]\), where \(p\) is
the vector momentum, the directly integrated
[lower pole](open-derivative-incoming-antifield-quadratic.md) reduces to
\[
 -\frac{C_{\rm adj}(27a-26b)}{12} I
 -\frac{3a-2b}{4}J .
\]
The Casimir identity combines the two metric groups of the
original answer; Jacobi gives the remaining bracket group.
With a factor \(1/2\) on ordered-pair contractions, \(I\) acts as
the identity and eigenvalues of \(J\) are \(C_{\rm adj}/2\) on
the image of the transpose of the bracket, and zero on the
bracket kernel. The respective eigenvalues of the lower pole
coefficient are therefore \(C_{\rm adj}(-63a+58b)/24\) and
\(-C_{\rm adj}(27a-26b)/12\). The latter cannot be tested in
\(SU(2)\). The exact checker compares with the original raw
graph-color table on all \(8^4=4096\) \(SU(3)\) assignments.

## A signed, single-longitudinal Ward test

Take inputs \((T_3,T_8)\) and exterior gluino/vector/vector
colors \((T_2,T_1,T_8)\) with \(T_a=\lambda_a/2\) and real
bracket \([X,Y]_{\rm matrix}/i\). Choose \(V^{(1)}=p_1\)
but leave the second vector unrestricted. Let \(q,p_1,p_2\)
be the independent exterior gluino and vector momenta and write
\[
 a=(q+p_1)_{+\dot1},\quad b=(p_2)_{+\dot1},\quad
 E_1=(p_1)_{+\dot2}\bar\lambda_{\dot1}-(p_1)_{+\dot1}\bar\lambda_{\dot2},
 \quad
 F_2=(p_2)_{+\dot2}V^{(2)}_{+\dot1}-(p_2)_{+\dot1}V^{(2)}_{+\dot2}.
\]
The lower antifield Euler variation joins the first vector and
the gluino with \(C_{312}=1\), sending \(q+p_1\) into the
antifield slot. The other attachment vanishes since its spectator
curvature is zero (also \([T_8,T_2]=0\)). The signed Euler vertex
is obtained from the Majorana cubic tensor: the transpose
from differentiating the second gaugino slot has a minus sign
from the odd fields and another from antisymmetry in color.
Thus it contributes \(-ig E_1\) with the stated color. The
common \(i\) in the lower source then enters with net positive
sign. All entries below are in \(tg^3/[(4\pi)^2\epsilon]\).

| Entry | Coefficient of \(E_1F_2\) |
| --- | ---: |
| Incoming field + three-exterior antifield − outgoing partners | \((21a-20b)/4\) |
| Incoming lower antifield via nonlinear Euler variation | \(-(27a-26b)/4\) |
| Source-sector sum | \(-3(a-b)/2\) |
| Bare bulk pole bracket | \(+3(a-b)/2\) |
| Total | \(0\) |

The bulk entry is independently obtained from the pinned bulk
canonical/coupling pole, not fitted to the source-sector remainder.
In the [bulk convention](../bmhv-bb-full-renormalized.md), its
counterterm is obtained by applying the coupling derivative
\(-\tfrac32 g\partial_g\) and the canonical rescaling to the
action. On source slots the canonical weights for the physical
vector and the minus gaugino antifield are both \(+1/2\).
The quadratic source has weight \(+1\); the cubic has weight
\(+3/2-3/2=0\). The projected tree \(s_0\) of the relative
covariant source vanishes: the only rigid connection term uses
the zero linear curvature of the first vector or the zero
commutator \([T_2,T_8]\). The weight operator preserves this
zero. By commuting the weight operator with \(s_0\), and using
the opposite sign of the bare pole relative to the counterterm,
the bare bulk entry on this test is \(+C_{\rm adj}s_0\) of the
quadratic source. Its tree coefficient before varying the
antifield is \(i(a-b)/2\) times the antifield and spectator
curvature: the physical one-slot curvature is \(F_2/2\) in
this engine and the two source derivatives give \(ia-ib\).
Since \(C_{\rm adj}=3\), this gives the entry shown.

This matches a rank-two, noncommuting, single-longitudinal
projection at arbitrary source transfer in the stated ordinary
source/bulk comparison. It is not the unrestricted Ward
identity; it tests a color channel absent in \(SU(2)\).
In particular it does not determine any barred finite integral.

The [exact checker](check-open-derivative-su3-single-longitudinal.py)
takes the existing output directory with the assembled incoming
ordinary plain and connection tables, lower and upper antifield
tables and outgoing rigid and shifted gauge tables. Use the same
pinned engine path as for the incoming three-vector check.
