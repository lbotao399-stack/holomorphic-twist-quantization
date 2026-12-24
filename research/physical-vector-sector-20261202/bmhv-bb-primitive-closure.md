# Closing the primitive BMHV source-insertion census

This is a **primitive** graph index at one loop for the normalized
\(O_b=\kappa^{AB}\widehat f_A\widehat f_B/16\), not yet a
complete renormalized off-shell \(s_1(bb)\). Use the
[pinned shifted action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex),
the usual Feynman gauge and \(d=4-2\epsilon\), with
\(\xi=t\xi_0\) and \(a=a^\ddagger=0\).

## Remaining cubic rigid-degree rows

The [Cartan census](bmhv-bb-local-channel-census.md) permits
\(D^\ddagger\lambda^\ddagger(\partial,V)\) and
\(W\lambda^\ddagger\) at \(t^3\). In each case the
gaugino antifield is the right antifield \(\chi\):
the vector or derivative is a right doublet and the required
dotted singlet excludes the left antifield. Here
\(W=V^\ddagger+\partial c'\). Denote the linear source mark
by \(M\), its possible connection completion by \(M_H\),
the ordered ghost–gaugino mixing by \(X\), the ordinary
\(g C c\lambda\chi\) terminal by \(B_\chi\), and the rigid
\(g C D^\ddagger V_M\bar\xi\gamma_5\gamma^M\lambda\)
terminal by \(U\). The rigid action vertices with exterior
\(\chi\) vanish: \(S^{MN}\xi\) either preserves left chirality
or has a single hat matrix on the common reference,
and \(\gamma_5\xi\) is left. The actual quadratic bulk
defect with exterior \(\chi\) is identically zero by the
[same projection](bmhv-bb-quadratic-ghost-closure.md).

For \(D^\ddagger\chi\) the marked graph must have \(M,U,B_\chi,X\)
at the two-leg level. A single \(g C c D D^\ddagger\)
terminal cannot route its internal \(D\): the only other
candidate is the rigid \(D\lambda^\ddagger\) terminal and
its exterior \(\chi\) coefficient is zero. The two
vector ends at \(M,U\) must connect. The marked
fermion path ends at \(B_\chi\) or \(X\). At \(g^3\) the
one additional physical exterior vector can dress an ordinary
path or come from the nonlinear source; it cannot change the
species of either end along a path. With any fermion current
of exterior barred vector on the marked path, the parity
argument of the [quadratic opposite-chirality row](bmhv-bb-quadratic-ghost-closure.md)
continues to hold: at \(B_\chi\) opposite chirality requires
an even number of hatted slashes, and at \(X\) the collapse
leaves the same chirality and also an even number. Both leave
only \(M\)'s or \(M_H\)'s single hat factor, hence zero.
An unvaried \(\theta=\lambda^{\ddagger-}\) source factor
cannot supply exterior \(\chi\). The bulk terminal
\(\Delta_0^{(2)}|_{D^\ddagger}\) with exterior \(D^\ddagger\)
has two fermion ends; \(B_\chi\) and \(X\) use only fermion
or ghost edges and cannot supply a vector connection to the
unvaried source. An exterior barred vector at an ordinary
vertex does not change this conclusion.

For \(W\chi\) the only marked cycle has \(M,B_\chi,B_W,X,X\),
where \(B_W=-g C VcW\) (with the \(W\) in its action order).
The rigid \(W\lambda\) and derivative BRST \(Wc\) vertices
with exterior \(W\) are bridges. The marked vector joins
\(B_W\); each of its and \(B_\chi\)'s \(c\) edges pairs to
one \(X\). If the marked fermion ends at \(X\) it collapses to
the same-chirality single-hat zero. If it ends at \(B_\chi\),
one barred slash is needed and the mark again leaves one hat
matrix. No other terminal of a quadratic bulk defect is
compatible with the exterior antifields. In either row
a degree-one bulk Fierz terminal would require an exterior
gaugino, which is absent. This proves the last \(t^3\)
primitive zeros at generic physical external momenta.

## Primitive channel index

| Rigid degree | Primitive result and scope |
|---|---|
| 0 | No marked or bulk-defect term: the degree-zero gauge variation of \(O_b\) is zero as an invariant scalar, with \(\Delta_0|_{t=0}=0\). |
| 1, fields | [Stage 36 field rows](bmhv-bb-stage36-exact.md), including the [two-leg direct check](bmhv-bb-xi2-curvature-terminal.md); the additional three-gaugino field row is [zero](bmhv-bb-linear-ghost-first-triangle.md). |
| 1, ghost–antifield | \(g^2\) and \(g^3\) nonzero at generic local momenta; [two-leg triangle](bmhv-bb-linear-ghost-first-triangle.md), [one-vector dressing](bmhv-bb-linear-ghost-g3.md), [two-vector \(g^4\) cancellation](bmhv-bb-linear-ghost-g4.md). |
| 2 | \(\theta\bar\lambda\) degree \(g^2\) and [one-vector](bmhv-bb-g3-ordinary.md) degree \(g^3\) (including its [two spectators](bmhv-bb-g3-spectators.md)); the other candidates are [zero](bmhv-bb-quadratic-ghost-closure.md). |
| 3 | All primitive rows vanish: the two proved above and [auxiliary/ghost-antifield rows](bmhv-bb-higher-auxiliary-ghost.md). |
| 4 | [Both primitive rows zero](bmhv-bb-higher-auxiliary-ghost.md). |
| \(\ge 5\) | No local candidate with the required dimension and ordinary ghost number. |

Neither this table nor the higher-leg cancellation allows
one to discard an isolated nonzero off-shell field tensor as
\(s_0\)-exact. The eventual complete answer still has to specify
the source renormalization convention, include its separate
\(s_0\)-variation/transport terms and bulk counterterm accounting,
and check the renormalized Ward identity in the common external
insertion basis.


## Lowest-coupling Ward cross-check at nonzero transfer

There is an independent sign check on the \(g^2 t\) ghost–antifield
triangle. In the field row use the established momentum notation
\(T_3=-i[L(q)\cdot V(p)]E(q;\bar\lambda(q))\) and
\(E(r;\bar\lambda(q))=ir_{+\dot a}\bar\lambda^{\dot a}(q)\).
The only linear BRST variation of the \(g^2t\) fields comes
from \((-2/3)T_3\), in the established units
\(g^2 C_{\rm adj}/[16(4\pi)^2]\): the other terms involve
the transverse factor \(L(p)\cdot V(p)\).
Using \(s_{\rm BRST}V(p)=-ip c(p)\) gives
\[
 +\frac{g^2 C_{\rm adj}}{24(4\pi)^2}
    L(q)\cdot p\;c(p)E(q;\bar\lambda(q)).
\]
In the pinned gauge the linear identity
\(Q_-\bar f_{++}^{(1)}=-2E\) and
\(\widehat f=\bar f_{++}+2it\lambda^{\ddagger-}\)
give \(s_{\rm BRST}\lambda^{\ddagger-}=-iE\).
Its action on the independent triangle amplitude is
\[
 +\frac{g^2 C_{\rm adj}}{24(4\pi)^2}
    L(q)\cdot p\;E(q;\bar\lambda(q))c(p).
\]
The two expressions cancel because the ghost and gaugino
equation are both odd. This checks the coefficient and the
exterior ordering without setting \(p+q=0\). It does not
substitute for the Ward check of the full interacting polynomial.
