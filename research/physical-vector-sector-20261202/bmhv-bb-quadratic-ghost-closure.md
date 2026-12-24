# Completion of the primitive quadratic rigid-ghost channel list

This note supplements the [local census](bmhv-bb-local-channel-census.md)
and [two-gaugino auxiliary row](bmhv-bb-dagger-lambda-plus.md) in
the [pinned shifted BMHV action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
Take \(\xi=t\xi_0\), physical barred exterior momenta and the
article's common hat reference projection. Let \(\theta\) denote
the left gaugino antifield component \(\lambda^{\ddagger-}\) that
occurs in \(O_b\), and \(\chi_{\dot a}\) the right gaugino
antifield component (the dual of the right gaugino slot).
The symbol \(\lambda_+\) means an exterior left gaugino.
None of the statements below uses axial \(R\) invariance.

## 1. Opposite-chirality antifield/gaugino row

The primitive \(t^2\) exterior \(\chi_{\dot a}\lambda_+\) coefficient
at \(g^2\), and its three-leg counterpart with one barred vector at
\(g^3\), vanish at the integrand level. These are **not** the
nonzero \(\theta\bar\lambda\) amplitudes.

The \(t^1\) antifield vertex \( (S^{MN}\xi)_{\chi}F_{MN}\)
vanishes directly on exterior \(\chi\): two barred or two
hatted gammas preserve physical chirality, and one of each
leaves a single hat matrix between \(\xi_0\) and \(\chi\).
The other rigid gaugino-antifield vertex has
\((\gamma_5\xi)_{\chi}=0\). An unvaried \(t\theta\) source cannot
supply exterior \(\chi\); the two gauge variations of
the invariant source cancel. Thus any marked graph must use
\((s_d-s_0)\widehat f\) on one curvature, the ordinary
BRST terminal \(g C c\lambda\chi\), and one ordered
\(X=+i(\partial_M c')\bar\xi\gamma^M\lambda\) mixing.
If exterior \(\lambda_+\) sits on the evanescent mark, the
physical momentum kills the hat derivative or the common reference
kills the single connection hat gamma. Otherwise it sits at
the gauge–gaugino current \(J\), which is the unique cycle
vertex that exchanges a vector end for a fermion end. Hence the
fermion-starting path of the marked source meets either the
BRST terminal or the mixing, possibly after a fermion current
with exterior barred vector. The remaining insertions on vector
or ghost edges do not affect this path.

Write \(K=\Gamma\cdot\hat k\) for the hatted slash.
If the marked path reaches the BRST terminal, its endpoints have
opposite physical chirality; the color interaction at the
terminal does not insert a gamma matrix. With \(r\) exterior-vector
currents on this path there are \(r\) barred vertex gammas and
\(r+1\) slashes. If \(m\) slashes are hatted,
\(2r+1-m\) must be odd, so \(m\) is even. The hat slashes
reduce in pairs to scalars, leaving the unique mark factor \(K\)
(linear mark) or \(\Gamma^m\) (connection mark). If the path
reaches the mixing, collapse the neighboring propagator against
its mixing slash. The endpoints now have equal chirality;
there are \(r\) current gammas and \(r\) remaining slashes, so
\(2r-m\) must be even. Again the unique rank-one mark survives
and projects to zero. All hatted momenta on the path are equal
up to sign because exterior momenta are barred. Transpose or
Wick-sign choices therefore cannot change either null result.
The nonlinear source at this valence has at most one exterior
barred vector; the same argument applies to its two internal
ends. The two-leg source is necessarily linear-linear.

The exterior right-antifield projection of the actual quadratic
bulk defect vanishes even with internal gaugino and vector
legs. The terms proportional to \(\xi,\gamma_5\xi\) are left
and \(\bar\xi\gamma^N\xi=0\) in all directions. The remaining
\((\gamma^M\gamma^N\xi)_{\chi}(\bar\xi\gamma_N\lambda)\)
requires exactly one barred and one hatted index in the first
factor; the single hat matrix in that factor alone kills it.
For the degree-one bulk Fierz term, an exterior gaugino must
be emitted there to leave two cycle ends. A degree-one
ordinary rigid \(\chi\) terminal is zero as above.
Attaching \(\chi\) at the BRST terminal with one mixing, as
required by rigid-degree counting, leaves no vertex that converts
the vector ends of the unvaried source into fermions or ghosts:
\(J\) has no remaining exterior gaugino to emit. Exterior
barred vectors and the corresponding ordinary insertions
preserve the species of both cycle ends. Such bulk terms
therefore cannot join the source on a primitive cycle.

## 2. The degree-two gauge-ghost and two gaugino antifield row

The only Cartan possibility is the local, derivative-free
\(g^3t^2\,c^A\theta^B\theta^C\) term. This row cancels **after
the two exterior \(\theta\) assignments are combined**, rather
than each oriented graph necessarily vanishing. Here is the
diagram-level rationale.

Write \(M\) for the linear marked source with one vector and
one gaugino end, \(H_\theta\) for the connection hat mark with
an exterior \(\theta\), \(B=g C c\lambda\theta\), \(R\) for
the rigid \(VV\theta\) curvature terminal, and \(F\) for the
Faddeev–Popov current with exterior \(c\).
The only marked families with these exterior legs are:
- \(H_\theta,B,F\) (triangle);
- \(M,B,F,R\) (one cycle with four vertices);
- \(M,B,X,B,F\) (one cycle with five vertices); the orientation
  in which the mark ends at \(X\) is already zero.

For the first family a linear hat derivative in place of
\(H_\theta\) gives a bridge, not another primitive diagram.
The two antifield legs on ordinary BRST action vertices require
their ghosts on the cycle, so the external \(c\) is at \(F\).
With one rigid terminal \(R\), the other antifield still
requires \(B\); when neither antifield is at the source or \(R\),
both are at \(B\)'s and the second rigid order is on \(X\).
There is no degree-zero \(\Delta_0\). A cubic Fierz bulk
insertion at degree one cannot lie on any of these cycles,
since none of its three fermion slots is exterior. The degree-two
bulk candidate would be \(S,B_2,B,F\), with \(B_2\) the
gaugino-antifield defect and \(S\) the unvaried two-curvature
source. It obeys the same color cancellation below; a bulk
derivative-only terminal with an exterior antifield has just
one dynamical end.

Every colored cubic vertex is a structure constant, and every
quadratic vertex or marked factor not already cubic has the
adjoint metric. Shrinking the quadratic color factors in
any of these cycles gives, up to orientation sign,
\(\operatorname{tr}_{\rm adj}(T_A T_B T_C)\), with \(T_A\)
the adjoint action in an orthonormal invariant basis. In
particular this conclusion also applies to the bulk candidate
without needing to separately reduce its spin tensor. Since
\(T_A^\mathsf{T}=-T_A\) and trace is cyclic,
\[
 \operatorname{tr}_{\rm adj}(T_A T_B T_C)
 =-\operatorname{tr}_{\rm adj}(T_A T_C T_B).
\]
No symmetric three-index color tensor occurs in these graphs.

To use this identity at nonexceptional transfer, first isolate
the derivative-free local UV Taylor term of each evanescent
one-loop integral, with an auxiliary positive mass in that
Taylor integral only. The momentum dependence of its coefficient
is constant: the difference of exterior momentum assignments
improves the superficial logarithmic degree, and its
UV-finite evanescent part vanishes as \(\epsilon\to0\).
The generic off-shell remainder is infrared finite; on the
mixed path the two equal pre-collapse momenta are reduced
by the exact \(X\)-slash cancellation before applying the
power count. There are no one-loop subdivergences in a
primitive graph. Swapping the two same-component, **even**
exterior antifields brings no Grassmann sign and leaves the
same local spin coefficient. Their two antisymmetric color
factors cancel. This includes both possible assignments of
the \(\theta\) supplied by a source spectator, and is not a
claim that either single assignment has zero \(1/\epsilon\)
residue or finite part.

Combining with the earlier notes, the primitive \(t^2\) list
now has one nonzero family, the \(\theta\bar\lambda\) projection
and its one-vector dressing. This statement does not identify the
finite off-shell source-transport terms or replace the
renormalized Ward-identity audit.
