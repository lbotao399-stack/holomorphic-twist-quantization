# Pairing the regulated derivative Ward insertion before integration

We use the **direct-composite** prescription of the pinned manuscript:
the insertion is coupled linearly, the outgoing classical operator is lifted
with the same projected spinor and barred tensor choices, and the bulk,
incoming, and outgoing singular counterterms are the uniform *four-dimensional*
pole counterterms. No independent finite composite redefinition is made.
We distinguish this prescription from a larger problem with independent
source-partner counterterms or a different evanescent outgoing basis.

Let $s_d=\{S_d,-\}_d$ and let $s_0$ denote the classical four-dimensional
BV differential and its projected lift on local outputs. For
$\widehat f_A=f_{++,A}+2i\lambda^{\ddagger-}_A$ with the lower-index
normalization of the manuscript, use the source
$$-\tfrac14\left((\nabla_{+\dot1}\widehat f)_A\widehat f_B
           -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\right).$$
The fixed rigid ghost is stripped in the following formulas. Define the
evanescent insertion $E_A=-2i\Gamma^m(\widehat\nabla_m\lambda_+)_A$,
where $m$ is hatted. The elementary identities follow from the pinned
[action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex#L490)
and the [projected letter lemma and extraction formula](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_dr_oneloop.tex#L161):
$s_d\widehat f_A-s_0\widehat f_A=E_A$, including its elementary
antifield terms, and $s_dV_{+\dot1}-s_0V_{+\dot1}=0$. For the latter
identity, the vector index is barred, so the rigid variation contracts
the unmodified barred gamma matrix against the fixed spinor projection.
The gauge-variation of the barred vector is the same full covariant
derivative of the gauge ghost in both lifts.

With the coadjoint convention for the lower index, the graded Leibniz
rule applied to the connection gives
$$
(s_d-s_0)(\nabla_{+\dot1}\widehat f)_A
=(\nabla_{+\dot1}E)_A+
g C^C{}_{AB}((s_d-s_0)V^B_{+\dot1})\widehat f_C
=(\nabla_{+\dot1}E)_A .
$$
No integration by parts in the insertion momentum is needed.
For example the ordinary gauge transformation of the differentiated
letter is $s_{\rm gauge}(\nabla_{+\dot1}\widehat f)_A =
g C^C{}_{AB}c^B(\nabla_{+\dot1}\widehat f)_C$: the ghost derivative
from $\nabla_{+\dot1}s_{\rm gauge}\widehat f$ is canceled by
$g C^C{}_{AB}(s_{\rm gauge}V^B_{+\dot1})\widehat f_C$.
The rigid connection variation on each differentiated site is obtained
by replacing $s_{\rm gauge}V$ in this latter term by
$-2\bar\lambda_{\dot1}$. In both cases the $\widehat f$ factors still
contain their antifields. The full
elementary difference on the source is therefore
$$-\tfrac14\left((\nabla_{+\dot1}E)_A\widehat f_B
  +(\nabla_{+\dot1}\widehat f)_A E_B
  -E_A(\nabla_{+\dot1}\widehat f)_B
  -\widehat f_A(\nabla_{+\dot1}E)_B\right).$$
In particular the ordinary gauge variation, the rigid variation of the
barred source connection, and their elementary-antifield companions are
common local vertices. This is a finite-$d$ equality *before* Wick
contraction. Dressing the common ordinary gauge output by a rigid
ghost–gaugino mixing does not evade the cancellation: the same quadratic
mixing acts on both copies. Consequently the ordinary primitive
logarithms in the [two explicit outgoing tables](finite-collinear-outgoing.md)
cancel with their identical oppositely signed copies, not against a
new adjusted local number.

## What is fixed on the projected component

At one rigid ghost, the only bulk defect vertex is the cubic gaugino
vertex. It has no bridgeless contribution in the one-gaugino/two-vector
projection: its two cycle ends must be fermions. Before reaching an
all-vector source, each of the two paths on the cycle must convert to a
vector at an ordinary gaugino–gluon vertex, which leaves an *external*
gaugino at each conversion. Only one external gaugino exists. The
quadratic rigid ghost mixing cannot accompany this defect at one rigid
ghost because it would supply a second rigid ghost. The quadratic
rigid-ghost antifield defects likewise do not enter this sector.
Elementary source antifields are external variables, not propagating
fields, and can be set to zero *after* the paired elementary identity.

The particular bulk finite restoration displayed in the manuscript's
one-loop extraction depends on $V$ and the gluino antifield. Its
antibracket with this source vanishes since the source also only uses
$V$ and the gluino antifield and neither contains their corresponding
canonical partners. By the manuscript's stated uniform projected
pole-cancellation identity, its singular tree bracket has no finite
remainder. This last step uses that identity as a scheme hypothesis
for the direct open-color insertion; it is **not** a computation of
independent source-spurion counterterms.

The remaining cut graphs are then precisely the marked ordinary derivative
and marked connection graphs. Direct nonexceptional integration of their
mixed coefficient gives $+2$ for each group when the derivative sits at
$A$. Both shapes show no non-evanescent finite terms or logarithms in the
difference. A rotation by $\pi/2$ about color 3 exchanges colors 1 and 2
with one minus sign and preserves all three exterior colors. Since both
source letters are even, its action proves the site-$B$ answer is the
negative of the site-$A$ answer on this component.

Under the foregoing hypotheses the projected mixed coefficient is
therefore $+8g^3/(4\pi)^2$ for the source normalization above. If
$b_A=-\widehat f_A/4$, the literal relative operator
$(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B$ is minus one quarter
of that source, so its corresponding coefficient is $-2g^3/(4\pi)^2$.
For either number, the exterior factor is
$\bar\lambda^3_{\dot1} V^3_{+\dot1}(p_1)V^3_{+\dot1}(p_2)
(p_1)_{+\dot2}(p_2)_{+\dot2}$ at $A=1,B=2$.
The earlier finite outgoing exchange is an allowed change of composite
scheme, not an extra term to include in this prescription.

This does not determine the general open-color $g^3$ tensor, higher
derivatives at three-field order, or full matching with independently
renormalized source partners. It makes the same component unconditional
only if the stated projected pole identity and the manuscript's bulk-bridge
cancellation are independently validated for the chosen source. The
nonexceptional replay verifies the marked-loop part without using either
tree-counterterm claim.

Run **OPENBLAS_NUM_THREADS=1 python replay_outgoing_finite_collinear.py
marked-A-partial 1 2 4** and repeat with **marked-A-connection** and
the shape **1 3 8**.
