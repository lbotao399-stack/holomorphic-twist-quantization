# Full one-loop s_1(bb) in the physical-projected BMHV MS-bar representative

Fix the [pinned BMHV action and antibracket](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex),
ordinary shifted Feynman gauge, \(d=4-2\epsilon\), its particular
bulk symmetry-restoring counterterm, and uniform four-dimensional
projected \(\overline{\mathrm{MS}}\), with no extra finite source
redefinition. Use \(\xi=t\xi_0\), with the translation ghost and
its antifield zero, and \(\widehat f_A=f_{++,A}+2it\lambda^{\ddagger-}_A\),
\(bb=\kappa^{AB}\widehat f_A\widehat f_B/16\).
The [bulk Ward completion and direct-amplitude audit](bmhv-bb-bulk-census.md)
close the contracted row in this particular prescription. The full
projected local result is
\[
\boxed{
s_1(bb)=\frac{g^2 C_{\rm adj}}{16(4\pi)^2}\left\{
 4t\,(\nabla_{+\dot a}\widehat f)^A\bar\lambda_A^{\dot a}
 + it\,s_0\left[
 \frac43 f_{++}^A\lambda^{\ddagger-}_A
 -\frac23 V^A_{+\dot a}(\nabla_+^{\dot a}\lambda^{\ddagger-})_A
 +\frac g2 C^E{}_{CD}V^C_{+\dot a}V_+^{\dot aD}
           \lambda^{\ddagger-}_E
 \right]\right\}.
}
\]
The parameter \(t\) commutes with \(s_0\); set \(t=1\) in the
article's fixed-supercharge notation. This is an off-shell local
identity, not modulo total derivatives, and makes no claim for
exterior hat components or arbitrary finite source scheme changes.

## Polynomial and Ward identity

The physical action gives
\[
\begin{aligned}
 s_0V_{+\dot a}&=-\nabla_{+\dot a}c-2t\bar\lambda_{\dot a},\\
 s_0\lambda^{\ddagger-}&=g[c,\lambda^{\ddagger-}]
                         -i\nabla_{+\dot a}\bar\lambda^{\dot a},\\
 s_0\bar\lambda&=g[c,\bar\lambda],\quad
 s_0c=\tfrac g2[c,c],\quad s_0\widehat f=g[c,\widehat f].
\end{aligned}
\]
The second identity also follows from the projected curvature
and its antifield completion. Here the invariant pairing
identifies adjoint and coadjoint components.

The degree-one field restriction matches each order of the
[Stage 36 records](bmhv-bb-stage36-exact.md), including \(g^3\)
in the original local momentum monomials rather than modulo a
total derivative. The [updated exact replay](replay-bmhv-bb-stage36-exact.js)
structurally checks every color contraction on the recorded
fields: 14, 118 and 672 distinct color terms at exterior degree
2, 3 and 4 are connected trivalent color graphs with one cycle
after eliminating Kronecker factors and contracting the source.
Each tree branch meeting the cycle is a nested commutator of
adjoint generators, so every color coefficient expands into
trace words with one factor per exterior slot. The same holds
for the target tensors by \(\mathrm{tr}_{\rm adj}(T_AT_B)
=-C_{\rm adj}\kappa_{AB}\). There is one trace word up to cyclicity
and transpose at two and at three slots, and at most three
at four slots. On \(SU(2)\) the choices of exterior colors
\((1,1,2,2),(1,2,1,2),(1,2,2,1)\) give the matrix
\(\left(\begin{smallmatrix}1&1&0\\0&1&1\\1&0&1\end{smallmatrix}\right)\),
with determinant 2. Thus the exact test is faithful on the
universal trace space, including the symmetric fourth-order
part; it is not a fit relying on only two groups. The older
\(SU(3)\) replay is retained. This uses the stored loop
integrals as inputs and is not a re-evaluation of every field
integral. The semisimple case separates by factor; an abelian
factor has no interacting adjoint-loop term.

The ordinary ghost terms of the boxed expression, after
removing the overall \(g^2 C_{\rm adj}/[16(4\pi)^2]\), are
\[
 it\left[
 \frac23(\partial_{+\dot a}c^A)
             \partial_+^{\dot a}\lambda^{\ddagger-}_A
 -\frac g3 C_{ABC}\lambda^{\ddagger-,A}
             (\partial_{+\dot a}c^B)V_+^{\dot a C}\right].
\]
In particular the \(g^3\) coefficient is \(2/3-1=-1/3\)
from the two inhomogeneous gauge variations in the primitive.
This matches the [two-leg triangle](bmhv-bb-linear-ghost-first-triangle.md),
[one-vector result](bmhv-bb-linear-ghost-g3.md) and
[two-vector cancellation](bmhv-bb-linear-ghost-g4.md).
The degree-two rigid terms, in the same units, are
\[
 it^2\left[
 \frac{20}{3}(\partial_{+\dot a}\lambda^{\ddagger-,A})\bar\lambda_A^{\dot a}
 -\frac83\lambda^{\ddagger-,A}\partial_{+\dot a}\bar\lambda_A^{\dot a}
 -10g C_{ABC}\lambda^{\ddagger-,A} V^B_{+\dot a}\bar\lambda^{\dot a C}
 \right].
\]
In the middle term the derivative is ordinary, not covariant.
They match the independent [two-leg](bmhv-bb-xi2-curvature-terminal.md)
and [vector dressing](bmhv-bb-g3-spectators.md) calculations.
No larger rigid degree occurs, in agreement with the
[primitive census](bmhv-bb-primitive-closure.md).
The class term is independently closed because its nongauge
variation contracts \([\bar\lambda_{\dot a},\widehat f]\)
with \(\bar\lambda^{\dot a}\); the two odd gauginos' dotted
contraction is symmetric in color. The other term is
closed by \(s_0^2=0\). The [exact local-jet replay](replay-bmhv-bb-final-ward.mjs)
checks the full assembly and Ward identity on 150 Gaussian-integer
monomials in \(SU(2)\), with no equations of motion, total
derivative quotient or zero-transfer identification.

## Source and bulk subtraction

Write \(\widehat\epsilon=\frac{g^2 C_{\rm adj}}{(4\pi)^2}
(1/\epsilon-\gamma_{\rm E}+\log4\pi)\) for the pinned one-loop
subtraction coefficient. The bulk pole action divided by this
coefficient is \(-\tfrac32 g\partial_g S+\{S,F\}\), with
\(F=-\tfrac12\widehat{\mathcal N}_V+\tfrac12\mathcal N_\lambda
-\mathcal N_c-\tfrac12\mathcal F_{D^\ddagger\lambda^\ddagger}\)
as in the pinned action. The local singular Ward identity
then gives
\[
 \frac{(bb)_{1,\mathrm{sing}}^{\mathrm{CT}}}{\widehat\epsilon}
   =-\tfrac32 g\partial_g(bb)-\{F,bb\}+\text{closed source term}.
\]
Indeed \(s_0(bb)=0\), its \(g\)-derivative, and the Jacobi
identity verify cancellation of the two tree singular brackets.
This is the counterterm, with the opposite sign to the bare pole.
The outgoing tree source \(s_0(bb)\) is identically zero.

The closed term in these source quantum numbers is a multiple of
\(bb\) for a simple factor. At rigid degree zero the left weight
two and dimension four leave only vector/derivative slots.
At a point the independent gauge-parameter jets eliminate all
symmetrized connection derivatives; covariant jets are curvature
and its covariant derivatives. A single adjoint jet cannot be
traced, and the only two-curvature scalar with this highest left
weight is \(f_{++}^2\). A second completion with no degree-zero
term could start at \(t\) with a left antifield and two
vector/derivative slots, or at \(t^2\) with two left antifields.
Ordinary BRST replaces the left antifield by the gaugino
equation, and independent jets of that equation force these
coefficients to vanish (pointwise, including derivatives of the
antifield, not only after integrating the source). Higher rigid
degrees exceed the dimension budget of negative ghost slots.

The incoming vector pole records have bare pole/tree ratios
\(-4\widehat\epsilon,-3\widehat\epsilon\) at two and three
vectors. The [exact replay](replay-bmhv-bb-stage36-exact.js)
with optional third input \(\texttt{ct\_offshell.json}\)
checks both off shell. The former fixes the closed term to
\(3bb\); the latter is independent confirmation.
In the pinned shifted polarization \(\{F,V\}=-V/2\) and
\(\{F,\lambda^{\ddagger-}\}=-\lambda^{\ddagger-}/2\), and
the mixed generator has zero source bracket. Thus
\[
 \boxed{(bb)_{1,\mathrm{sing}}^{\mathrm{CT}}
  =\frac{\widehat\epsilon}{16}\left[
       4\kappa^{AB}\widehat f_A\widehat f_B
       -2\kappa^{AB}\widehat f_A f^{(2)}_{++,B}\right].}
\]
Here \(f^{(2)}_{++}\) is the commutator part. Its four-vector and antifield pole entries were originally inferred
from the local closed-source equation and the incoming vector residue;
they were subsequently verified by independent [four-vector](bmhv-bb-quartic-source-pole.md)
and [antifield](bmhv-bb-antifield-incoming-poles.md) loop integrations. The singular brackets cancel as local
physical slots using the projected Laurent-residue coefficient.
Alternative evanescent extensions that induce a finite local
source term are different finite conventions.

The [pinned extraction theorem](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_dr_oneloop.tex)
then identifies the primitive local result with the renormalized
one in this representative. The particular finite restoration
is a functional of \(V\) plus the square of
\((\gamma_5\xi)_\alpha\lambda^{\ddagger\alpha}\). Its direct
bracket with \(bb\) is zero by BV polarization. Its bulk
breaking bracket pairs with bridged bulk defects, rather than
giving an extra primitive source amplitude. There is no finite
source transport in the chosen convention; another finite
source change adds \(s_0(bb)_1\), and a different finite bulk
action adds its own bracket with \(bb\).

The \(g^4\) field-only projection has coefficient three in the
Stage 36 normalization; the class term alone has coefficient
four. The boxed formula gives the full \(s_0\)-variation
responsible for the difference. It does **not** make the
isolated highest-coupling tensor or its negative exact.
