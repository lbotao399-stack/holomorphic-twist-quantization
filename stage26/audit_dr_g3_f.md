# The complete original-source \(g^3\) field-strength–gaugino channel

## Result

The one-loop BMHV calculation now includes the complete order-\(g^3\),
zero-external-momentum coefficient of

\[
s_1\bigl(\mathfrak f^A\bar\lambda_{\dot a}^{B}\bigr)
\quad\longrightarrow\quad
\Lambda_i^C\Lambda_j^D V_\mu^E.
\]

Both source spinor indices, all original external indices, every allowed
one-particle-irreducible ring, and all eight unreduced colour tensors are
retained. There are **1,024 pole entries and 1,024 finite entries** in the
total answer. All poles vanish, and there are 36 nonzero finite entries for
each source spinor index. The JSON also retains the separate direct closure
and action-breaking insertions, their linear and nonlinear source terms,
and every contributing or vanishing vertex sequence.

The calculation uses the literal original action and the BMHV continuation
of Stage 25. No coefficient from another regulator is an input, and no
equation of motion or cohomology quotient is taken. The precise finite
prescription is given below. The result supplies the previously unevaluated
nonzero \(g^3\) part of this source channel; it does not claim all of E4.

## 1. Full spinor-index answer

The following table gives the complete **ordered amputated tensor**, with
the normalization used by the original Wick engine. Factor out

\[
\frac{ig^3}{16\pi^2}.
\]

For external barred gauginos with indices \(\dot b,\dot c\), multiply
each colour tensor by its two displayed spinor tensors and add all rows.
The sigma matrices, epsilon tensor, structure constants and colour metric
are exactly those of `stage25/conventions.py`. The original external
undotted-gaugino entries are all zero. This last statement is checked
against the full original tensors; it is not imposed as an external-field
restriction.

| Colour tensor | Coefficient of \(\delta_{\dot a}^{\dot b}\varepsilon^{\dot c\dot d}\sigma^\mu_{+\dot d}\) | Coefficient of \(\varepsilon^{\dot b\dot d}\delta_{\dot a}^{\dot c}\sigma^\mu_{+\dot d}\) |
|---|---:|---:|
| \(F_{ACx}F_{BDy}F_{Exy}\) | \(-1/3\) | \(-1/6\) |
| \(F_{ACx}F_{BEy}F_{Dxy}\) | \(2/3\) | \(-2/3\) |
| \(F_{ADx}F_{BCy}F_{Exy}\) | \(1/6\) | \(1/3\) |
| \(F_{ADx}F_{BEy}F_{Cxy}\) | \(2/3\) | \(-2/3\) |
| \(F_{AEx}F_{BCy}F_{Dxy}\) | \(-1/3\) | \(1/3\) |
| \(F_{AEx}F_{BDy}F_{Cxy}\) | \(-1/3\) | \(1/3\) |
| \(F_{Axy}F_{Cxz}F_{Eyz}\delta^{BD}\) | \(0\) | \(-5/2\) |
| \(F_{Axy}F_{Dxz}F_{Eyz}\delta^{BC}\) | \(5/2\) | \(0\) |

`spinor_tensor_identity` checks this identity against **all 1,024 exact
original external tensor entries** after the loop calculation. Thus the
table is a lossless spinor-index form of the calculated answer; it neither
selects external states nor determines any loop coefficient by fitting.
The raw arrays remain in `audit_dr_g3_f.json`.

As an independent nonvanishing check, substitute \(F_{abc}=\varepsilon_{abc}\)
with colour indices \((A,B,C,D,E)=(0,0,0,1,2)\). In the original Stage 25
field order and units \(g^3/(16\pi^2)\), the two recorded coefficients are

\[
\dot a=\dot+,\quad(i,j,\mu)=(2,2,1):\quad\frac{5i}{2},
\]
\[
\dot a=\dot-,\quad(i,j,\mu)=(2,3,1):\quad-i.
\]

Exchanging the two external fermions, including their colour indices,
gives \(-5i/2\) and \(i\), respectively. These checks show both that the
answer survives colour identities and that its nonzero values have the
required fermionic exchange sign. They are checks of the full colour
answer, not its definition.

## 2. Original source and action-principle insertions

The completed original letter is

\[
\mathfrak f^A=\frac i2\left(
\partial_{+\dot1}V_{+\dot2}-\partial_{+\dot2}V_{+\dot1}
+g[V_{+\dot1},V_{+\dot2}]\right)^A+\lambda_-^{\ddagger A}.
\]

Its antifield coefficient is independently recomputed from the original
free action and is exactly one. The field part has a linear derivative
vertex and a nonlinear two-gauge-field vertex. Both are retained in the
double insertion with the cubic Fierz breaking \(\Delta_0\).

The direct evanescent closure is

\[
E_{\mathfrak f}^A
=\big(C\gamma_5\big)_{\lambda_-,j}\Gamma^m
\left(\widehat\partial_m\Lambda_j^A
+gF_{Ayz}\widehat V_m^y\Lambda_j^z\right),
\qquad
E_{\mathfrak f\bar\lambda}=E_{\mathfrak f}\bar\lambda.
\]

The hatted derivative term and the hatted gauge-field term are both
included. `dr_g3_f_vertices.py` reconstructs these coefficients, the
original field-strength vertices, and every barred/hatted branch of the
three-gluon interaction from exact manuscript matrices. Its 41 checks
compare tensors, colours, momenta, hatted Clifford words, field ordering
and coupling powers with the literal Stage 25 action.

The source \(\mathfrak f\bar\lambda\) is odd. Reordering the action-breaking
insertion into the convention of the source-first ring therefore gives

\[
\operatorname{LIM}[E_{\mathcal O}]\cdot\Gamma
-\operatorname{LIM}[\mathcal O\otimes\Delta_0]\cdot\Gamma.
\]

This minus sign is retained before summing; it is the original Stage 25
Grassmann convention. The JSON supplies both terms separately.

## 3. Complete graph inventory and ultraviolet degree

A connected one-loop one-particle-irreducible graph has two internal slots
at each vertex. The remaining slots must be exactly two original fermions
and one original gauge field. The four source cases consequently give:

| Insertion | Source coupling order | Ordinary cubic vertices | Other insertion | Angular half-rank | Candidate words |
|---|---:|---:|---|---:|---:|
| \(E_{\mathcal O}\), linear | 0 | 3 | none | 2 | 8 |
| \(E_{\mathcal O}\), nonlinear | 1 | 2 | none | 1 | 4 |
| \(\mathcal O\), linear | 0 | 2 | one \(\Delta_0\), every position | 2 | 12 |
| \(\mathcal O\), nonlinear | 1 | 1 | one \(\Delta_0\), every position | 1 | 4 |

The ordinary choices are the gaugino–gluon and three-gluon vertices.
The exact field-species test eliminates impossible words. The independent
`dr_g3_f_scope.py` includes all renormalizable cubic and quartic competitors
before that elimination and obtains 1,392 labelled attachments per dotted
source, before the exact orientation factor \(1/2\) and tensor zeros.

A quartic gauge vertex exposes at least two gauge legs in such a ring,
incompatible with the target's single gauge leg. Ordinary ghost vertices
cannot join a ring containing these sources without external ghosts.
Rigid-ghost mixing contributes an excess antighost; with no external
ghosts, ordinary ghost vertices and propagators cannot absorb that
imbalance. No additional one-loop ring of the required field content and
coupling order remains.

For the linear sources, four denominators accompany total loop-momentum
rank four. For nonlinear sources, three denominators accompany rank two.
Both cases are logarithmic in four dimensions. An external momentum
factor would exceed the required local degree. Setting external momentum
degree zero therefore extracts the complete local coefficient of this
field monomial, not an incomplete Taylor approximation to it.

## 4. Exact dimensional integral and the rankwise pole check

Write \(n=-2\varepsilon\), as in Stage 25. The exact tensor average has
denominator \(4+n\) at rank two and \((4+n)(6+n)\) at rank four.
The code places their numerators over the common latter denominator and
retains their full polynomial dependence on \(n\). In particular it sums
both the hat-cycle power and any polynomial supplied by this common
denominator before extracting coefficients.

The distinction between the tensor ranks matters. With an auxiliary
positive infrared mass, the exact radial and angular integral for a
paired tensor of rank \(2j\) has scalar factor

\[
\frac{(4\pi)^\varepsilon}{16\pi^2}
\frac{\Gamma(\varepsilon)(m^2)^{-\varepsilon}}
{2^j(j+1)!}.
\]

This is \(1/4\) at \(j=1\) and \(1/24\) at \(j=2\), multiplying the
displayed Gamma and scale factors. The script therefore checks the
vanishing constant numerator coefficient **separately for every source
piece, tensor rank, vertex sequence, colour and external tensor entry**.
It never relies on a pole cancellation between the two ranks.

For the common-denominator numerator \(R(n)\) used by the engine, the
angular pole-factor expansion alone gives

\[
\frac{R_0}{24\varepsilon}
+\frac{5R_0}{144}-\frac{R_1}{12}.
\]

The term \(5R_0/144\) is not by itself the complete massive-integral
finite term when \(R_0\ne0\): the radial integral must also be expanded.
Here every rank-specific \(R_0=0\), and the full massive integral gives
the unambiguous residue

\[
\boxed{-\frac{R_1}{12\cdot16\pi^2}.}
\]

All infrared-mass and scale terms vanish with \(R_0\). This is the finite
coefficient used in the table. The separate four-dimensional Fierz
identity for \(\Delta_0\) and the explicit hats in \(E_{\mathcal O}\) explain
the pole cancellation; the code additionally verifies it for every
computed output.

## 5. Finite action and source prescription

The full Stage 25 action-principle formula is

\[
\begin{aligned}
s_1\mathcal O={}&
\operatorname{LIM}[E_{\mathcal O}]\cdot\Gamma
-\operatorname{LIM}[\mathcal O\otimes\Delta_0]\cdot\Gamma
+(\delta S_{\rm fin},\mathcal O)\\
&+s_4\delta\mathcal O_{\rm fin}-\delta P_{\rm fin}.
\end{aligned}
\]

The source contains \(\lambda_-^\ddagger\), so a finite gaugino kinetic
counterterm would contribute to this very field channel. Stage 25 fixes
only the difference \(b-a=c_2/(24\pi^2)\) between the gaugino and gauge
finite kinetic coefficients. Choose the allowed concrete prescription

\[
b=0,\qquad a=-\frac{c_2}{24\pi^2},\qquad
\delta\mathcal O_{\rm fin}=\delta P_{\rm fin}=0.
\]

Here \(c_2\) retains the Stage 25 coupling and colour normalization.
The gauge kinetic term has no derivative with respect to a gaugino and
hence no bracket with this source's only antifield. The gaugino kinetic
term is zero by the displayed choice. The complete field-channel answer
in this prescription is consequently the evaluated direct insertion
minus the evaluated action-breaking insertion.

This result is a raw original-source representative in that prescription.
Changing finite source or bulk terms requires adding their displayed
antibracket and variation; the calculation does not identify such
different representatives silently.

## 6. Exact arithmetic, reproduction and scoring boundary

The tensor engine stores exact rational real and imaginary arrays with a
common denominator. Every integer multiplication and summation checks a
bound before execution. The JSON records the number of checked operations
and the largest bound, together with the exclusive \(2^{62}\) limit.
The independent tensor-kernel suite checks 45 operations against exact
Gaussian-rational arithmetic and rejects overflow inputs. All hatted
cycles and angular numerators use exact polynomials. Floating-point
rounding and rational reconstruction are absent from the calculation.

```bash
python stage26/dr_g3_tensors.py
python stage26/dr_g3_f_vertices.py
python stage26/dr_g3_f_scope.py
python stage26/audit_dr_g3_f.py
```

The last script writes the complete result and verifies the displayed
spinor-index table. An independent reviewer reconstructed the source-piece,
direct/double-insertion and final sums from the saved raw numerators,
recomputed 3,584 residue entries, and recovered both nonzero colour
witnesses.

Together with `audit_dr_g3.py`, this is substantive partial progress on
**E4: 0/2 to 1/2**. The order-\(g^3\) field-strength–gaugino channel is
computed directly, including its nonlinear source and action-breaking
terms. A full antifield-dependent DR source map, other field channels,
matter composite matching, and two-loop DR are not established by this
finite family.
