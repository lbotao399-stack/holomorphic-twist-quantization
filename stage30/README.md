# Stage 30: off-shell superpotential sources and original higher-loop graphs

This stage continues in the original BMHV dimensional regularization
prescription. The auxiliary fields, antifields, Majorana orientations,
open hatted Clifford words and original colour/flavour tensors are
retained. Its completed coefficients and remaining requirements are
distinguished below. The full general-theory physical \(Q_1,Q_2,Q_3\)
are not supplied by adjoining these coefficients.

The [Stage 31 continuation](../stage31/README.md) adds the complete
nonabelian local `c/Psi/Psi` gauge compatibility calculation, all eighteen
classes in the specified chiral ordinary-source census with full hatted terms,
and every ordinary derivative word in the specified three-loop
self-energy source family. The original source, restoring and
physical-current distinctions below remain in force.

The overall target includes arbitrary anomaly-free renormalizable
matter content, relevant superpotential couplings, Abelian gauge
factors and the full original local-source complex. The
[scope note](scope.md) records the quantum consistency condition and
the parts beyond the previous massless semisimple calculation.

## 1. Complete gaugeless local bilinear input table

For arbitrary linear, quadratic and cubic superpotential couplings,
the [complete output census](chiral_source_scope.md) closes the
no-derivative local one-loop operation on
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\), with both source
flavour indices open. Use strict original source poles, the explicitly
calculated bulk restoration, and zero independent homogeneous finite
source and partner changes.

The [direct open-flavour result](chiral_source_open.md), with \(i,j\)
unsummed, is

\[
\begin{aligned}
&s_1\!\left[\bar\phi_i
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]_{g=0}
\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_m
\left[
y_{kjm}y_{\ell im}
(\psi_+^\ell\psi_-^k+\phi^kF^\ell)
+\bar y^{kjm}y_{\ell im}\bar\phi_kF^\ell
+y_{\ell im}(m_{jm}+\bar m^{jm})F^\ell
\right].
\end{aligned}
\tag{1}
\]

The output flavour orders are independent. Their fermion term is not
symmetrized unless the source trace is actually taken. The source trace
gives

\[
\begin{aligned}
&s_1\!\left[\bar\phi_i
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]_{g=0}
\\
&=-\frac{i\sqrt2}{32\pi^2}
\left[
\frac12\sum_{m,n}y_{imn}y_{jmn}\psi_a^i\psi^{aj}
+\sum_{m,n}y_{jmn}
(m_{mn}+\bar m^{mn}+y_{imn}\phi^i+\bar y^{imn}\bar\phi_i)F^j
\right].
\end{aligned}
\tag{2}
\]

The [pure-Yukawa calculation](chiral_source_yukawa.md) derives the
fermion and auxiliary terms independently from the ordinary source
triangle and the original action-breaking insertions. Its split
open-gamma poles cancel before Laurent expansion. The
[mixed calculation](chiral_source_mixed.md) includes the ultraviolet-
finite \(F\bar\psi\) source triangle; its variation cancels the full
barred bivector and nonlocal momentum remainder. The
[mass calculation](q3_massive_source.md) cancels the entire ordinary
\(\bar m\) bubble against the quadratic classical partner.

The one-Yukawa open hatted source pole, its external \(\hat p^2\)
variation and every finite nonlocal hatted remainder are recorded
separately. Equations (1)–(2) give the complete local coefficient
without external hatted tensors; they do not replace the continued
kernels inside further graphs. The displayed local expression is
\(Q_0\)-exact in this source convention, with its explicit primitive
in the source notes. Its gauge restoration and physical-current
normalization in the charged theory are separate calculations.

The [mixed scalar-pair calculation](chiral_scalar_pairs_mixed.md)
also gives, with the source indices unsummed,

\[
\begin{aligned}
s_1(\bar\phi_i\phi^j)
&=-\frac{i\sqrt2}{32\pi^2}\sum_m y_{kim}
(m_{jm}+\bar m^{jm}+y_{\ell jm}\phi^\ell+
\bar y^{\ell jm}\bar\phi_\ell)\psi_-^k,\\
s_1(\bar\phi_i\psi_-^j)
&=+\frac{i\sqrt2}{32\pi^2}\sum_m
y_{\ell jm}y_{kim}\psi_-^\ell\psi_-^k .
\end{aligned}
\]

The [same-chirality scalar pairs](chiral_scalar_pairs_chiral.md)
have zero local coefficient of this type; their ordinary auxiliary
bubbles and continued source poles are nevertheless retained.

The [completed fermion-pair calculation](chiral_completed_pair.md)
includes all original mass and scalar-background insertions:

\[
\begin{aligned}
&s_1[(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})]_{g=0}\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_{m,n}y_{kmn}
\left[
(\bar m^{im}+\bar y^{\ell im}\bar\phi_\ell)
(m_{jn}+y_{rjn}\phi^r)
-
(\bar m^{jm}+\bar y^{\ell jm}\bar\phi_\ell)
(m_{in}+y_{rin}\phi^r)
\right]\psi_+^k .
\end{aligned}
\]

The primitive original residues are separately \(i/3\) and \(i/6\)
in units \(\sqrt2/(16\pi^2)\), with their antisymmetric flavour
orders. The entire nonlocal \(F\bar F\) bulk bracket cancels the
two-antiscalar classical partner, including its auxiliary-antifield
spectator. The output is \(\psi_+\) alone. The
[independent review](chiral_completed_pair_review.md) verifies both
the auxiliary and two-fermion parts of off-shell nilpotence.

The [original auxiliary-source calculation](chiral_auxiliary_pairs.md)
also closes all five undifferentiated inputs containing \(F^j\):
\(F^j\phi^i\), \(F^j\psi_-^i\),
\(F^j(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\),
\(F^j\bar\phi_i\), and \(F^jF^i\).
It uses the actual internal auxiliary propagator and both scalar
choices of the original cubic vertex. Every external auxiliary
field remains. For example,

\[
\begin{aligned}
s_1(F^j\phi^i)
={}&\frac{i\sqrt2}{32\pi^2}\sum_{m,n,k}y_{kmn}
(\bar m^{jm}+\bar y^{rjm}\bar\phi_r)\\
&\times(m_{in}+\bar m^{in}
+y_{\ell in}\phi^\ell+\bar y^{\ell in}\bar\phi_\ell)\psi_-^k.
\end{aligned}
\]

The last two source inputs have zero stated local coefficient but
nonzero ordinary poles. Their complete poles, the original
effective-action/partner cancellation with \(F^j\) external, and
the remaining hatted kernels are explicitly retained.

The [four remaining source inputs](chiral_remaining_pairs.md) are
now also calculated, including every allowed barred derivative
output. Together the packets complete the local coefficients without
external hatted tensors for all fifteen undifferentiated bilinear
input types built from

\[
\bar\phi_i,\qquad \phi^i,\qquad \psi_-^i,\qquad
\psi_+^i+i\sqrt2\bar F^{\ddagger i},\qquad F^i.
\]

This is a bilinear input table. The original output algebra is
larger; for example, the completed-fermion pair outputs
\(\psi_+\) alone. No full original BV closure is inferred.

The six zero local input types are

\[
\begin{aligned}
s_1(\bar\phi_i\bar\phi_j)&=s_1(\phi^i\phi^j)
=s_1(\phi^i\psi_-^j)\\
&=s_1(\psi_-^i\psi_-^j)
=s_1(F^i\bar\phi_j)=s_1(F^iF^j)=0.
\end{aligned}
\]

The two newly nonzero inputs are
\(\phi^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\) and
\(\psi_-^i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\).
Their complete scalar/mass polynomials have eight and twelve
ordered flavour coefficients, respectively. Every original
mass-plus-scalar factor is expanded in the source note. Their
one-Yukawa derivative outputs are

\[
\begin{aligned}
&-\frac{i\sqrt2}{96\pi^2}
\left(y_{ijk}\bar\partial^2\phi^k
+\bar y^{ijk}\bar\partial^2\bar\phi_k\right),\\
&+\frac{i\sqrt2}{96\pi^2}
y_{ijk}\bar\partial^2\psi_-^k.
\end{aligned}
\]

The [independent original bubble calculation](q3_chiral_pair_derivative.md)
derives the first line by both ordinary source recovery and the
action-breaking insertion, retaining their different hatted poles.
The [independent ordered-word review](chiral_remaining_pairs_review.md)
proves the polynomial and off-shell nilpotence identities in the
free associative algebra. Its radial negative control distinguishes
a finite angular residue from a full ordinary covariance. The
constant mass-cubed contact is stated in the fixed source
prescription and is not a normalization-independent physical
charge coefficient.

## 2. Arbitrary ordered derivative words

The [pure-Yukawa all-word proof](chiral_derivative_yukawa.md) and
[mixed/mass extension](chiral_derivative_mixed_mass.md) evaluate
every finite pair of ordered \(D_{+\dot a}\) words on the two source
factors. The pure \(y^2\) and mixed \(y\bar y\) two-field results are
at mass degree zero; the additional one-field result is exactly
linear in \(m,\bar m\).

For the two-field outputs, each derivative position contributes the
actual affine source momenta

\[
x_0p+(x_0+x_1)q,\qquad (x_1+x_2)p+x_2q,
\qquad x_0+x_1+x_2=1.
\]

Every local coefficient is an explicitly evaluated finite factorial
sum. The proof uses the exact vanishing
\(\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0\) only after the
complete Ward numerator has been combined. It retains the full
nonlocal open hatted kernel.

In particular, with \(r\) derivatives on the antiscalar and \(s\)
on the completed matter fermion, the traced source's mass-linear
local coefficient is

\[
-\frac{i\sqrt2(r+1)!s!}{16\pi^2(r+s+2)!}
\sum_{m,n}y_{Dmn}(m_{mn}+\bar m^{mn})
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}\right)F^D.
\tag{3}
\]

Before extracting the local density, its finite numerator is
\(-(r+1)!s!+r!(s+1)!\hat p^2/p^2\), multiplying
\(i\sqrt2\sum y_{Dmn}(m_{mn}+\bar m^{mn})/
[16\pi^2(r+s+2)!]\) and all external derivative momenta.
The nonlocal hatted summand is retained. The exact Gamma-function
expression includes every positive power of \(\epsilon\).

The [independent derivative review](q3_derivative_source_review.md)
evaluates the moments by a different ordered-interval integral and
checks all 715 subset cases through total derivative degree nine.
The all-word conclusion follows from the exact Gaussian proof,
not from extrapolating those cases. Additional mass powers and
higher-field outputs allowed by added derivatives remain distinct.

The [completed-pair mass-quadratic calculation](chiral_completed_pair_derivatives.md)
now evaluates one further complete all-word coefficient. For words
of lengths \(r,s\) on the original completed fermions, its one-Yukawa,
two-mass local term is

\[
\begin{aligned}
&-\frac{i\sqrt2\,r!s!}{16\pi^2(r+s+2)!}
\sum_{m,n,k}y_{kmn}
\left[
(r+1)\bar m^{im}m_{jn}
-(s+1)\bar m^{jm}m_{in}
+(r-s)\bar m^{im}\bar m^{jn}
\right]\\
&\qquad\times
\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}\psi_+^k .
\end{aligned}
\]

The asymmetric derivative distribution produces a nonzero
two-antiholomorphic-mass term. The exact meromorphic kernel retains
its \(1+\hat p^2/p^2\) factor. Four complete first-derivative original
calculations, with 704 oriented graphs in each, independently reproduce
the formula. The [independent review](chiral_completed_pair_derivatives_review.md)
checks source exchange, translation and off-shell nilpotence for
arbitrary \(r,s\).

The [one-Yukawa Laplacian extension](chiral_derivative_laplacian.md)
now supplies every ordered derivative word for the new scalar
source channel at zero mass degree. For lengths \(r,s\), its
finite local coefficient is

\[
\begin{aligned}
&-\frac{i\sqrt2(r+1)!(s+1)!}{16\pi^2(r+s+3)!}
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}\right)\\
&\qquad\times
\left[y_{ijk}\bar\partial^2\phi^k
+\bar y^{ijk}\bar\partial^2\bar\phi_k\right].
\end{aligned}
\]

The proof cancels the original antisymmetric ordinary Ward
numerators pointwise before the derivative words are integrated.
The exact all-epsilon kernels, different hatted poles and full
finite hatted logarithmic terms are explicit. Independent
parameter/logarithm integrations check all 91 word-length pairs
through \(r+s=12\); the arbitrary-word conclusion follows from
the exact Gaussian proof.

The [auxiliary all-word calculation](chiral_auxiliary_derivatives.md)
extends the stated two-Yukawa and mass-linear source kernels to every
ordered derivative on the original auxiliary contact edge. Every subset
of derivatives acting on its actual external antiscalar is included.
For example, in its indicated mass-linear sector,

\[
\begin{aligned}
&s_1[(\partial_{+\dot a}F^j)
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})]_{\bar y y m}\\
&=\frac{i\sqrt2}{96\pi^2}
\sum_{E,D,m,n}\bar y^{Ejm}y_{Dmn}(m_{in}+\bar m^{in})
\left[3(\partial_{+\dot a}\bar\phi_E)F^D
 +2\bar\phi_E\partial_{+\dot a}F^D\right].
\end{aligned}
\]

The complete factorial sums, ordinary poles, different hatted
triangle kernels and external-auxiliary Ward cancellations are explicit.
Thirty-two original first-derivative replays and 271 exact checks
verify the general contact-edge derivation. Higher-mass and higher-field
base kernels beyond the stated sectors are not included by this extension.

## 3. Complete one-loop pure-superpotential local bulk restoration

The [quadratic calculation](chiral_quadratic.md) keeps all original
scalar, fermion and auxiliary outputs, including the same-chirality
hatted scalar poles. The finite local kinetic restoring action is

\[
\frac1{16\pi^2}\left[
\frac16\bar y^{imn}y_{jmn}
 \partial_\mu\bar\phi_i\partial^\mu\phi^j
+\frac1{12}\sum_{m,n}y_{imn}y_{jmn}
 \partial_\mu\phi^i\partial^\mu\phi^j
+\frac1{12}\sum_{m,n}\bar y^{imn}\bar y^{jmn}
 \partial_\mu\bar\phi_i\partial^\mu\bar\phi_j
\right].
\tag{4}
\]

The [quartic calculation](chiral_quartic.md) evaluates all sixteen
ordered fermion words and every original auxiliary path, keeping the
noncommuting flavour order. Its
[massive extension](q3_massive_superpotential.md) expands all 256
ordered mass/background words. It gives the complete field-dependent
one-loop pure-superpotential local restoring polynomial for
\(W=w_i\phi^i+m_{ij}\phi^i\phi^j/2+y_{ijk}\phi^i\phi^j\phi^k/6\).
The vacuum constant is an independent normalization.

The original four-block \((\phi,\bar\phi,F,\bar F)\) Hessian is
inverted with all auxiliary fields retained. Eighteen massive
lower-dimensional candidates are checked explicitly. The independent
[Clifford/determinant review](q3_chiral_review.md) and
[massive-action review](massive_superpotential_review.md) support
the completeness claim for this bulk coupling sector.

## 4. Original two-loop auxiliary amplitude

The [two-loop calculation](auxiliary_two_loop.md) enumerates all
42 original labelled graphs with four Yukawa couplings and external
\(F^i,\bar F_j\), including the scalar and auxiliary alternatives.
Its nonzero family is the scalar source bubble with the complete
original fermionic scalar self-energy on either line.

After the strict proper subtraction and the specified one-loop
quadratic restoring insertion, the poles are

\[
\frac{y_{imn}\bar y^{jkn}y_{kpq}\bar y^{mpq}}
 {(16\pi^2)^2}
\left[\frac1{4\epsilon^2}-\frac1{8\epsilon}\right]\bar F_jF^i.
\tag{5}
\]

The corresponding overall counterterm is the negative of (5).
Every pole is independent of external momentum and its hatted ratio.
The full finite amplitude and exact meromorphic expression remain
in the note. Dropping the inner hatted momentum before the proper
subtraction changes the simple-pole coefficient by exactly
\(1/(24\epsilon)\) times the tensor and normalization in (5).
The [independent review](q3_auxiliary_review.md) derives the graph
count, tensor average and Laurent coefficients separately.

This is a complete specified auxiliary two-point coefficient,
not a two-loop multiplet-restoring action or a complete \(Q_2\).

### Original two-loop chiral source coefficients

The [complete original chiral census](chiral_two_loop_source.md)
enumerates 1,440 four-Yukawa and 64 auxiliary-vertex ordinary source
contractions, together with the actual classical-partner and original
breaking outputs. It integrates the scalar self-energy class for
\(\bar\phi_i(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\).
The [four fermion-edge classes](chiral_two_loop_fermion_edges.md)
add 384 independently replayed original contractions. Each class has
exactly one proper bulk self-energy subgraph.

At zero scalar-output momentum and full continued fermion momentum
\(p^2>0\), the finite local ordinary coefficients multiplying
\(\phi^k\psi_+^\ell/(16\pi^2)^2\) are:

| Original ordered flavour tensor | Finite coefficient |
|---|---:|
| \(\sum_{a,n,r,s}y_{kjn}y_{\ell an}y_{irs}\bar y^{ars}\) | \(1/27\) |
| \(\sum_{a,b,r,s}y_{kja}y_{\ell ib}y_{ars}\bar y^{brs}\) | \(1/72\) |
| \(\sum_{a,b,r,s}y_{kja}y_{\ell ib}\bar y^{ars}y_{brs}\) | \(1/72\) |
| \(\sum_{a,n,r,s}y_{kan}y_{\ell in}y_{jrs}\bar y^{ars}\) | \(1/72\) |
| \(\sum_{a,n,r,s}y_{kan}y_{\ell in}\bar y^{jrs}y_{ars}\) | \(1/72\) |

The complete continued kernels also retain all \(\hat p^2/p^2\)
and \((\hat p^2)^2/(p^2)^2\) terms. The scalar-edge pole is
\(-1/(9\epsilon)\); each fermion-edge pole is
\(-1/(12\epsilon)\). Every nonlocal pole cancels in the proper
forest sum. The actual scalar finite restoring insertion changes
its local coefficient from \(5/54\) to \(1/27\).
The [independent fermion-edge integral](chiral_fermion_edge_integral_review.md)
derives both hatted moments and all four separate forest contributions.

The complete partner and composed lower-source flavour audit is
performed separately. It isolates the corresponding \(Q_0\)
variations into \(\phi^k F^\ell+\psi_+^\ell\psi_-^k\)
in these five classes. The remaining graph classes and general
external-momentum form factors are not assigned values by this table.
The infrared audit retains every soft region and distinguishes
meromorphic inner tensor integrals from their convergent reduced
Gamma representations.

## 5. Further matching of the two remaining pure-gauge cubic inputs

[The matching packet](q2_matching.md) adds the finite ordinary bulk,
action-breaking and direct source brackets for
\(\mathfrak f\bar\lambda^2\to\Lambda V\) and
\(\bar\lambda^3\to\Lambda\Lambda\), at \(g^3\), with zero
added derivatives. Its 53 counterterm families vanish in these
channels for arbitrary regular finite kinetic coefficients.

The formerly uncalculated one-loop rigid-degree-one ordinary
\(\bar\lambda^2\) source block has 22 original attachments; all
are zero with full field and antifield output indices. The
ordinary order-\(g\) pair gate is proved for every derivative word
and arbitrary full external momentum.

All twelve finite internal-dimensional proper-forest tails are
retained and evaluated. Their 1,024 individually nonzero moments
cancel in 256 complete slots. The
[coloured-partner calculation](q2_coloured_partner.md) keeps the
nonzero classical gauge rotations and original antifield completion:
436 bare attachments, 1,140 proper one-loop boundaries and twenty
counterterm/mixing remainders give zero in the stated field outputs.

These are additional actual matching inputs. The complete joint
ordinary-source pole/contact and lower-insertion identification is
stated separately in the matching note; it is not inferred merely
from the Stage 29 raw graph zeros.

The Stage 29 zero calculations use fixed-hatted-state contractions
at their terminal step. Their inner source poles stay open until
sewing, but their final \(4\times4\) arrays do not retain two open
hatted output rows. The old contracted zeros therefore cannot be
used as the unrestricted open breaking/contact input required below.

The [implementation audit](q2_open_output_scope.md) identifies the
exact terminal operations. The
[new open-partner calculation](q2_open_partner_recovery.md)
separately proves the three-gaugino coloured-partner zero with both
hatted output rows open: 168 original graphs, 456 proper boundaries
and twelve counterterm remainders. It retains the nonzero
rank-three/open-rank-two/open-rank-one control. The ordinary source
counterterm has a nonzero supersymmetry variation with coefficient
\(-ig^3(p\cdot r)/[48(16\pi^2)^2\epsilon]\) and the full
three-pair colour tensor. The original lower-antifield/contact
calculation is now evaluated separately in
[the open-contact packet](q2_open_antifield_contacts.md).

The [open-output review](open_tensor_matching_review.md) found a
concrete obstruction to an attempted stronger zero proof. The
ordinary two-gaugino source into two hatted vectors has a zero pole
and a nonzero finite rank-three source tensor. For its ordered
plus-momentum routing and \(q=-p\), the exact scalar coefficient is

\[
-\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {\Gamma(2-2\epsilon)},
\]

multiplying
\((C_4^{-1})_{\dot a\dot b}
(s_0^TC_{\widehat{\ }}\Gamma_{[MNr]}s_0)\hat p^r\).
The full ordered-chain numerator, independent matrix checks and all
positive epsilon coefficients remain in that review. Open spinor
rows cannot use the zero identities of closed constant-spinor
bilinears. The finite kernel and its overlapping subgraphs must be
included in any complete two-loop source matching.

The [complete finite triangle](q2_pair_triangle_finite.md) now
evaluates all sixteen original attachments and gives the exact
all-\(\epsilon\) kernel for arbitrary two-vector momenta. Even with
\(\hat p=0\), its finite coefficient at \(p^2=q^2>0\),
\(p\cdot q=0\), is

\[
\frac{ig^2}{32\pi^2}\epsilon_{\dot a\dot b}
\sum_x(F_{ACx}F_{BDx}+F_{ADx}F_{BCx})
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat q_r .
\]

The original rank-three source tensor contracts nontrivially with
the next rank-two and rank-one open rows. A premature closure of
those output rows is invalid. The remaining outer ultraviolet
subtraction requires the all-\(\epsilon\) triangle and its overlapping
ordinary source counterterm.

The [next ordinary-source calculation](q2_outer_source_pole.md)
has now performed one complete outer subtraction. For
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}
\to\widehat V_M^D(p)\bar\lambda^C_{\dot c,u}(r)\),
the full original census has 1,152 attachments. The coefficient of
\((p\cdot r)/\epsilon\) has the nonzero scalar

\[
-\frac{g^3}{48(16\pi^2)^2}
\]

times the complete three-pair colour/dotted tensor and the retained
rank-three/open-rank-two hatted tensor displayed in that note.
Its overlapping degree-zero source counterterm has a remaining
bubble depending only on \(p\), so contributes exactly zero to this
mixed coefficient. Both momenta are off shell and both original
output indices stay open.
The [independent radial review](q2_outer_source_pole_review.md)
derives the exact Gamma quotient and a nonzero full source-pair
colour/dotted witness. The subsequent full quadratic subtraction and
nonexceptional finite amplitude are calculated below.

The [propagator correction record](q2_vector_propagator_correction.md)
documents the overall sign correction to these two source
coefficients in the preceding commit. The original vector
propagator is positive. The scalar radial residue remains \(1/48\);
the original attachment and Clifford signs give the negative
ordinary source coefficient and its negative-imaginary counterterm
variation displayed above.

The [direct original breaking calculation](q2_open_breaking_tensor.md)
now evaluates all eight source dotted assignments with both final
hatted spinor rows open. Of 1,440 original graphs per assignment,
102 can contribute the rank-three/open-rank-two/open-rank-one
tensor. All 204 retained proper boundaries are treated before
sewing the outer words. The complete mixed-momentum pole has
coefficient

\[
+\frac{ig^3(p\cdot r)}{48(16\pi^2)^2\epsilon}
\]

times the same full colour and spinor bracket as the source
counterterm variation. The two poles cancel. The equality is
proved for unreduced colour tensors using antisymmetry and
dummy-index renaming, for every barred momentum component and
every open barred output entry. The two retained proper-forest
sums vanish separately in this mixed coefficient.

The finite massive Taylor coefficient in the same scalar
normalization is
\(-13i/288-i\log(m^2/\mu^2)/24\). This is an exact
infrared-rearranged integral; its auxiliary-mass logarithm
prevents identifying it with the physical finite source-recovery
coefficient. That coefficient and current matching remain open.
The [independent algebra review](q3_q2_open_tensor_review.md)
checks the open terminal and original proper boundaries, including
outer identity edges and ownership of hatted-vector metrics.

The [independent massless outer integration](q3_q2_outer_integral.md)
also evaluates the specified convergent mixed numerator at the
nonexceptional configuration
\(p^2=r^2=(p+r)^2>0\), with external hatted momenta zero and
both hatted output indices still open. Before the original
kernel's overall minus sign, its scalar pole and finite coefficient
are given below. The dilogarithm \(\operatorname{Li}_2(z)\)
is the analytic continuation of \(\sum_{n=1}^{\infty}z^n/n^2\).

\[
\frac1{48\epsilon}+\frac{31}{288}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac1{24}\log\frac{p^2}{\mu^2}.
\]

This is a specified momentum subintegral. It is not substituted
for the full continued source kernel or the physical charge.
The independent [original cograph audit](q3_q2_source_cograph.md)
derives the overlapping pair-source counterterm's positive
\(1/2\) coefficient with the complete colour bracket. Its
matrix calculation retains
\(p^2\hat\gamma_M-\hat p_M\slashed p\) before assigning
external momenta; 157,760 original open entries check its
Majorana and dotted charge-conjugation signs.

The [complete quadratic pole and massless finite calculation](q2_open_physical_finite.md)
now includes the remaining \(p^2\) term and its overlapping source
counterterm. Before the overall source subtraction, the ordinary
rank-three/open-rank-two pole is

\[
\frac{g^3}{(16\pi^2)^2}
\left[p^2\left(\frac1{24\epsilon^2}-\frac7{144\epsilon}\right)
 -\frac{p\cdot r}{48\epsilon}\right].
\]

Its complete original colour/dotted bracket and open hatted tensor
are displayed in that note. The direct original action-breaking pole
is \(-i\) times this expression in the corresponding
rank-three/open-rank-two/open-rank-one tensor. It cancels the full
source-counterterm variation, including its \(p^2\) double and simple
poles. The two proper-forest labels have disjoint canonical colour
support; the certificate includes a negative control against counting
their common scalar coefficient twice. No frozen graph weights changed.

At barred external momenta \(p^2=r^2=(p+r)^2>0\), with both output
hatted indices still open, the full finite ordinary-source coefficient is

\[
\frac{g^3p^2}{(16\pi^2)^2}
\left[-\frac{497}{1728}
 +\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
 +\frac{31}{144}\log\frac{p^2}{\mu^2}
 -\frac1{24}\log^2\frac{p^2}{\mu^2}\right].
\]

The [independent finite integral](q3_q2_p2_finite.md) evaluates the
singular parameter endpoint before expansion and derives the same
constant and logarithms. This result has stated external kinematics;
the full continued finite kernel for further insertion and the complete
physical current matching remain separate.

The [direct massless breaking calculation](q2_open_massless_breaking.md)
now evaluates the original 102 graphs and every proper cycle at the
same momenta. Per dotted assignment, 120 cographs are exact massless
bubbles, 42 have zero coefficient in the stated open tensor, and
144 are scaleless one-propagator cographs. The fully prepared breaking
equals the original \(-i\) vector variation of the ordinary source
at every \(\epsilon\); their finite Ward difference is zero.
All eight dotted assignments pass 6,368 exact checks, and the full
representative raw and forest ledgers have byte-identical replays.

The [general barred-momentum extension](q2_general_barred_ward.md)
removes the symmetric-invariant restriction from this exact Ward
comparison. It holds for arbitrary Euclidean barred momenta with
\(p^2,r^2,(p+r)^2>0\), including collinear configurations.
The proof reaggregates the actual forest records with distinct
momentum scale tags and uses the original parameter divergence.
An [independent boundary proof](q2_massless_boundary_review.md)
gives integrated bounds for all faces and their overlapping corners.
Both output hatted spinor indices stay open. The individual finite
form factors at general momenta remain exact integrals; the equality
does not cover the other Clifford tensors or the full \(Q_2\).

## 6. An original three-loop source family

[The three-loop calculation](q3_source_selfenergy.md) uses the
original \(\bar\lambda^2\) source triangle dressed by two complete
Majorana self-energies in all three placements. The source has zero
total momentum, while its two external gauginos carry \(p,-p\),
with \(p^2>0\). All six original colour orderings and all output
spinor indices remain.

The explicit 1,533 edge-subset audit gives twelve proper forests.
In the scalar normalization defined in the note, the coefficient
of the original metric tensor has poles

\[
\frac1{12\epsilon^3}+\frac1{24\epsilon^2}-\frac1{16\epsilon}
\]

and finite coefficient

\[
-\frac1{12}\log^3\frac{p^2}{\mu^2}
+\frac38\log^2\frac{p^2}{\mu^2}
-\frac98\log\frac{p^2}{\mu^2}
+\frac{91}{96}+\frac{\zeta(3)}6.
\tag{6}
\]

The independent \(p_Mp_N/p^2\) coefficient has no poles and finite
value

\[
\frac12\log^2\frac{p^2}{\mu^2}
-\frac12\log\frac{p^2}{\mu^2}+\frac34.
\tag{7}
\]

Sewing the metric coefficient into the full open hatted source
basis supplies \(-2\epsilon\), with exact finite scalar \(1/8\).
The repeated-self-energy extension is evaluated at every loop
order by a meromorphic forest sum. The
[independent review](q3_source_selfenergy_review.md) reconstructs
the Gamma-function coefficients and original open tensor basis.
This supplies an original three-loop ordinary-source amplitude,
not the other source/action/current inputs of the full \(Q_3\).

The [two-matter self-energy extension](q3_matter_source_selfenergy.md)
and [mixed gauge/matter extension](q3_mixed_source_selfenergy.md)
now evaluate all twelve ordered assignments of two original one-loop
gauge or matter self-energies to these two source lines. The complete
family has 6,132 edge-subset checks and forty-eight proper forests.
The matter self-energy contains \(C_d\bar{\slashed p}\), while
the gauge self-energy contains \((1-\epsilon)C_d\slashed p\).
Their distinct sewn numerators are kept through the full outer integrals.

For two matter insertions, the complete metric poles are

| Placement | Barred metric coefficient | Hatted metric coefficient |
|---|---|---|
| \((2,0),(0,2)\) | \(1/(12\epsilon^3)+5/(72\epsilon^2)-11/(108\epsilon)\) | \(1/(9\epsilon^3)+5/(216\epsilon^2)-367/(2592\epsilon)\) |
| \((1,1)\) | \(1/(12\epsilon^3)+1/(24\epsilon^2)-7/(72\epsilon)\) | \(1/(6\epsilon^3)+1/(72\epsilon^2)-185/(864\epsilon)\) |

For one gauge and one matter insertion, every ordered placement has
barred and hatted metric poles

\[
\frac1{12\epsilon^3}+\frac1{18\epsilon^2}-\frac{23}{216\epsilon},
\qquad
\frac1{9\epsilon^3}+\frac1{27\epsilon^2}-\frac{25}{162\epsilon}.
\]

All momentum-tensor poles cancel. Both notes give every finite tensor
coefficient, with full \(\bar p^2/p^2\) dependence, all logarithms
and the original ordered colour factors. The two single-counterterm
forests in the mixed family differ by the original \(1-\epsilon\)
factor; treating them as equal fails a pole check. These results complete
this stated ordinary-source family, with the zero-total-momentum
restriction retained. They do not exhaust the three-loop graph census.

The [independent three-loop extension review](q3_selfenergy_extension_review.md)
derives the Clifford sewings, fifteen Gaussian Wick identities and a
separate normalized-Gamma expansion. All twenty-four full finite tensor
blocks and all ninety-six Laurent coefficients agree exactly.

## 7. Original gauge-dependent matter-source breakings

The [auxiliary source calculation](q1_gauge_matter_source.md) derives
the complete ordinary \(g^2\bar\phi F\) source coefficient,
including the source-generated auxiliary-antifield vertex:

\[
\frac{i\sqrt2g^2}{64\pi^2}\bar\phi_j
\sum_A(\rho_A\rho_A+\rho_A\rho_A^T)^j{}_lF^l.
\]

The full barred nonlocal remainder cancels; the exact hatted
triangle is retained. This raw coefficient still needs the finite
bulk/source restoration in a common gauge prescription.

The [ordinary gauge-breaking calculation](q1_gauge_matter_brst.md)
evaluates the matter/vector box, nonlinear breaking triangle and
internal-ghost box. Their complete local sum is

\[
\frac{g^3}{32\pi^2}c^A\bar\phi_j
\sum_B\left[
\rho_B\left[\frac{\rho_B+\rho_B^T}{2},\rho_A\right]
\right]^j{}_l\psi_+^l .
\]

The third family changes the result of the first two. The note
records its full original Wick signs and the precise finite
bulk-antifield/source normalization condition still to be solved.
Neither of these raw breaking coefficients is presented as the
restored general-theory \(Q_1\).

The [complete bulk auxiliary/fermion identity](q1_gauge_matter_bulk.md)
additionally evaluates all eight original gauge and gauge-Yukawa
bubbles, checking 55,552 open matrix entries. Its exact meromorphic
remainder is

\[
\begin{aligned}
&\frac{\sqrt2g^2 e^{\gamma_{\rm E}\epsilon}}{32\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}
\sum_A F^i(-p)\Xi^TC_d\\
&\quad\times
\left[-2\epsilon\,\bar{\slashed p}
-(2+2\epsilon)\hat{\slashed p}\right]
\left[\frac{\rho_A+\rho_A^T}{2}
      \frac{\rho_A-\rho_A^T}{2}\right]_i{}^j\Psi_j(p).
\end{aligned}
\]

The finite barred breaking and external-hatted pole are both retained.
This fixes the ordered four-term combination of finite fermion
kinetic, fermion-antifield/auxiliary, auxiliary kinetic and
auxiliary-antifield/derivative coefficients. The particular
combination entering the source requires the remaining joint
normalization. A complete finite canonical change, including its
induced gauge-antifield vertex and source change, verifies that
the combined Ward operation is unchanged.

The [ordinary generator calculation](q1_gauge_matter_generator.md)
now provides an actual particular restoration of the
antifield-free \(c\bar\phi\psi_+\) channel. Its matter-antifield
and scalar-antifield triangles fix the finite generator remainder.
The opposite bulk counterterm, together with the calculated
positive field-source term, gives the exact ordered identity

\[
\begin{aligned}
&\sum_B\rho_B\left[\frac{\rho_B+\rho_B^T}{2},\rho_A\right]
+\sum_B[\rho_B,\rho_A]\frac{\rho_B+\rho_B^T}{2}\\
&\qquad+
\left[\rho_A,\sum_B\rho_B\frac{\rho_B+\rho_B^T}{2}\right]=0.
\end{aligned}
\]

The [two-antifield calculation](q1_gauge_matter_auxiliary_completion.md)
has now evaluated the original triangle with matter-antifield,
auxiliary-antifield and ghost/vector vertices. Its required source
counterterm has twice the relative coefficient of the field-source
term. The three calculated contributions to the \(\bar\phi F\)
coefficient cancel exactly:

\[
\begin{aligned}
&\frac{i\sqrt2g^2}{64\pi^2}\bar\phi_i
\sum_A(\rho_A^2+\rho_A\rho_A^T)^i{}_jF^j\\
&+\frac{i\sqrt2g^2}{64\pi^2}\bar\phi_i
\sum_A(\rho_A^2+\rho_A\rho_A^T)^i{}_jF^j\\
&-\frac{i\sqrt2g^2}{32\pi^2}\bar\phi_i
\sum_A(\rho_A^2+\rho_A\rho_A^T)^i{}_jF^j=0 .
\end{aligned}
\]

The remaining direct finite bulk combination is tested in
[the particular normalization calculation](q1_gauge_matter_bulk_normalization.md).
The calculated kinetic and derivative-antifield subtractions,
together with zero specified auxiliary kinetic/transformation
and auxiliary gauge-generator shifts, satisfy both complete
evaluated bulk Ward channels. Thus the \(g^2\bar\phi F\)
source coefficient is zero in this tested particular normalization.
The exact ghost/supersymmetry bulk remainder has relative
coefficients \(1/2+1/2-1=0\), with its graded signs checked
by derivatives of the original action. Remaining interacting
bulk three-/four-point and mixed identities are still required
before asserting a complete restored action.

The [interacting auxiliary/fermion/vector calculation](q1_gauge_matter_interacting_ward.md)
now derives one such order-\(g^3\) identity from the original action.
Its complete species census leaves eight matter-vector and twelve
three-vector action-breaking triangles. Their barred local coefficient is

\[
\frac{i\sqrt2g^3}{16\pi^2}\Xi^TC_d\bar\gamma_\alpha
\left[
\frac14\sum_B(\rho_B+\rho_B^T)\rho_A(\rho_B-\rho_B^T)
+\frac14\sum_{B,C}F_{BCA}(\rho_B+\rho_B^T)(-\rho_C+2\rho_C^T)
\right].
\]

The original external fields and row ordering multiply this coefficient.
Both individual vertex remainders, their full continued kernels and the
hatted-vector pole are retained. An explicit local extension of the
previous two-point normalization cancels every ordered word. Four full
open replays check 38,208 matrix entries.

The [independent abelian gauge Ward calculation](q1_gauge_matter_interacting_brst.md)
now verifies compatibility of those same counterterms for one original
abelian factor with \(\rho^T=\rho\). At arbitrary nonexceptional
barred external momenta, its full \(c\Psi\Psi\) finite coefficient is

\[
(-2-1+3)\frac{ig^3}{16\pi^2}
C_d\bar{\slashed q}\gamma_5\rho^3=0.
\]

The three numbers are independently calculated from the original loop,
kinetic counterterm and vertex counterterm. The complete continued
remainder, hatted pole and Yukawa/scalar cancellation are retained.
The replay checks 30,464 open matrix entries. The [Stage 31 calculation](../stage31/nonabelian_gauge_ward.md) now checks
the complete nonabelian local c/Psi/Psi condition, including the original
internal-ghost family and gauge-generator counterterm. Other bulk
identities and physical-current matching remain separate.

## Reproduction

Run the exact stored certificates in fresh interpreters:

    python stage30/run_all.py --check

Independent lanes can run concurrently:

    python stage30/run_all.py --check --jobs 2

To additionally regenerate all twelve complete finite-forest ledgers
and all eight complete open-breaking graph ledgers:

    python stage30/run_all.py --full --check

The default runner includes the independent reviews and the source
completeness censuses. Reviews are internal AI reviews, not external
peer review. No new score or rubric change is assigned.

