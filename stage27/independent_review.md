# Independent mathematical review of Stage 27

This review is separate from the implementation of the claims being
reviewed. Scores below concern the existing rubric. Passing a finite
calculation is not used to infer an unrestricted theorem.

## B3: full formal flavour matching

**Recommendation: B3 3/4 to 4/4.**

The reviewed files are flavour_matching.md and flavour_matching.py.
An independent execution of the script passes all **37 groups and
23,043 exact entries**.

The local normalizer argument was checked against the literal
enumeration lemma and deformation calculation in monograph/main.tex.
Under those existing admissibility assumptions, degree-minus-one local
functionals have only the quadratic types \(\mathcal B\mathcal A\) and
\(\beta\gamma\), without derivatives; degree at most minus two is empty.
Thus the proof is not discarding nonlinear or derivative generators
that are present in its stated complex.

The kinetic equations identify all three Dolbeault blocks of each
quadratic generator. Gauge equivariance restricts its gauge block to
the centroid; the nonzero normalized semisimple bracket kills that
block. The remaining full matter generator is precisely the uniform
\(N_m\). This establishes the normalizer on the entire local
functional, including the top Dolbeault and antifield terms.

The quantum argument requires more than an unchanged finite-dimensional
Berezinian. The initial review therefore requested an explicit
compatibility check with the local flavour-current anomaly. Equation
(8a) now provides that check: the mixed holomorphic wheel for a
constant \(m\) is the integral of
\(\partial\operatorname{tr}_{\mathcal R}(m\mathcal A\wedge
\partial\mathcal A)\), and vanishes on compactly supported
configurations. A spacetime-dependent parameter has the retained
\(\partial m\) term. Constant transport of the fields, couplings and
sources is therefore not being confused with an anomaly-free local
flavour Ward identity.

Together with the exact cancellation of \(G\) and its inverse dual on
every internal edge, the vanishing uniform quadratic BV contraction,
and the naturality of source subtraction, this supplies the quantum
homotopy along the constant formal flavour change. The original source
prescription is transported as part of this homotopy.

For necessity, the induction removes the leading coefficient of the
actual local homotopy arrow. It does not merely cancel a discrepancy
between its endpoints. The degree-minus-one normalizer calculation
identifies that coefficient; the explicit flavour homotopy removes it,
and the residual arrow begins one loop order later. This preserves
stabilizer effects on later couplings. Completeness in the loop
filtration gives the formal product. The proof uses the already cited
local reconstruction and homotopy framework, rather than adding a
formality assumption.

The ordered action has the correct sign:
\[
R_HR_G=R_{GH},\qquad [m\cdot,n\cdot]=-[m,n]\cdot.
\]
Direct substitution and the exponential give the same complete
eleven-tensor matrices through order six. The independent factorization
reconstructs the same action. Both full stabilizer systems were checked:
the pure-cube family has finite-order dimension \(5N+3\), while the
Fermat family has eight terminal truncation parameters which do not
extend. The infinite conclusions follow from the displayed exact
coefficient equations, not from extrapolation of these six tests.

No B1 relative-BRST or B4 arbitrary-source cancellation claim follows
from this review.

## E3: original completed matter source in BMHV

**Recommendation: E3 0/2 to 1/2.** This is a complete calculation of
the stated adjoint, zero-superpotential, two-gaugino channel. It is not
the full matter-sector completion required for E2 or E3 at full weight.

The reviewed source is the original
\[
\operatorname{tr}\!\left[
\bar\phi\bigl(\psi_+ +i\sqrt2\,\bar F^\ddagger\bigr)\right].
\]
The BMHV calculation derives its breaking from the matter action and
its continued supersymmetry transformations. It does not infer the
coefficient from a chiral-current anomaly or assume a supersymmetric
descent from a separate current calculation.

The two relative signs in the three-fermion breaking were checked
directly. Varying the vector in the matter kinetic term passes an odd
variation through the first matter fermion and gives \(-ig/2\).
Varying the scalar in the antichiral Yukawa passes two odd fields and
gives \(-2ig\). Exchanging the two matter slots reverses both the
adjoint color tensor and the fermion order, so the required
four-dimensional Fierz identity is the symmetric two-slot identity.
The continuation is retained before this identity is used.

Independent executions pass all **94 original-convention checks**,
all **192 actual-Clifford tensor entries**, and all **48 separate
sequence-pole conditions**. The independent Clifford program does not
call the ring evaluator or its evanescent-word implementation. Its
dimension dependence also has a direct proof: the physical-direction
sum vanishes by the four-dimensional Fierz identity; the hatted term in
the breaking has zero constant-spinor bilinear; each hatted propagator
pair in the remaining term contributes the same
\(\Gamma_m^2=-1\) contraction. There are only two slash numerators.
Thus the unaveraged numerator is exactly linear in \(d-4\), rather
than being inferred by fitting the two integer-dimensional checks.

The radial integral and numerator give
\[
\frac{-4i(d-4)}{4}\,
\Gamma\!\left(\frac{4-d}{2}\right)
\longrightarrow 2i.
\]
The complete original external-spinor matrix has the two nonzero
entries \(2i\) and \(-2i\) in the dotted antisymmetric block; all entries
with an undotted external gaugino vanish. The second fermion
derivative explains the factor two between this matrix and the local
density coefficient.

The species census covers all 276 candidate words in the 1PI
calculation. The added unrestricted connected census also checks the
eight bridge matchings; their closed-source colors vanish by
\(F_{aAa}=0\). Thus they cannot change the claimed closed-source
answer. No claim is made for an arbitrary open-color source.

The finite-counterterm argument retains the antifield completion:
every bulk antibracket leaves a matter factor and therefore cannot
produce a pure two-gaugino term. For finite source changes, dimension,
ghost degree, parity, and the gauge-invariant local normal-product
prescription exclude a two-gaugino primitive. The capable
single-adjoint candidates have zero invariant trace; \(V\bar\lambda\)
is gauge noninvariant. Ghost-antifield terms such as
\(c\lambda^\ddagger\) and nonminimal terms have the right dimensions
in some cases but retain a ghost or antifield in this output. The
identically zero classical insertion is renormalized linearly as zero.
These are the stated source-prescription conditions, not a claim of
universality under arbitrary independent source redefinitions.

An independent comparison execution checks all **16 original spinor
entries** and **eight source-normalization entries** against the
existing heat-kernel calculation after its explicit gauge-BRST
correction. The common local coefficient is
\[
\frac{i\sqrt2\,g^2}{16\pi^2}
\operatorname{tr}_{\rm ad}
\bigl(\bar\lambda_{\dot a}\bar\lambda^{\dot a}\bigr).
\]
The scope does not include nonzero superpotential, general complex
matter representations, other matter pairs, or a full relative-source
descent theorem.

## B4: arbitrary original sources and their contact remainder

**Recommendation: B4 1/5 to 5/5.** The revised
all_source_theorem.md supplies a theorem, not a finite-loop
extrapolation. An independent execution of all_source_coherence.py
passes all **74 checks**, including nonzero binary contacts, a
nonzero contact correction to the source homotopy, and a nonzero
positive-loop contractible remainder. The new supported-defect inverse
and square-zero normalization also pass on two original-source
examples at loop orders zero and one. The separate recorded free
homotopy and contact certificates pass 272 and 300 checks,
respectively.

The new input beyond Stage 23 is the actual local classical
contraction on every original polynomial jet. The original free
matrices give an idempotent anticommutator on the linear jet module.
On field arity \(m\), the sum of its commuting copies has spectrum in
\(\{0,\ldots,m\}\) as a polynomial identity over the derivative ring.
The displayed interpolation polynomial therefore gives the inverse
on every nonzero counting degree, without an inverse derivative.
The homotopy and its side conditions follow algebraically for
arbitrary arity. This reasoning also excludes a hidden
derivative-dependent Jordan block. No finite collection of tested
momenta or jet orders is used to obtain the unrestricted statement.

The separate source-block extension is necessary. Its normalized sum
is exactly the graded average of the ordered tensor-trick homotopy:
on a tensor with \(k\) contractible blocks, each such block is first
in the fraction \(1/k\) of the orders. This proves the contraction on
every source arity. Merely extending the unary homotopy by a Leibniz
rule would give the wrong coefficient.

The initial draft used a linear perturbation construction without
establishing that its inclusion was a source coalgebra map. Both
independent reviewers identified that gap. The revised Section 5
repairs it by constructing the genuine formal source section first.
Its defining fixed-point equation is triangular in loop degree,
coupling degree and source-arity loss. The tangency defect satisfies
an equation whose right side has strictly positive filtration, so it
vanishes coefficient by coefficient. This argument does not assume
in advance that the transferred source vector field squares to zero.
That property then follows from the left inverse. The set-partition
Taylor extension is consequently a coalgebra map, and the
transferred differential is a coderivation.

Normalizing this section by the **actual ordinary graph transfer**
fixes the specified source prescription. The remaining homotopy is
constructed for exactly those two maps. Its supported defect
commutes with the differential and has zero leading coefficient;
the displayed inverse series removes it. Replacing the resulting
homotopy by its product with the differential and itself preserves
the contraction, enforces square zero, and retains both side
conditions. This proof is an operator identity on the complete
source coalgebra. The homotopy need not itself be multiplicative or
a coalgebra map.

Source naturality was checked separately from that linear identity.
The ordinary renormalized graph map is a formal map with connected
Taylor coefficients; its full extension includes every set
partition. These coefficients are multilinear over a finite source
algebra, so substitution along a map of source algebras commutes with
the construction. The finite-cutoff exponential Ward identity
retains the binary BV contact for nonclosed sources. The forest
recursion and the cited A3 local reconstruction transport all of
these coefficients. The revised locality paragraph correctly
restricts the shrinking-kernel estimate to local counterterm/contact
subgraphs; it does not declare ordinary finite-scale propagator
graphs to be local.

The final remainder has the explicit primitive
\[
\sum_{\beta+\gamma=\alpha}
(h_{\infty,\hbar}^{*})_\beta
(\widehat s^{\rm sources})_\gamma\mathcal O.
\]
Every entry is specified by ordinary original-theory graphs and
finite recursions. At fixed loop degree, coupling degree and input
arity, the iteration bound is finite, and each coefficient has
finite jet order. This meets the rubric's requirement that the
remainder be determined at every order. Evaluating a particular
interacting number still requires its specified graph integrals;
that is not a missing existence or coherence theorem.

The explicit all-loop contact family is a useful nonzero control:
arbitrary acyclic source graphs do not simply vanish. Their
contractible contribution is retained in the homotopy remainder.
This result concerns the total BV source complex. It neither removes
nor assumes away the separate B1 relative-BRST issue.

## F2: status of the separate adjointness calculation

The exact reflection certificate adjoint_reflection.py passes **823
gates** in the original 56-component square-zero gauge. The accompanying
proof supplies the missing \(K\) Ward implication while retaining the
arity-two contact homotopy, and proves reflection covariance of the
renormalized graph construction.

Its quantum conclusion still requires a complete one-loop
\(\mathfrak{psl}(4|4)\)-equivariant quantization. The current N4
definitions assume that quantization; the retained engine verifies
selected families. Stage 22's N1 super-Poincare existence theorem does
not supply the full superconformal ghost complex. The proof has been
corrected to state this dependence explicitly.

The bilinear Ward equality uses no Gram inverse on the original closed
sources. A matrix adjoint requires passage to a nondegenerate physical
weight block after exact and null directions are removed. That
restriction is now explicit as well.

**Recommendation: no additional F2 point from the present conditional
argument.** A matching complete anomaly-cohomology theorem or an exact
full restoring-counterterm certificate would discharge the remaining
input.
