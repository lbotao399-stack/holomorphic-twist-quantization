# Dimensional-regularization recovery at every loop order

This calculation uses the original extended Batalin–Vilkovisky action,
including the fields, antifields, ordinary gauge ghosts and rigid
supersymmetry ghosts. It does not delete an external field or replace an
original propagator by its holomorphic part. The dimensional continuation
and the charge-conjugation convention are those of
[Stage 25](../stage25/report/dr_composite.tex).

There are two distinct outputs. The equations below give a triangular
recovery procedure for every loop coefficient from ordinary original-theory
graphs. The accompanying exact programs implement its ordered algebra and
the open evanescent Clifford algebra needed by its counterterms. They do
not supply the values of an original graph that has not been evaluated.
In particular, the two-loop scalar calculations in this stage are not
being called the full physical supercharge.

## 1. The complete action breaking

Use the repository's bare action notation \(\Sigma_d\). The superscript
\((n)\) on a counterterm denotes its coefficient at loop degree \(n\),
including its singular, finite restoring, finite invariant and evanescent
parts. Thus

\[
\Sigma_d=S_d+\sum_{n\geq1}\hbar^n S_{\mathrm{ct},d}^{(n)}.
\]

The coefficient \(\Delta^{(n)}\) is the loop-degree-\(n\) part of the
**complete** bare action breaking \(\tfrac12(\Sigma_d,\Sigma_d)\).
The Batalin–Vilkovisky antibracket is symmetric on two even action
functionals. Therefore

\[
\begin{aligned}
\Delta^{(0)}&=\tfrac12(S_d,S_d),\\
\Delta^{(1)}&=(S_d,S_{\mathrm{ct},d}^{(1)}),\\
\Delta^{(2)}&=(S_d,S_{\mathrm{ct},d}^{(2)})
 +\tfrac12(S_{\mathrm{ct},d}^{(1)},S_{\mathrm{ct},d}^{(1)}),\\
\Delta^{(3)}&=(S_d,S_{\mathrm{ct},d}^{(3)})
 +(S_{\mathrm{ct},d}^{(1)},S_{\mathrm{ct},d}^{(2)}),\\
\Delta^{(n)}&=(S_d,S_{\mathrm{ct},d}^{(n)})
 +\frac12\sum_{k=1}^{n-1}
 (S_{\mathrm{ct},d}^{(k)},S_{\mathrm{ct},d}^{(n-k)}).
\end{aligned}
\tag{1}
\]

The quadratic counterterm term in the two-loop line cannot be omitted
for the full supersymmetric action: antifield counterterms encode the
renormalization of the symmetry transformations. A simplification valid
in an Abelian calculation with no such counterterms is not an identity
of the present action. The general action-principle relation and this
distinction are explicit in [Bélusca-Maïto et al., Section 4,
equations (4.7)–(4.9)](https://arxiv.org/html/2109.11042v2#S4).

At each order first subtract the proper ultraviolet subdivergences in
the full dimensionally continued tensor algebra. The remaining pole
determines the singular bulk counterterm. After the lower orders have
been restored, the finite local Slavnov–Taylor breaking at the next
order is closed under the classical extended differential. The
anomaly-cohomology theorem used in
[Stage 22](../stage22/physical-quantization-and-ghosts.tex) then permits
its cancellation, provided the total cubic gauge-anomaly trace vanishes
and the stated semisimple, flat-space, massless perturbative assumptions
hold. The invariant finite counterterms and source normalization still
have to be fixed. This is an existence and finite linear-solving step;
it does not assign numbers to the required loop integrals.

For a complex matter representation the ordinary gauge-breaking part
of \(\Delta^{(0)}\) is retained along with its supersymmetry-breaking
part. Restoring the latter alone does not restore the original theory.

## 2. Source insertions and the exact triangular equations

For an original local operator \(\mathcal O\), write its bare source
coefficient as

\[
\mathcal O_d+\sum_{n\geq1}\hbar^n\delta\mathcal O_d^{(n)}.
\]

Each \(\delta\mathcal O_d^{(n)}\) contains **all** poles, including
evanescent operator mixing, and the specified finite source terms.
Products of sources require their coincident-source counterterms as
well. Source subtraction does not assume that \(\mathcal O\) is closed.

Use \(R^{(n)}\mathcal O\) for the coefficient of loop degree \(n\)
in its ordinary renormalized one-particle-irreducible insertion, and
\(\Gamma^{(n)}\) for the restored bulk effective action at that degree.
These are the one-particle-irreducible versions of the ordinary
Bogoliubov data in [Stage 23](../stage23/physical-shortcut-theorem.md).
Here \(R^{(0)}\mathcal O=\mathcal O\) and \(\Gamma^{(0)}=S\):
there is no nontrivial one-particle-irreducible classical source graph.
All source terms are computed by differentiating ordinary source
graphs, before inserting an unknown quantum variation.

The renormalized insertion Ward identity is

\[
\left(\sum_{a\geq0}\hbar^a\Gamma^{(a)},
       \sum_{b\geq0}\hbar^bR^{(b)}\mathcal O\right)
=\sum_{a,b\geq0}\hbar^{a+b}R^{(a)}s_b\mathcal O,
\qquad s_0\mathcal O=(S,\mathcal O).
\tag{2}
\]

It gives the full first three corrections, with their order fixed:

\[
\begin{aligned}
s_1\mathcal O={}&(\Gamma^{(1)},\mathcal O)
 +(S,R^{(1)}\mathcal O)-R^{(1)}s_0\mathcal O,\\
s_2\mathcal O={}&(\Gamma^{(2)},\mathcal O)
 +(\Gamma^{(1)},R^{(1)}\mathcal O)+(S,R^{(2)}\mathcal O)\\
&-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O,\\
s_3\mathcal O={}&(\Gamma^{(3)},\mathcal O)
 +(\Gamma^{(2)},R^{(1)}\mathcal O)
 +(\Gamma^{(1)},R^{(2)}\mathcal O)+(S,R^{(3)}\mathcal O)\\
&-R^{(1)}s_2\mathcal O-R^{(2)}s_1\mathcal O
 -R^{(3)}s_0\mathcal O.
\end{aligned}
\tag{3}
\]

At every order the recursion is

\[
\boxed{
s_n\mathcal O=
\sum_{a=0}^{n}(\Gamma^{(a)},R^{(n-a)}\mathcal O)
-\sum_{a=1}^{n}R^{(a)}s_{n-a}\mathcal O.}
\tag{4}
\]

The right side only contains ordinary graph data and already computed
lower-loop source variations. Its locality is the composite quantum
action principle after proper source and contact subtractions. It is
not a declaration that each separate effective-action graph is local.
The inverse ordinary-insertion map is only used on this Ward-compatible
image, never on arbitrary nonlocal functionals.

An expanded geometric inverse of the ordinary insertion map would
separately apply \(R^{(a)}\) to nonlocal effective-action terms outside
its specified source domain. Equation (4) avoids that problem: each
previous \(s_{n-a}\mathcal O\) is reconstructed as a local source
before the next insertion is evaluated. The complete right side must
be combined before reconstructing \(s_n\mathcal O\).

There is a valid ordered formula for a **finite local source change**.
Use the existing Stage 23 notation
\(dZ_I=1+\sum_{a\geq1}\hbar^aZ_a\), with \(Z_0=1\), on the
common complete original local-operator complex. If the reference
and dimensional-regularization source prescriptions are related by
this calculated finite map, their coefficients satisfy

\[
s_n^{\mathrm{DR}}\mathcal O=
\sum_{r=0}^{n}(-1)^r
\sum_{\substack{a_1,\ldots,a_r\geq1,\ b,c\geq0\\
a_1+\cdots+a_r+b+c=n}}
Z_{a_1}\cdots Z_{a_r}\,s_b^{\mathrm{ref}}Z_c\mathcal O.
\tag{5}
\]

The empty product at \(r=0\) is the identity. Expanding the inverse
of \(dZ_I\) proves (5). All compositions now have a common local
domain. The program verifies this ordered algebra, not an unspecified
extension of \(R^{(a)}\) to arbitrary nonlocal functionals. The
coefficients \(Z_a\) must themselves be computed; setting them to
zero would not evaluate the original dimensional-regularization
source prescription.

The full restored master equation and the graded Jacobi identity
imply that the effective Ward operation squares to zero. Applying
(2) twice to its Ward-compatible image and using its leading identity
insertion gives \(\sum_{a=0}^n s_a s_{n-a}=0\) for every \(n\).

The source-degree extension is obtained by differentiating (2) with
respect to every source, with the original source ordering and its
Grassmann signs. Its extra terms are the contact operations, rather
than a Leibniz rule imposed on \(s_n\).

The coefficients \(s_n\) act on the **total original source complex**.
The physical Noether coefficients \(Q_n\) require the joint current
normalization and relative gauge-BRST identification already stated in
[the physical Ward construction](../stage23/physical-ward-identity.md).
Equation (4) does not remove that separate hypothesis.

## 3. What is needed at two loops

The dimensionally regulated action principle differentiates
\(\tfrac12(\Sigma_d,\Sigma_d)\) with respect to the operator source.
Through degree two it requires all of the following:

- Genuine two-loop graphs with the direct evanescent source variation
  and with the action-breaking insertion \(\Delta^{(0)}\).
- One-loop graphs with those insertions and one first-order bulk
  counterterm, including its evanescent and finite restoring parts.
- One-loop graphs with \(\Delta^{(1)}\), and the complete direct
  source variation of \(\delta\mathcal O_d^{(1)}\).
- First-order source counterterms inserted into the relevant one-loop
  graphs, as well as contact counterterms of the double insertion.
- The local terms from \(S_{\mathrm{ct},d}^{(2)}\),
  \(\delta\mathcal O_d^{(2)}\) and the quadratic term in (1).
- The lower-order insertion subtractions
  \(-R^{(1)}s_1\mathcal O-R^{(2)}s_0\mathcal O\) in (3).

The list follows by expanding the original action principle, not by
equating a two-loop coefficient to a previously known holomorphic
answer. The degree census in [recovery_recursion.json](recovery_recursion.json)
records every action/source combination through degree four. The
remaining graph degree includes the lower-order counterterm vertices
of the ordinary subloop-renormalized graph expansion; it is not a
list restricted to bare topologies.

## 4. Open evanescent tensors must survive each forest contraction

In the existing convention, the hatted Clifford matrices satisfy
\(\{\Gamma^m,\Gamma^n\}=-2\hat g^{mn}\).
Their antisymmetrized word uses unit-weight antisymmetrization.
The two-factor identity is

\[
\Gamma^m\Gamma^n=-\hat g^{mn}+\Gamma^{[m}\Gamma^{n]}.
\tag{6}
\]

The second term is a necessary part of an open counterterm vertex.
For a word of rank \(r\), right multiplication is exactly

\[
\Gamma^{[m_1\cdots m_r]}\Gamma^n
=\Gamma^{[m_1\cdots m_r n]}
-\sum_{j=1}^{r}(-1)^{r-j}\hat g^{m_jn}
 \Gamma^{[m_1\cdots\widehat{m_j}\cdots m_r]}.
\tag{7}
\]

The hat over an index in (7) denotes omission of that index. It is not
a deletion of a state. Iterating (7) expands every finite open word
into metric products and every surviving antisymmetric word.
[recovery_clifford.py](recovery_clifford.py) implements precisely this
identity with rational coefficients. Its scalar evaluator refuses to
evaluate an expression with a surviving open word.

After the two ends are sewn, the all-rank scalar contraction is

\[
\boxed{
\Gamma^{[m_1\cdots m_r]}\Gamma_{[m_1\cdots m_r]}
=(-1)^{r(r+1)/2}\prod_{j=0}^{r-1}(d-4-j).}
\tag{8}
\]

To prove (8), repeated indices in either antisymmetric word vanish.
For distinct indices each ordered tuple contributes
\((-1)^{r(r-1)/2}(-1)^r\): the first sign is the number of
interchanges needed to pair the matrices, and the second is the
product of their \(-1\) squares. Counting the distinct ordered tuples
gives the displayed falling factorial. Alternatively, sewing by (7)
gives its polynomial continuation directly. Integer-dimensional
matrix tests check this algebra; they are not used to infer its
dimension dependence.

Already at rank two,

\[
\Gamma^{[mn]}\Gamma_{[mn]}
=-(d-4)(d-5)
=-2\epsilon-4\epsilon^2,
\qquad d=4-2\epsilon.
\]

Consequently

\[
\frac{\Gamma^{[mn]}\Gamma_{[mn]}}{\epsilon}
=-2-4\epsilon,
\qquad
\frac{\Gamma^{[mn]}\Gamma_{[mn]}}{\epsilon^2}
=-\frac2\epsilon-4.
\tag{9}
\]

Taking the four-dimensional limit of either separate open factor
before sewing gives zero and loses these terms. The old one-loop
metric-part evaluator is not a tensor-valued subgraph counterterm
evaluator. Even at a terminal evaluation with several external
fermion chains, it requires an additional proof that every nonscalar
constant-spinor tensor has zero coefficient.

For the actual subtracted two-loop nested integral, the full pole
coefficients change the finite number: the independent calculation
in this stage obtains **1**, with the original scale logarithms
cancelling. Equation (9) is the algebraic obstruction, not a substitute
for that integral or for a supercharge amplitude.

### Two distinct constant-spinor chains

The original common commuting hatted spinor obeys
\(s_0^T\widehat C s_0=1\). Its rank-one and rank-two
antisymmetric Clifford bilinears vanish, but the rank-three charge
word is symmetric. The complete quartic identity and exact
counterexample in [chiral_hat_state.md](chiral_hat_state.md) show that
the scalar normalization does not fix the product of two rank-three
bilinears. A separate normalized trace on each chain would lose it.

[recovery_two_chains.py](recovery_two_chains.py) implements the exact
all-rank terminal contraction of two distinct chains. Every
antisymmetric word is retained until all its index contractions are
known. Independent contracted state tensors remain explicit. The
Laurent helper rejects a missing continuation of such a tensor rather
than assigning zero. Its [2,078-check certificate](recovery_two_chains.json)
includes all paired words through six letters, every division into
two chains, and every relative permutation of two rank-four words,
compared with complete Clifford matrices in three different states.

For the leading mixed two-loop source, the
[complete branch proof](two_loop_mixed_hat_certificate.md) establishes
that every candidate rank-three pair has zero coefficient before
integration. This permits the terminal metric rule for that specific
graph family. Higher couplings or other sources require their own
proof or explicit evanescent source data. The all-order recursion
includes those data; it does not eliminate their calculation.

### Any finite number of chains

[chiral_many_chains.py](chiral_many_chains.py) removes the two-chain
restriction from the terminal algebra. After expanding the complete
Clifford words, every original dummy label still has total incidence
two among metric ends and antisymmetric slots. A connected metric
component is therefore a cycle, contributing one factor of \(d-4\),
or a path with two antisymmetric endpoints. Repeated endpoints on one
blade give zero. The remaining tensor is the exact contraction graph
of the distinct original state bilinears.

The algorithm canonicalizes that graph with every local slot sign,
factors its disconnected components and retains each connected
state tensor. Parallel-edge permutations change two blade signs and
leave their product unchanged. A sign-reversing graph automorphism
forces an exact zero. The finite expansion and finite vertex
permutation set prove termination for every finite input; no fixed
maximum rank or number of chains is imposed. Two-vertex components
agree with the ordered-rank convention of the two-chain implementation.
The [complete proof and matrix certificate](chiral_many_chains.md)
include genuine three-, four- and six-chain contractions.

These are formal contractions of complete original words, with no
additional dimension-specific Fierz quotient. Each surviving connected
tensor still requires compatible continuation and source/contact
normalization, or a proof of cancellation in the full graph sum.
The [remaining cubic-source assessment](two_loop_remaining_obstruction.md)
already exhibits original two-loop numerators where a rank-three
pair survives. Thus this requirement is not confined to hypothetical
higher-loop diagrams.

The [left regular module calculation](chiral_regular_module.md)
tests a possible realization of the scalar Clifford word functional.
It reproduces that functional on every bare word, but its normalized
closed trace gives the original rank-one source tensor a different
value from its open spinor pairing. The complete exterior-basis
resolution forces the discrepancy for a cyclic extension containing
those source tensors. A scalar source rescaling fails after a second
source sewing. The 1,757-check certificate includes both obstructions;
no new all-loop prescription follows from the bare-word identity.

## 5. Finite computation at each requested order

Fix an original source polynomial, its finite derivative words, loop
order and coupling degree. Graph valence bounds give finitely many
graphs at this coefficient. Each graph has finitely many Clifford
factors and hence finitely many open antisymmetric ranks. The ultraviolet
forest formula contracts complete local tensor counterterms into the
remaining original graphs, using (7) before (8).

With ultraviolet poles separated from infrared poles by nonexceptional
external momenta or a properly subtracted infrared rearrangement, a
graph of total loop degree \(n\), including its counterterm vertices,
has Laurent pole order at most \(n\). Positive epsilon coefficients
through degree \(n\) of its tensor and lower-loop factors therefore
suffice to determine its finite coefficient, when the open tensor basis
is regular at \(d=4\). The antisymmetric Clifford basis in (7) has
this property. Introducing an inverse Gram matrix with an artificial
\(1/(d-4)\) singularity would require additional expansion orders;
such a singular change of basis is not used here. The four-dimensional
limit is taken after the complete forest sum. In particular, retaining
only the one-loop finite source coefficient is insufficient input for
the next loop order.

Arbitrary derivative words are individual finite polynomial inputs to
this procedure. The [derivative calculation in this stage](README.md)
also supplies a generating construction, so no maximum derivative
order is imposed by the method. Its proved scope and evaluated source
channels are stated separately.

The choice of evanescent basis and finite source terms affects later
coefficients. It must be kept in the source-matching equations. The
need for evanescent double-insertion counterterms and their finite
scheme dependence is established in [Herrlich and Nierste,
Sections 3–5](https://arxiv.org/html/hep-ph/9412375v2).

## 6. Executable verification and boundary

Run from the repository root:

```bash
python stage28/recovery_clifford.py
python stage28/recovery_recursion.py
python stage28/recovery_two_chains.py --check
python stage28/chiral_regular_module.py --check
python stage28/chiral_many_chains.py --check
```

The Clifford certificate checks 5,120 entries of complete open matrices,
97 independently implemented terminal contractions, symbolic sewing
through rank six, and 96 exact rank/pole coefficients. It has a nonzero
negative control for premature removal of the open rank-two word.

The recursion certificate compares the ordered **local matching**
formula with an independent coefficient recursion through degree nine,
checks all matching convolutions, and evaluates noncommuting exact
source maps and nilpotency on a separate finite complex. Missing
input orders and floating-point input are rejected. Those finite-complex
tests verify the implementation; they neither certify diagram completeness
nor assign physical amplitudes.

The exact all-order recovery equations are thus specified. An evaluated
full \(Q_2\), or a table of every \(Q_n\) in a fixed original
prescription, requires the corresponding original graph and source
counterterm data. Neither an existence theorem nor the already known
holomorphic fan coefficient fills those missing entries.
