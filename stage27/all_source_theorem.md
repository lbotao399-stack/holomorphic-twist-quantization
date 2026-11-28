# Original-source homotopy, including arbitrary contact multiplicities

## Scope and the new issue being resolved

Stage 23 already gives an all-order formal perturbation formula **assuming**
a local classical contraction on the chosen source complex. Repeating that
formula is not a new result. The construction below supplies the local
contraction on every original polynomial jet, extends it to the complete
source coalgebra rather than assuming product compatibility, and gives a
coefficient recursion whose inputs are ordinary original-theory graphs.
The explicit Gaussian examples include negative-charge sources, nonzero
contacts at every loop order, and nonzero quantum homotopy corrections.

The domain is the coefficientwise finite-jet polynomial space of Stage 26.
Each coefficient of the formal couplings and \(\hbar\) is a finite sum of
polynomials in finitely many jets of the original fields and antifields.
All original cochains are allowed; no charge or ghost-number half-space is
imposed. A finite source list may be enlarged during the calculation.
At source order \(r\), its graded source algebra is truncated above
degree \(r\), exactly as in `stage26/source_locality.md`.

The bulk QME and local renormalization/reconstruction theorems are the
already established A1 and A3 inputs. Keep a fixed original bulk and
source subtraction prescription, including its finite coefficients. The
holomorphic comparison keeps the matched formal coupling
\(\bar W(\hbar)\); it does not set that coupling equal to its classical
value by assertion. The result below is a statement about the **total BV
source complex**. The independent relative-BRST requirements needed to
interpret physical Noether operators remain B1/B2 data.

## 1. A finite local formula on every original polynomial jet

Use the literal free differential \(Q_{\rm lin}\) and the constant signed
transpose \(h^*\) of the manuscript homotopy. Their complete matrices are
reconstructed from the original action in
`stage22/homotopy-bridge-manuscript.py` and exposed by
`stage23/manuscript_free.py`. They satisfy, as matrices over the polynomial
ring in all four derivative variables,

\[
Q_{\rm lin}^2=0,
\qquad(h^*)^2=0,
\qquad h^*Q_{\rm lin}h^*=h^*.
\tag{1}
\]

Extend both odd maps to the original polynomial jet algebra by the graded
Leibniz rule. In the following calculation, \(N\) denotes their even
anticommutator,

\[
N=Q_{\rm lin}h^*+h^*Q_{\rm lin}.
\tag{2}
\]

It is unrelated to the charge used in Stage 26. On the linear jet module,
equation (1) gives the exact polynomial identity

\[
N^2=Q_{\rm lin}h^*Q_{\rm lin}h^*
+h^*Q_{\rm lin}h^*Q_{\rm lin}=N.
\tag{3}
\]

This is an identity of differential operators, not an identity after a
momentum substitution. On the tensor product of \(m\) jet factors, the
\(m\) copies of (3) commute. Their sum therefore obeys

\[
N(N-1)\cdots(N-m)=0.
\tag{4}
\]

For example, expand each factor into the two algebraic direct summands
given by an idempotent and its complement. A summand with \(k\) factors
in the first summand has eigenvalue \(k\). This argument is valid over
the polynomial differential-operator ring and requires neither a
derivative-dependent inverse nor a finite-dimensional jet truncation.
The operators commute with the graded permutations, so (4) descends to
the graded-symmetric polynomial algebra. In particular, derivative
entries cannot supply an unaccounted Jordan block.

For field arity \(m\ge1\), the following quotient is a **polynomial**:

\[
\frac{1-\prod_{k=1}^{m}(1-N/k)}{N}.
\]

There is no division by an operator in this notation: the numerator has
zero constant coefficient, and polynomial division is performed first.
Define the local homotopy on that arity by

\[
h^*_{\rm pol}
=h^*\frac{1-\prod_{k=1}^{m}(1-N/k)}{N},
\qquad h^*_{\rm pol}(1)=0.
\tag{5}
\]

For the first three arities this is

\[
h^*,\qquad \frac12h^*(3-N),\qquad
\frac16h^*(11-6N+N^2).
\]

Because \([Q_{\rm lin},N]=[h^*,N]=0\), equations (4)–(5) give

\[
Q_{\rm lin}h^*_{\rm pol}+h^*_{\rm pol}Q_{\rm lin}
=1-\prod_{k=1}^{m}(1-N/k),
\qquad (h^*_{\rm pol})^2=0.
\tag{6}
\]

The product \(\prod_{k=1}^{m}(1-N/k)\) is the complete retained-sector
map; the right side of (6) is its complement. The product is evaluated
as a polynomial in the original coordinates, including all derivative
and antifield terms. Its image is the polynomial algebra of
the free Dolbeault modules already identified by the literal free-action
certificate. Its differential need not vanish. Thus the retained sector
is still present; it has not been identified with cohomology or deleted.

The derivative order of \(Q_{\rm lin}\) is at most two and \(h^*\) is
constant. Equation (5) increases total jet order by at most
\(2(m-1)\). All operators in (5) commute with total spacetime
derivatives. The formula consequently acts on local operators, smeared
local densities and densities modulo total derivatives. Source test
functions and their derivatives remain coefficients throughout.

This supplies the local classical free contraction that the unrestricted
version of the Stage 23 argument could not simply assume.

## 2. The necessary second tensor extension: separate source blocks

An arbitrary product of insertion blocks must not be treated as though
the unary homotopy were a derivation. Write \(\iota_0^*,\pi_0^*\) for
the existing free comparison and section and identify their composite
with the product \(\prod_{k=1}^{m}(1-N/k)\) in (6). On one local-operator block,
the odd homotopy is (5). On \(r\) source blocks, first sum this odd
homotopy over the blocks with the original Koszul signs. Its
anticommutator with the sum of the free differentials counts
contractible **source blocks**, rather than elementary fields. Each
block-counting summand is

\[
1-\pi_0^*\iota_0^*.
\]

These are commuting idempotents on the separate tensor factors. Repeat
the polynomial interpolation (5), now through the integers \(1,\ldots,r\).
The resulting source homotopy is exactly the graded symmetrization of

\[
\sum_{j=1}^{r}
(\pi_0^*\iota_0^*)^{\otimes(j-1)}
\otimes h^*_{\rm pol}\otimes1^{\otimes(r-j)}.
\tag{7}
\]

To verify the equality, take a tensor summand with \(k\) contractible
blocks. In the symmetrized sum, each contractible block is the first
such block in exactly the fraction \(1/k\) of the orders. This is the
coefficient produced by interpolation. This also proves the side
conditions and the contraction identity on every source arity.

In this section and below, the source coalgebra is the graded-symmetric
sum of tensor products of local-operator blocks. Its maps include all
Taylor coefficients in the graded source variables. The word
"coalgebra" records the set-partition rule for composing these Taylor
coefficients; it adds no state restriction. Formula (7), expressed
using the original-coordinate polynomial (6), is a local finite sum.
It is not an assumption of multiplicativity of (5).

## 3. All source contacts come from one finite-cutoff identity

At positive cutoff the bulk QME gives the original-field differential

\[
\widehat s_L=Q_{\rm BV}+\{I[L],-\}_L+\hbar\Delta_L.
\]

For an arbitrary even source interaction \(V\), not necessarily closed,
the BV product rule gives exactly

\[
\hbar\widehat s_L e^{V/\hbar}
=\left(\widehat s_LV+\frac12\{V,V\}_L\right)e^{V/\hbar}.
\tag{8}
\]

At finite source order the exponential is a finite polynomial in the
nilpotent source variables; the finitely many negative powers of
\(\hbar\) merely record the conventional exponential normalization.
For each coefficient, multiplication by a sufficient power of
\(\hbar\) makes (8) an ordinary polynomial identity.

The bracket term in (8) is essential. The sources are not being
declared QME deformations, and their actual Ward variation is retained.
The odd vector field on source interactions

\[
V\longmapsto\widehat s_LV+\frac12\{V,V\}_L
\tag{9}
\]

squares to zero by the bulk QME, the BV product rule and the Jacobi
identity. Its source Taylor coefficients include the unary differential
and the binary contact operation. In the graded-symmetric source
convention the latter is

\[
\Delta_L(AB)-(\Delta_LA)B-(-1)^{|A|}A\Delta_LB.
\tag{10}
\]

All higher contact coefficients generated by subtraction and source
changes are retained as well.

The ordinary graph map on a source interaction is

\[
R_L(V)=W(P,I+V)-W(P,I),
\tag{11}
\]

with the prescribed bulk and source counterterms included. Its Taylor
coefficient with \(r\) inputs is the sum of connected graphs with
those \(r\) original source vertices. Its extension to all source
blocks is the sum over set partitions of the inputs: each block of a
partition supplies one connected Taylor coefficient, and the blocks
are multiplied with their Koszul signs. Thus disconnected forests and
coincident contact multiplicities are both specified, rather than
silently replaced by the unary map.

The heat-kernel commutator identity moves the differential through the
finite-cutoff Wick exponential. In graph language, it cuts each
internal edge once; bulk boundary terms cancel by the bulk QME and
source boundary terms are precisely the coefficients of (8). This
identity uses neither an upper bound on source valence nor the BPS
endpoint restriction used in Stage 24. It is an identity of the full
source exponential, so it holds at every source order before taking
the cutoff limit.

For renormalization, use the fixed scalar singular-part operation of
Stage 26 over each finite nilpotent source algebra. Differentiation
in a source, a finite field differential, and extraction of a source
monomial commute with this scalar operation. At a partial diagonal,
the counterterm is inserted as another local source vertex; the same
argument then applies inductively to the contracted graph. The finite
source partition sum and the forest recursion therefore transport (8)
including **all** source-contact Taylor coefficients. No Ward identity
requiring an arbitrary source to be closed is imposed.

The local reconstruction statement in A3 identifies the resulting
compatible effective family with its local input. One does not infer
locality by moving a finite-part operation through a singular RG map.
The local counterterm/contact subgraphs in the contracted-forest
expansion admit the shrinking-kernel estimate: every counterterm vertex
has finite jet order, and the finite lower cutoff power fixes a finite
Taylor bound. Ordinary finite-scale propagator graphs are not claimed
to have shrinking support or to be local individually. Their compatible
sum is handled by the actual local reconstruction theorem. The bound
is taken separately for each input and perturbative coefficient. No
uniformly preserved finite jet sector is needed.

## 4. A triangular calculation of the actual source Ward operations

The recursion below specifies the missing data from original graphs; it
does not use an already known physical quantum charge as an input.
Use the three nonnegative degrees

\[
(\text{loop degree},\ \text{formal coupling multi-degree},\
 \text{input source arity}-\text{output source arity}).
\tag{12}
\]

The last entry is the source-arity loss of a Taylor/coalgebra map. At
fixed input arity \(r\), it is at most \(r-1\). Each ordinary
interaction has positive formal coupling degree. Each quantum unary
correction has positive loop degree. The free binary source bracket
has degree \((0,0,1)\). Therefore every term other than the unary
\(Q_{\rm lin}\) has positive degree in (12).

In the formulas that follow, a subscript \(\alpha\) denotes one such
triple and zero denotes \((0,0,0)\). This is only a coefficient index.
The zeroth coefficient of the ordinary source graph map is the
identity. Let \((\widehat s_L)_\alpha\) denote the coefficients of
the effective source vector field (9), extended to source blocks by
the subset/unshuffle rule. They are known from the bulk effective
action, the fixed heat kernel, and ordinary source graphs.

The equation

\[
R_L\widehat s^{\rm sources}=\widehat s_L R_L
\]

gives the following explicit recursive coefficient, with
\((\widehat s^{\rm sources})_0=Q_{\rm lin}\):

\[
\begin{aligned}
(\widehat s^{\rm sources})_\alpha
={}&(\widehat s_L)_\alpha
+Q_{\rm lin}(R_L)_\alpha-(R_L)_\alpha Q_{\rm lin}\\
&+\sum_{\substack{\beta+\gamma=\alpha\\\beta\ne0,\ \gamma\ne0}}
\left((\widehat s_L)_\beta(R_L)_\gamma
      -(R_L)_\beta(\widehat s^{\rm sources})_\gamma\right).
\end{aligned}
\tag{13}
\]

Each source composition in (13) is its full set-partition composition.
Consequently (13) includes unary source mixing and every higher contact
coefficient. The right side only uses already determined coefficients
of the source Ward operator. All other entries are ordinary graph
coefficients of (11), with the bulk differential and BV kernel
displayed in (8). This is a triangular calculation, not a presumed
inverse on arbitrary nonlocal functionals.

Equation (8) and the forest induction prove that the right side is the
compatible local family specified by A3. Its finite diagonal-jet
coefficients are the actual local values of (13). At each fixed degree
there are finitely many graphs: the formal coupling degree bounds
classical vertices, loop and source order bound counterterm vertices,
and each already constructed counterterm is polynomial. These are the
same bounds proved in Stage 26. All sums and their jet orders are
therefore finite for each requested coefficient.

## 5. Genuine source maps and an explicit all-order remainder

A linear contraction on the underlying symmetric complex does not by
itself prove that a perturbed inclusion is a coalgebra map. We therefore
construct the actual formal source map first. Only afterwards do we
construct its chain homotopy.

Let \(\delta=\widehat s^{\rm sources}-Q_{\rm lin}\), with all its
Taylor coefficients calculated by (13). Write \(z\) for a formal
retained source interaction. The following is an equation for a formal
map of source interactions, with values in the original local
operators:

\[
\pi^{*,\mathrm{src}}(z)
=\pi_0^*z-h^*_{\rm pol}\,
          \delta\bigl(\pi^{*,\mathrm{src}}(z)\bigr).
\tag{14}
\]

Its nonzero coefficient is computed by substituting the previously
determined coefficients on the right. A nonlinear zero-loop,
zero-coupling term in \(\delta\) has source arity at least two; a
unary term has positive loop or coupling degree. Thus every
substitution consumes a positive unit of the degree (12). No
same-degree unknown remains. All coefficients of (14) are finite
local rooted compositions of the original source operations and (5).

Define the retained source vector field by the explicit expression

\[
\widehat s^{\mathrm{ret,src}}(z)
=Q_{\rm ret}z+\iota_0^*
       \delta\bigl(\pi^{*,\mathrm{src}}(z)\bigr).
\tag{15}
\]

Here \(Q_{\rm ret}\) is the free Dolbeault differential of the literal
free contraction. Equations (14)–(15) give
\(\iota_0^*\pi^{*,\mathrm{src}}(z)=z\) and
\(h^*_{\rm pol}\pi^{*,\mathrm{src}}(z)=0\).
To verify the chain identity without assuming the conclusion, denote
its defect in this paragraph by

\[
\Omega(z)=
\widehat s^{\rm sources}\bigl(\pi^{*,\mathrm{src}}(z)\bigr)
-\bigl(d\pi^{*,\mathrm{src}}\bigr)_z
       \widehat s^{\mathrm{ret,src}}(z).
\]

The symbol \(d\pi\) here means the derivative of the formal source
map, not a spacetime derivative. Differentiating (14), using
\(Q_{\rm lin}h^*_{\rm pol}+h^*_{\rm pol}Q_{\rm lin}
=1-\pi_0^*\iota_0^*\), and using the square-zero source Ward vector
field gives exactly

\[
\Omega(z)=
-h^*_{\rm pol}\,(d\delta)_{\pi^{*,\mathrm{src}}(z)}\Omega(z).
\tag{16}
\]

Indeed the square-zero equation at any source interaction \(v\) is
\(Q_{\rm lin}\delta(v)
+(d\delta)_v\bigl(Q_{\rm lin}v+\delta(v)\bigr)=0\).
This supplies the only cancellation used in (16). The multiplier
on the right has positive degree (12), so successive coefficient
comparison gives \(\Omega=0\). Applying \(\iota_0^*\) and using
\(\iota_0^*d\pi^{*,\mathrm{src}}=1\) then proves
\((\widehat s^{\mathrm{ret,src}})^2=0\).

The Taylor coefficients of a formal map extend to a coalgebra map
by the set-partition formula in Section 3. Consequently
\(\pi^{*,\mathrm{src}}\) is a genuine source coalgebra map, and (15)
is a genuine transferred coderivation. This conclusion is proved
from (14)–(16), not inferred from a linear perturbation-lemma formula
or a finite list of examples.

Now use the **ordinary graph** source comparison
\(\mathcal T_{\mathrm{twist},\hbar}\), including its dressing, gauge
path, Gaussian acyclic integration, counterterms, and specified
bulk matching. It is a formal source map by construction. Its
composition with (14) has unary zeroth coefficient one and may have
nonlinear tree coefficients at zero loop and coupling degree.
Those nonlinear coefficients have positive source-arity loss.

For this paragraph let
\(A=\mathcal T_{\mathrm{twist},\hbar}\pi^{*,\mathrm{src}}\).
Its formal inverse is completely specified on the source coalgebra
by

\[
(A^{-1})_0=1,\qquad
(A^{-1})_\alpha=
-\sum_{0<\beta\le\alpha}A_\beta(A^{-1})_{\alpha-\beta}.
\tag{17}
\]

This also follows by formal source substitution and is the Taylor
extension of the inverse formal map. Normalize the section by

\[
\pi_{\infty,\hbar}^*=\pi^{*,\mathrm{src}}A^{-1}.
\tag{18}
\]

Then the maps are actual source coalgebra maps and satisfy

\[
\mathcal T_{\mathrm{twist},\hbar}\pi_{\infty,\hbar}^*=1,
\qquad
\widehat s^{\rm sources}\pi_{\infty,\hbar}^*
=\pi_{\infty,\hbar}^*\widehat s^{\rm hol,sources}.
\tag{19}
\]

The direct holomorphic side retains its own renormalized contact
Taylor coefficients and its matched formal couplings.

It remains to construct a homotopy for precisely this section and
the prescribed graph map, without assuming that a different linear
perturbation construction has the same section. In the next formulas,
\(F\) is the complement of their composite, \(K\) is the original
source-block homotopy (7) restricted on both sides by that complement,
and \(E\) is its exact homotopy defect:

\[
\begin{aligned}
F&=1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar},\\
K&=F\,h^{*,\mathrm{src}}_0\,F,\\
E&=\widehat s^{\rm sources}K
   +K\widehat s^{\rm sources}-F.
\end{aligned}
\tag{20}
\]

These are full operators on the original source coalgebra; no
external field is discarded in their evaluation. Equations (19)
give

\[
F^2=F,\quad [\widehat s^{\rm sources},F]=0,\quad
FE=EF=E,\quad [\widehat s^{\rm sources},E]=0.
\tag{21}
\]

The zeroth coefficient of \(E\) is zero by the explicit free-source
identity (7). Its inverse series is therefore a finite coefficient
calculation:

\[
\begin{aligned}
((1+E)^{-1})_0&=1,\\
((1+E)^{-1})_\alpha
&=-\sum_{0<\beta\le\alpha}
       E_\beta((1+E)^{-1})_{\alpha-\beta},\\
\widetilde h^*&=K(1+E)^{-1}.
\end{aligned}
\tag{22}
\]

No spatial inverse occurs. At loop degree \(n\), total coupling
degree \(c\), and input source arity \(r\), the inverse has at most
\(n+c+r-1\) nonzero perturbation factors.

By (21), the inverse commutes with the differential, so

\[
\widehat s^{\rm sources}\widetilde h^*
+\widetilde h^*\widehat s^{\rm sources}
=(F+E)(1+E)^{-1}=F.
\tag{23}
\]

The normalized homotopy is

\[
h_{\infty,\hbar}^*
=\widetilde h^*\,\widehat s^{\rm sources}\,\widetilde h^*.
\tag{24}
\]

It has the same anticommutator (23), annihilates the section, and is
annihilated by the specified graph transfer. Its square is zero:
equation (23), together with \(F\widetilde h^*
=\widetilde h^*F=\widetilde h^*\), implies
\([\widehat s^{\rm sources},(\widetilde h^*)^2]=0\), and hence

\[
(h_{\infty,\hbar}^*)^2
=\widetilde h^*\widehat s^{\rm sources}
 (\widetilde h^*)^2\widehat s^{\rm sources}\widetilde h^*=0.
\]

The homotopy itself is a natural linear homotopy on the entire source
coalgebra; it is not claimed to be a product map. The inclusion and
comparison are coalgebra maps by their formal-source construction,
and the transferred differential is a coderivation by (15)–(16).

For every original source input the complete original variation is

\[
\boxed{
\widehat s^{\rm sources}\mathcal O
=\pi_{\infty,\hbar}^*\widehat s^{\rm hol,sources}
   \mathcal T_{\mathrm{twist},\hbar}\mathcal O
+\widehat s^{\rm sources}h_{\infty,\hbar}^*
   \widehat s^{\rm sources}\mathcal O .}
\tag{25}
\]

The primitive of the remainder at coefficient \(\alpha\) is

\[
\sum_{\beta+\gamma=\alpha}
(h_{\infty,\hbar}^*)_\beta
(\widehat s^{\rm sources})_\gamma\mathcal O.
\tag{26}
\]

Every entry is given by ordinary original graphs and the finite
local recursions (5), (7), (13), (14), (17), and (20)–(24).
A coefficient of \(K\) is a finite convolution of the already known
coefficients of \(F\); a coefficient of \(E\) is the displayed finite
convolution with the already calculated source Ward operator.
Thus (26) is not an instruction to reconstruct the contractible
block from the holomorphic target. It retains precisely the extra
original-source data that Stage 23's counterexample requires.

## 6. Exact original-field computations and controls

### 6.1 Complete free-jet contraction and quantum Gaussian corrections

`all_source_homotopy.py` uses the literal forty-coordinate action and
keeps all momentum components symbolic. It verifies the homotopy on
all 2,441 listed arity-zero, arity-one and arity-two polynomials,
including every pair with two independent Fourier labels. It checks
the complete 1,600 opposite-momentum field/antifield pairs against the
original BV Laplacian and Gaussian contact operator.

The free Gaussian homotopy is computed, not fitted, by

\[
e^{-\hbar\partial_{H}}h^*_{\rm pol}e^{\hbar\partial_{H}},
\qquad
[\hbar^n]=\sum_{a+b=n}
\frac{(-1)^a}{a!b!}
\partial_H^a h^*_{\rm pol}\partial_H^b.
\tag{27}
\]

The free BV self-adjoint contraction gives
\([Q_{\rm lin},\partial_H]=\Delta-\Delta_{\rm ret}\).
Constant Wick contraction operators commute, while the retained
Laplacian anticommutes with the acyclic homotopy. The exponential
conjugation therefore proves (27) at every field arity. The programs
evaluate the original tensor coefficients; the scalar heat kernels
are restored explicitly in (30).

It is checked through \(\hbar^4\) on original source products
\(\psi_-F^r\phi^\ddagger\bar F^s\), with nonzero homotopy
corrections through \(\hbar^3\). Every intermediate original field
and antifield is saved. The unnormalized generator homotopy fails on
\(F\bar F\): its nonzero residual is

\[
\frac13 F\bar F+\frac{i\sqrt2}{3}F\psi_+^\ddagger.
\]

Thus the interpolation in (5) is doing actual work.

### 6.2 Nonzero contact graphs at every loop order

The original contact covariance gives, in its literal normalization,

\[
\partial_H(\psi_-\phi^\ddagger)=\frac{i}{\sqrt2},
\qquad
\partial_H(F\bar F)=-\frac13.
\tag{28}
\]

Take the two original source vertices

\[
J_1\psi_-F^r,
\qquad
J_2\phi^\ddagger(\psi_-^\ddagger)^t\bar F^s.
\]

Both source labels are odd. When \(t>0\), the combined input has
negative Stage 26 charge. One odd contact and \(j\) auxiliary
contacts give the exact ordered operator coefficient

\[
\frac{i}{\sqrt2}\left(-\frac13\right)^j
\frac{r!s!}{j!(r-j)!(s-j)!}.
\tag{29}
\]

The source action has an additional minus sign from moving the odd
source labels to the left. This sign is checked using the actual even
source action, not supplied by a fitted diagram weight. The negative
charge spectator is retained throughout.

For \(r=s=j\), the two vertices and \(j+1\) contact edges give
exactly \(j\) loops. With the original four-dimensional heat kernel,
the complete diagonal-jet generating integral is

\[
\int_{\mathbb R^4}K_\varepsilon(z)^{j+1}e^{p\cdot z}\,d^4z
=\frac{e^{\varepsilon p^2/(j+1)}}
       {(4\pi\varepsilon)^{2j}(j+1)^2}.
\tag{30}
\]

Its finite local coefficient after the specified singular subtraction
is therefore

\[
\boxed{
-\frac{i}{\sqrt2}\left(-\frac13\right)^j
\frac{j!}{(4\pi)^{2j}(j+1)^{2j+2}(2j)!}
(\partial^2)^{2j}.}
\tag{31}
\]

The derivatives act on the second source and its remaining fields;
integration by parts gives the equivalent local density. Formula
(30), with the finite Taylor remainder estimate of A3, proves (31)
for every \(j\), not only the values checked by the program.
For the first three loop orders the coefficients multiplying
\(1,(\partial^2)^2,(\partial^2)^4\) are respectively

\[
-\frac{i}{\sqrt2},\qquad
\frac{i\sqrt2}{3072\pi^2},\qquad
-\frac{i\sqrt2}{40310784\pi^4}.
\]

`all_source_contacts.py` verifies 240 full multiplicity coefficients,
including the uncontracted source fields and negative-charge spectators,
and the finite heat integrals through seven loops. These are explicit
nonzero controls against deleting arbitrary acyclic contact graphs.
They are not being identified with the complete interacting physical
Ward coefficient.

The same script checks (8) on the actual nonclosed sources
\(J_1\psi_-\) and
\(J_2\phi^\ddagger\psi_-^\ddagger\). Their binary BV contact is
nonzero. Omitting it gives a nonzero Ward-exponential residual. The
full source Ward vector field squares to zero.

### 6.3 Source-block coherence and the explicit remainder

`all_source_coherence.py` implements the separate source tensor
extension (7), the original binary contact (10), and the original
quantum BV contraction. Its source differential is

\[
Q_{\rm lin}+(\text{binary source contact})+\hbar\Delta.
\]

The finite arity-loss recursion and quantum recursion are evaluated
on two- and three-source inputs containing gauge fields, auxiliary
fields, ghosts and negative-charge matter antifields. The full
original action, retained action, remainder and remainder primitive
are all saved separately. The checks compare their sum before any
cohomology reduction. The contact correction to the source homotopy
and positive-loop contractible remainder are required to be nonzero.

For the two source blocks
\(F F^\ddagger\psi_-^\ddagger\) and \(\bar\phi\), the original
internal \(F\)–\(F^\ddagger\) contraction gives the nonzero
one-loop remainder with blocks \(-\psi_-^\ddagger\) and
\(\bar\phi\). The retained action is zero. This is an exact
original BV tensor coefficient before its scalar heat factor is
integrated. The saved formal primitive includes its lower-loop
coefficients: the one-loop remainder is not falsely asserted to be
the classical differential of a one-loop primitive by itself.

The program also evaluates the revised construction (20)–(24)
directly, including the finite \((1+E)^{-1}\) series and the
\(\widetilde h^*\widehat s\widetilde h^*\) normalization, on two
original-source examples through one loop. Both the contraction
identity and the square-zero normalization are checked coefficientwise.

| Certificate | Exact grouped checks |
| --- | ---: |
| `all_source_homotopy.py` | 272 |
| `all_source_contacts.py` | 300 |
| `all_source_coherence.py` | 74 |

The first includes all 120 original-generator checks of
\(hQ_{\rm lin}h=h\), homotopy followed by the retained map, and
retained map followed by the homotopy. Every listed check passes.

```bash
python stage27/all_source_homotopy.py
python stage27/all_source_contacts.py
python stage27/all_source_coherence.py
```

## 7. What this does and does not establish

The new construction supplies the unrestricted local classical
operator contraction, its source-block extension, the nonclosed
all-source Ward calculation, and an explicit all-order coefficient
recursion for the retained part and contractible remainder. The graph
locality and naturality inputs are A1/A3, already used in Stages 22–26.
No additional hypothesis of a preserved finite-dimensional source
sector, positive charge, or a local Green-function inverse is used.

The result does **not** say arbitrary source graphs vanish. It does
not determine fixed-prescription physical matching from the
holomorphic target alone. It does not remove relative-BRST hypotheses,
prove extra current Ward identities, assert infrared limits, or allow
an infinite derivative series at a fixed formal coefficient. A
particular interacting numerical coefficient still requires evaluating
the finite set of ordinary graphs specified in (13)–(26).

The exact free Gaussian/contact computations establish real nonzero
coefficients and check the local and source algebra. The interacting
all-order statement rests on the explicit algebraic and renormalized
source argument above, not on extrapolation from those checks.
