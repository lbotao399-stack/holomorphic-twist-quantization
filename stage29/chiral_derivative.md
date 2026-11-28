# Arbitrary derivative words in the general-matter BMHV triangles

**Subsequent result.** The [completed arbitrary-word source/partner proof](chiral_derivative_higher_density.md) now supplies the ordinary matching and finite-source normalization required to identify this triangle kernel for the stated two-gaugino coefficient. This file retains its original triangle-only scope.

## Calculated result and its boundary

The original supersymmetry-breaking and ordinary-gauge-breaking triangles
now have a common exact generating density for every finite ordered word
in \(D_{+\dot a}\). The calculation keeps both original matter indices,
all directed generator words, and all original external spinor entries.
All external four-momenta are unrestricted. The ordinary-gauge-restoring
source is calculated with the same derivative polynomial, and its
supersymmetry variation cancels the transpose-dependent Majorana word.

This is an evaluated part of the derivative-source Ward identity. The
complete arbitrary-word renormalized \(Q_1\) is not inferred from it. The
noncommuting derivative produces a classical partner containing a gaugino,
and its ordinary one-loop insertion can contribute to the same output.
[chiral_derivative_matching.md](chiral_derivative_matching.md) completes
that matching for one derivative on the gauge-singlet bilinear, including
its nonzero source pole and finite hatted residue. Section 6 specifies
the general-word calculation. In
particular, the zero-derivative partner exclusion from Stage 28 is not
applied to differentiated sources.

## 1. Original source and momentum routing

Use the Stage 28 matter convention \(t_A=i\rho_A\), its original
Majorana continuation, and its completed source. Consider the ordered
bilinear

\[
\bigl(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_j\bigr)
\bigl(D_{+\dot b_1}\cdots D_{+\dot b_s}
       (\psi_+^i+i\sqrt2\,\bar F^{\ddagger i})\bigr).
\tag{1}
\]

The fermion endpoint \(i\) and antiscalar endpoint \(j\) stay open until a covariant source
coefficient is attached. The gauge-invariant differentiated bilinear
contracts \(j=i\). No trace identity is used to calculate the open
matrix words.

Let \(p\) be the momentum of the field attached to the breaking vertex
and \(q\) the momentum of the external gaugino attached to the ordinary
antichiral Yukawa vertex. The original internal denominators are

\[
k^2(k+p)^2(k+p+q)^2.
\tag{2}
\]

Assign \(x_0,x_1,x_2\) to these denominators, with
\(x_0+x_1+x_2=1\). After the shift
\(k=\ell-x_1p-x_2(p+q)\), the source antiscalar and source matter
fermion carry, respectively,

\[
\ell+x_0p+(x_0+x_1)q,
\qquad
-\ell+(x_1+x_2)p+x_2q.
\tag{3}
\]

The reversed original ring orientation has a different parameter labeling.
The program derives the unique permutation of its three original
parameters that gives (3); it does not identify unequal integrands by
an external-momentum specialization.

Each derivative word therefore supplies the finite polynomial

\[
\begin{aligned}
2\int_{\substack{x_i\geq0\\x_0+x_1+x_2=1}}dx_1dx_2\;
&\prod_{u=1}^{r}
 i\bigl[x_0p+(x_0+x_1)q\bigr]_{+\dot a_u}
\\[-2pt]
&\times\prod_{v=1}^{s}
 i\bigl[(x_1+x_2)p+x_2q\bigr]_{+\dot b_v}.
\end{aligned}
\tag{4}
\]

Every coefficient of (4) is evaluated by the exact moment

\[
\int_{\substack{x_i\geq0\\x_0+x_1+x_2=1}}
x_0^{u}x_1^{v}x_2^{w}\,dx_1dx_2
=\frac{u!v!w!}{(u+v+w+2)!}.
\tag{5}
\]

Thus (4) has no derivative cutoff and contains no unevaluated period.
The separate words retain their displayed order. The diagrams in this
packet have no connection at the source, so their coefficient is
insensitive to permutations within either word. That statement does
not replace the covariant source or its classical partner by commuting
ordinary derivatives.

## 2. Complete original tensor density

All coefficients in this section have the common factor
\(\sqrt2g^2/(16\pi^2)\). The supersymmetry triangle includes the odd
source's original minus sign. At derivative order zero its full
amputated tensor is

\[
i\bigl[(\rho_A^T\rho_B)^i{}_j
       +(\rho_B^T\rho_A)^i{}_j\bigr]
\epsilon^{\dot c\dot d}.
\tag{6}
\]

For every derivative word, multiply the first ordered matrix word in
(6) by (4), and the second by (4) with \(p,q\) exchanged. All entries
with an undotted external gaugino remain zero. Neither external
gaugino is replaced by a chosen polarization.

For the ordinary ghost \(c^A(p)\) and antichiral gaugino
\(\bar\lambda^B(q)\), the zero-derivative finite local density is

\[
-\frac{i}{2}
\bigl[(\rho_A+\rho_A^T)\rho_B\bigr]^i{}_j
(\partial_{+\dot c}c^A)\bar\lambda^{B\dot c}.
\tag{7}
\]

Its differentiated-source version is precisely (7) multiplied by
(4), with \(p\) and \(q\) acting on its original ghost and gaugino
factors. There is no additional independent momentum tensor.

This assertion is proved at the level of the complete generating
density. After the original parameter permutations, the only nonzero
coefficient of \(d-4\) in the supersymmetry pole density is

\[
-i\bigl[(\rho_A^T\rho_B)^i{}_j
       +(\rho_B^T\rho_A)^i{}_j\bigr]
\epsilon^{\dot c\dot d},
\tag{8}
\]

with the two source routings kept separately. The gauge density is
the corresponding constant-in-parameter spinor tensor in (7).
All loop-generating derivative terms cancel, all other directed
matrix words vanish, and the dimension-independent pole tensor is
zero. These are complete polynomial identities in the eight external
momentum components and the two independent Feynman parameters.

The finite coefficient is \(-2\) times the coefficient of \(d-4\),
since \(d-4=-2\epsilon\). The normalized simplex has volume
\(1/2\), giving the factor two in (4).

The dimension-independent supersymmetry insertion has a stronger check:
the original barred vector and axial terms, with the complete matter-slot
antisymmetrization, cancel the original Yukawa variation before any
propagator or source derivative is attached. The certificate evaluates
all 64 entries of this original Fierz tensor. Consequently no omitted
degree-two or higher derivative loop factor can revive a
dimension-independent pole.

## 3. Why the generating-density calculation proves every finite word

The original surviving supersymmetry branches have two hatted slash
factors and no barred loop momentum in their remaining numerator.
The surviving gauge branches have two hatted factors and at most one
barred loop momentum. Derivatives all have the same undotted index,
so their loop directions obey the exact identity

\[
\sum_\mu\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0.
\tag{9}
\]

Two derivative loop factors therefore cannot contract with one another.
The supersymmetry graph needs no derivative loop factor, and the gauge
graph needs at most one. The code retains that one factor before
combining all original terms. Its full coefficient cancels. Every
higher degree would require a forbidden pairing in (9), which proves
the absence of all higher loop-generating terms.

The gauge cancellation also has a direct Clifford explanation.
The relevant original chain is

\[
\slashed k\,\widehat{\slashed k}\gamma_5
(\slashed k+\slashed p).
\tag{10}
\]

Among its terms with two hatted slash factors, the barred loop
momentum cancels between the first and third factors using
\(\{\bar\gamma^\mu,\gamma_5\}=0\). The remaining term is
proportional to the original ghost momentum \(\bar{\slashed p}\).
The full numerator and denominator calculation verifies this
cancellation before integrating the parameter density, including the
rank-four terms with the original denominator polynomial.

## 4. Finite gauge-restoring source and Majorana cancellation

The finite source that cancels (7) is

\[
\frac{i\sqrt2g^2}{32\pi^2}
\bigl[(\rho_A+\rho_A^T)\rho_B\bigr]^i{}_j
V^A_{+\dot c}\bar\lambda^{B\dot c},
\tag{11}
\]

multiplied by exactly the polynomial (4), now acting on its original
vector and gaugino. In momentum space replacing
\(V^A_{+\dot c}(p)\) by \(ip_{+\dot c}c^A(p)\) cancels the
full original gauge-breaking coefficient. This is a pointwise
identity for arbitrary source functions; it uses no integration by
parts. Consequently its attached ordinary-ghost bridge also cancels
before the original ghost propagator is inserted.

Applying the original transformation
\(Q_-V^A_{+\dot c}=-2\bar\lambda^A_{\dot c}\) to (11) gives
the same derivative polynomial multiplying the negative of both
ordered matrix words. The combination of the direct supersymmetry
triangle and the supersymmetry variation of (11) is therefore

\[
\begin{aligned}
\frac{i\sqrt2g^2}{16\pi^2}\epsilon^{\dot c\dot d}
\Bigg\{&(t_A t_B)^i{}_j\,
2\int_{\substack{x_i\geq0\\\sum_i x_i=1}}dx_1dx_2\,
\prod_{u=1}^{r}i[x_0p+(x_0+x_1)q]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)p+x_2q]_{+\dot b_v}
\\
&+(t_B t_A)^i{}_j\,
2\int_{\substack{x_i\geq0\\\sum_i x_i=1}}dx_1dx_2\,
\prod_{u=1}^{r}i[x_0q+(x_0+x_1)p]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)q+x_2p]_{+\dot b_v}
\Bigg\}.
\end{aligned}
\tag{12}
\]

Equation (12) is an amputated two-fermion coefficient; the local density
has the usual factor \(1/2\). The matrix ordering and momentum
exchange remain correlated. A trace or a symmetric colour factor
must not be introduced before that correlation is accounted for.

## 5. Explicit derivative coefficients

The polynomial (4) equals one when \(r=s=0\). With a single
derivative it is, respectively,

\[
\frac{i}{3}(p+2q)_{+\dot a},
\qquad
\frac{i}{3}(2p+q)_{+\dot b}.
\tag{13}
\]

With one derivative on each source factor, it is

\[
-\frac16p_{+\dot a}p_{+\dot b}
-\frac1{12}p_{+\dot a}q_{+\dot b}
-\frac5{12}q_{+\dot a}p_{+\dot b}
-\frac16q_{+\dot a}q_{+\dot b}.
\tag{14}
\]

The coefficient \(5/12\) follows from all four products in
\((x_0+x_1)(x_1+x_2)\); omitting the middle parameter square
would change it. Formula (14) retains the two dotted indices.

## 6. The derivative-source partner in the full Ward identity

The full classical partner contains the variation of every connection.
The identity is

\[
[Q_-,D_{+\dot a}]\mathcal X
=g(Q_-V^A_{+\dot a})\rho_A\mathcal X
=-2g\bar\lambda^A_{\dot a}\rho_A\mathcal X
\tag{15}
\]

with the conjugate representation action on an antiscalar. Applying
(15) at each position in (1) produces the original
\(g\bar\phi\psi\bar\lambda\) partner terms. Their one-loop
ordinary contraction with an original antichiral Yukawa at order
\(g\) has the same two-gaugino output and total coupling degree
\(g^2\). Those graphs are not excluded by the scalar count that
excluded the superpotential partner of the undifferentiated source.

For a single connection at the source, the ordinary
\(V\bar\phi\psi\) source bubble and its
\((Q_-V)\bar\phi\psi\) partner have the same original matter
loop. The zero-additional-derivative bubble pole is the complete
Stage 28 open spinor tensor

\[
\frac{i\sqrt2g}{32\pi^2\epsilon}
(\rho_B)^i{}_j
(\gamma^\mu)_{+,\bar\lambda_{\dot c}}q_\mu.
\tag{16}
\]

Its single hatted-slash alternative is zero between the original
constant hatted endpoints. Substituting \(Q_-V\) into that
particular external connection commutes with its pole extraction.
For one derivative on the gauge-singlet bilinear, the separate
[source/partner calculation](chiral_derivative_matching.md) evaluates
all ordinary field-output source poles, the full partner bubble,
and its nonzero finite hatted source residue. For longer words,
the connection-position derivative factors and the remaining
source/partner counterterms still have to be combined in the full
Ward identity. No blanket zero for these terms or for the complete
\(-R^{(1)}Q_0\mathcal O\) insertion is asserted.

The original cubic \(W,\bar W\) vertices cannot enter these
particular order-\(g^2\) triangles with no extra matter external
field. Their classical scalar partner remains part of the full
source Ward identity. This is not a claim that the complete
differentiated-source map is independent of superpotential couplings.

## 7. Reproduction

Run from the repository root:

```bash
python stage29/chiral_derivative.py --check
```

The certificate checks the full common-parameter tensor density,
including its exact zeros and all eight directed colour words;
independent moment integration for words using both dotted indices;
the absence of ordinary poles in those triangle contributions;
and the original full-spinor vector transformation used in the
finite restoring term. There are 4,578 exact comparisons. Their
scope is the explicitly calculated triangles and restoring term,
not an uncomputed complete source-counterterm sum.
