# Independent review of the differentiated matter-source calculation

## Reviewed statements

I reviewed the original vertices, momentum routing, parameter relabeling,
Majorana signs, and source normalization in
[chiral_derivative.py](chiral_derivative.py),
[chiral_derivative.md](chiral_derivative.md), and the additional
[first-derivative source/partner calculation](chiral_derivative_matching.md).
The arbitrary-word result is an exact triangle and finite gauge-restoring
source kernel at coupling degree two. The additional calculation closes
the ordinary source/partner matching for one derivative on the antiscalar
of the gauge-singlet bilinear, in the stated two-antichiral-gaugino output.
These scopes must remain distinct.

The review included 84 independent exact algebraic comparisons, performed
without calling either certificate: direct two-variable integration of
the first three nontrivial parameter moments; the full holomorphic
null-direction matrix; all 64 entries of the directed barred Fierz
identity; and all 16 entries of the original vector-variation contraction.
Every comparison passed. The complete graph sums remain calculated by
the original exact Wick/Feynman-parameter engines, whose implementation
and retained tensor axes were also inspected.

## 1. Source momenta and the normalized triangle measure

Before shifting the loop momentum, the original antiscalar source leg
carries (k+p+q), and the matter-fermion source leg carries (-k).
Their sum is (p+q). With the denominator order

\[
k^2(k+p)^2(k+p+q)^2
\]

and (k=\ell-x_1p-x_2(p+q)), these become

\[
\ell+x_0p+(x_0+x_1)q,
\qquad
-\ell+(x_1+x_2)p+x_2q.
\]

Thus the two source means used by the program have the required relative
sign. Their sum remains (p+q) pointwise on the simplex. In the reverse
external-gaugino assignment the external momenta and directed generator
ordering are exchanged together.

The implementation obtains a common permutation from both source legs
and both dotted directions simultaneously. It applies that same
permutation to the entire numerator polynomial. It does not relabel
individual terms independently or impose a relation between the
external momenta. The observed parameter permutations are the identity
and (x_0\leftrightarrow x_2).

Direct integration over (0\leq x_0\leq1\),

\(0\leq x_1\leq1-x_0\), with (x_2=1-x_0-x_1), gives

\[
2\int i[x_0p+(x_0+x_1)q]_{+\dot a}
=\frac{i}{3}(p+2q)_{+\dot a},
\]

\[
2\int i[(x_1+x_2)p+x_2q]_{+\dot b}
=\frac{i}{3}(2p+q)_{+\dot b},
\]

and

\[
\begin{aligned}
&2\int i[x_0p+(x_0+x_1)q]_{+\dot a}
           i[(x_1+x_2)p+x_2q]_{+\dot b}\\
&=-\frac16p_{+\dot a}p_{+\dot b}
  -\frac1{12}p_{+\dot a}q_{+\dot b}
  -\frac5{12}q_{+\dot a}p_{+\dot b}
  -\frac16q_{+\dot a}q_{+\dot b}.
\end{aligned}
\]

The factor two normalizes the simplex volume to one. Multiplication
of a pole coefficient linear in (d-4=-2\epsilon) by this measure
therefore reproduces the zero-derivative normalization and every
displayed derivative coefficient.

## 2. Why the all-word statement needs no derivative cutoff

For the original matrices,

\[
\sum_\mu\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0
\]

holds for every pair of dotted indices. A pair of source-generated
barred loop momenta therefore cannot contract with itself. In the
branches with an evanescent coefficient, the remaining original
numerator has barred loop degree zero for the supersymmetry triangle
and at most one for the gauge triangle. The engine checks this degree
before multiplying the derivative generator.

There is an additional issue for purely barred branches: they can have
two barred loop momenta, so the degree-one generator alone would not
prove their absence at arbitrary derivative order. This was resolved
by an identity before integration. In terms of the actual tensor
entries named by the implementation, for every (i,j,k\in\{0,1,2,3\}),

```text
(vector_bar[i,j,k] + axial_bar[i,j,k]
 + vector_bar[k,j,i] - axial_bar[k,j,i])/2
 + Qphi_Yukawa[i,j,k] = 0.
```

This is the coefficient of an arbitrary directed representation-matrix
entry after the two original matter slots are exchanged with their
Grassmann sign. It is an identity of the original barred tensors,
before a propagator, a source derivative, or a momentum is attached.
The author has included it in the final certificate. It covers the
dimension-independent generator terms of every degree.

For the gauge chain

\[
\slashed k\,\widehat{\slashed k}\gamma_5
(\slashed k+\slashed p),
\]

the two-hat part contains no barred loop momentum after combining its
first- and last-slash choices. Using the negative original Clifford
metric, it is

\[
-\widehat k^{,2}\gamma_5\bar{\slashed p}.
\]

This gives an independent explanation of the complete generating-loop
cancellation found in the common parameter density. Higher source
derivative degrees cannot restore a term removed by these identities.

## 3. Finite source restoration and the Majorana ordering

The gauge-breaking coefficient carries

\[
-\frac{i\sqrt2g^2}{32\pi^2}
[(\rho_A+\rho_A^T)\rho_B]^i{}_j
(\partial_{+\dot c}c^A)\bar\lambda^{B\dot c}
\]

times the same source moment. Replacing the ghost derivative by the
original vector with the opposite coefficient gives the stated finite
source. Its gauge variation cancels the full coefficient pointwise,
without an integration-by-parts identification.

The original vector transformation, including its four-component
phase, obeys the full-spinor identity tested independently in this
review. It yields (Q_-V_{+\dot c}=-2\bar\lambda_{\dot c}).
When the output fermions are interchanged, their momenta and directed
matrix words must also be interchanged. The supersymmetry variation of
the finite source cancels the two transpose-dependent words in the
direct triangle. The surviving words are

\[
(t_A t_B)^i{}_j\quad\hbox{and}\quad(t_B t_A)^i{}_j,
\qquad t_A=i\rho_A,
\]

with the two corresponding source moments retained separately. This
agrees with the sign of the odd source in the original Ward insertion.
The local two-fermion density has one half of its amputated coefficient.

## 4. The additional one-derivative source/partner matching

The differentiated singlet has an explicit connection source

\[
-gV^A_{+\dot a}\bar\phi_i(\rho_A)^i{}_j\psi_+^j
\]

and the nonzero classical partner

\[
+2g\bar\lambda^A_{\dot a}\bar\phi_i
(\rho_A)^i{}_j\psi_+^j.
\]

Their shared matter bubble has the exact first parameter moment
equal to one half of the scalar bubble at every epsilon order.
Consequently their full off-shell radial factors, and not just their
poles, agree under the external vector variation. The second gaugino
assignment has the required relative fermion-interchange sign.

The ordinary fermion-gauge triangle, scalar-gauge triangle, and explicit
connection bubble give the complete two-field source pole at this
coupling degree. The result is the stated field-strength–gaugino tensor
with coefficient (-\sqrt2g^2/(16\pi^2\epsilon)) multiplying
\(\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)\).
Its variation equals the independent partner pole. The nonzero
transpose-dependent finite residue of the ordinary fermion triangle
must be kept; it cancels precisely the transpose part of the finite
gauge-restoring source. Neither statement sets the ordinary nonlocal
finite amplitudes to zero.

The possible source containing a gaugino antifield, a gaugino, and the
rigid ghost is dimensionally allowed and cannot be dismissed by
dimension counting. Its original antifield action vertex either has
one propagating leg and is a bridge, or has two vector legs. The latter
cannot close the antiscalar–matter-fermion source cycle with the single
allowed Yukawa vertex at degree (g^2). Matter-antifield variations
retain a matter field in the proposed two-gaugino output. The listed
field-species exclusions are therefore sufficient for this channel.

The treatment of hatted source poles also has the necessary order of
operations. An external hatted vector retains its open rank-one word
until its vector variation supplies the second original rank-one
bilinear. Both are zero individually at their constant endpoints.
A barred-vector/hatted-derivative source pole retains one such terminal
word and also vanishes. These statements do not require a momentum
restriction or removal of an open evanescent tensor.

With minimal poles, the calculated finite gauge-restoring source, and
zero independent finite source and partner changes, the reviewed local
coefficient is therefore

\[
\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr)
\]

for the one-antiscalar-derivative source displayed in the matching
note. The total-derivative source gives twice this coefficient.
A finite field-strength–gaugino source would change the representative;
the normalization condition is material.

## 5. Boundary of the review

I found no unresolved error in the arbitrary-word triangle kernel or
in the stated one-derivative, coupling-degree-two singlet source
coefficient after the additional matching calculation. The all-word
kernel alone does not include the connection-position terms and
partner matching of a general covariant derivative word. It does not
evaluate other field outputs or arbitrary coupling degree. The
repository's joint Noether-current normalization, the complete physical
charge (Q_1), and higher-loop charges are separate calculations.
