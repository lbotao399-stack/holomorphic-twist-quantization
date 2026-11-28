# Independent review of the open forest, the two-loop tensor basis, and the original primitive

The reviewed statements pass at their declared scopes:

- The preserved Stage 26 denominator Taylor operation omits two
  necessary hatted terms.
- The open Majorana self-energy gives the correct complete pole tensor.
- The new exact denominator kernel supplies the missing tensors.
- The leading local field output of the zero-derivative three-field-strength
  source has exactly four Lorentz tensors per unreduced colour tensor.
- One specified original bare contraction has a convergent projective
  coefficient \(1/96\).

The open source forests and the sum of original two-loop contractions
remain necessary for a physical \(Q_2\).

## 1. The actual denominator failure

I inspected the call from the forest driver to its inner denominator,
and reproduced the diagnostic against the real
[preserved engine](../stage26/twoloop/eng2.py). Its SHA-256 is

    ddab97315cf03c3fa00ce168fd5914259232bbee1c5c7c6fc3b94f54d885c55a

For inner momentum \(k\), full outer momentum \(q\), and
\(k^2+m^2\) as the expansion denominator, the degree-two Taylor
polynomial must contain

\[
\begin{aligned}
&\frac1{k^2+m^2}
-\frac{2\bar k\cdot\bar q+2\hat k\cdot\hat q}{(k^2+m^2)^2}
-\frac{\bar q^2+\hat q^2}{(k^2+m^2)^2}\\
&\qquad
+\frac{4(\bar k\cdot\bar q)^2
       +8(\bar k\cdot\bar q)(\hat k\cdot\hat q)
       +4(\hat k\cdot\hat q)^2}{(k^2+m^2)^3}.
\end{aligned}
\]

The existing denominator constructor forms its shift using four
barred coordinates. It returns the barred terms and has no channel
for either the hatted cross term or the hatted square. The later
Clifford/Gaussian pairing stage receives no denominator momentum
nodes that could supply them. The separate numerator branch does
retain the full vector \((1,1)\) for \(k+q\); this was checked
independently. The defect therefore concerns the denominator
Taylor expansion, rather than all hatted bookkeeping.

For the open self-energy, the complete negative-sign Clifford
convention gives

\[
\gamma^M\slashed q\gamma_M=(d-2)\slashed q.
\]

The exact tensor integral identity

\[
\int_k\frac{k_Mk_N}{(k^2+m^2)^3}
=\frac{\delta_{MN}}4\int_k\frac1{(k^2+m^2)^2}
\]

follows either by integration by parts or by the radial gamma
integral. Thus the linear numerator and denominator terms combine
as \(1-2/4=1/2\), for both kinds of open momentum index.
At the pole the Clifford factor is two. The complete barred and
hatted pole multipliers are consequently both one. The old
denominator gives multipliers one and two.

The original Majorana action factor was also checked. Each mixed
external/integrated vertex has its two equal fermion placements;
these cancel its \(1/2\). The connected expansion contributes
\(1/2\), and the fermion reordering times propagator phase is
\((-1)(-i)=i\). The final factor of two converting the quadratic
functional to the amputated kernel yields exactly

\[
\Gamma^{(1)}_{\Lambda^C\Lambda^D}\big|_{1/\epsilon}
=-\frac{ig^2}{16\pi^2\epsilon}
 F_{Cxy}F_{Dxy}C_d
 (\bar{\slashed q}+\hat{\slashed q}).
\]

The counterterm has the opposite sign. The exact replay of all
64 physical momentum/spinor entries passes. The unrestricted
hatted part follows from the open Clifford identity, rather than
from that physical check.

Both original certificate replays passed:

    python stage28/chiral_forest_audit.py --check
    python stage28/chiral_open_selfenergy.py --check

## 2. Review of the reusable repair

[The new kernel](forest_taylor.py) uses the exact multinomial
coefficient. For denominator power \(a\), the coefficient of
\[
(\bar k\cdot\bar q)^r(\hat k\cdot\hat q)^s
(\bar q^2)^t(\hat q^2)^u
\]
is

\[
\frac{(-1)^{r+s+t+u}2^{r+s}
       \Gamma(a+r+s+t+u)}
     {\Gamma(a)\,r!\,s!\,t!\,u!}
\frac1{(k^2+m^2)^{a+r+s+t+u}}.
\]

Its Taylor degree is \(r+s+2t+2u\). This proves the kernel for
every finite requested degree and every positive integral
denominator power.

I independently multiplied the resulting Taylor polynomial by the
full denominator power, checking every coefficient through the
requested degree for powers one through three and degrees zero
through six. I also checked its Gaussian metric tensors by a
separate component-moment recursion in one, two, and three hatted
dimensions. The latter tests use nontrivial loop vectors
\((2,-1)\), \((-3,5)\) and covariance
\(\left(\begin{smallmatrix}3&1\\1&2\end{smallmatrix}\right)\);
their transformed covariances are \(10,-15,47\).
All 48 independent checks passed.

Node ownership and momentum have different roles. Both endpoints
of a denominator metric edge belong to that denominator line.
An endpoint carrying outer momentum still has momentum vector
\((0,1)\), and must remain open through the inner pole operation.
Its line owner does not turn it into an inner momentum.
The consumer must retain the outer pairing flag and update the
inner degree count used to prune convergent Taylor terms.

During review, the closed-metric Gaussian helper was strengthened
to reject nonempty Clifford words explicitly. Its exact negative
control passes. The helper computes closed denominator metric
tensors; open Clifford tensors go to the forest consumer.

This repair is currently a reusable kernel. It has not been wired
into the preserved two-loop graph driver, and the full graph
family has not been rerun with it.

## 3. Complete local Lorentz basis for the leading two-loop source output

The following statement concerns a **local, fully subtracted**
coefficient linear in the original selected supersymmetry ghost,
with antifield-degree-zero output. It cannot be used to fit an
unsubtracted nonlocal amplitude.

Take the original completed source
\(\mathfrak f_{++}^{A}\mathfrak f_{++}^{B}\mathfrak f_{++}^{E}\).
Keep the supersymmetry ghost as a Lorentz spurion until taking
its selected component. The source has left spin weight three.
The original exact transformation

\[
Q_-V_{+\dot a}=-2\bar\lambda_{\dot a}
\]

fixes the supercharge weight to \(-1/2\). The field output
therefore has left weight \(5/2\).

For external fields \(\bar\lambda^C(p)\), \(V^D(q)\), engineering
dimension fixes the momentum degree:

\[
3\cdot2+\frac12-\frac32-1=4.
\]

Four momenta and one vector provide exactly five undotted
fundamental indices. Their maximum left weight is \(5/2\).
Saturation requires all five indices to be \(+\).
Hence every derivative is \(\partial_{+\dot a}\), and the
vector enters through the original \(V_{+\dot a}\). This is a
full-tensor Lorentz identity; no external momentum is restricted.

An undotted external gaugino would instead provide six undotted
fundamental indices, whose weights are integral. It cannot supply
weight \(5/2\). The classical charges
\(R(\mathfrak f)=R(V)=0\),
\(R(Q_-)=-1\), \(R(\lambda)=1\),
\(R(\bar\lambda)=-1\) confirm this chirality assignment.
The exclusion already follows from Lorentz weights, so no
nonanomalous quantum \(R\)-symmetry hypothesis is needed.

For \(r\) derivatives on the gaugino momentum and \(4-r\) on
the vector momentum, the right-spin representations are

\[
\operatorname{Sym}^{r}(\mathbf2)\otimes
\operatorname{Sym}^{4-r}(\mathbf2)\otimes
\mathbf2\otimes\mathbf2 .
\]

The last two factors belong to the original gaugino and vector
dotted indices. Their singlet multiplicities are

| Momentum bidegree | \((0,4)\) | \((1,3)\) | \((2,2)\) | \((3,1)\) | \((4,0)\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Multiplicity | 0 | 1 | 2 | 1 | 0 |

The certificate obtains these multiplicities from exact
characters, subtracting the multiplicity of weight two from
that of weight zero.

With the original \(\epsilon^{\dot+\dot-}=1\), a complete basis is

\[
\begin{aligned}
&(\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b})
 (\epsilon^{\dot c\dot d}p_{+\dot c}\bar\lambda^C_{\dot d}(p))
 (\epsilon^{\dot e\dot f}p_{+\dot e}V^D_{+\dot f}(q)),\\
&(\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b})
 (\epsilon^{\dot c\dot d}p_{+\dot c}\bar\lambda^C_{\dot d}(p))
 (\epsilon^{\dot e\dot f}q_{+\dot e}V^D_{+\dot f}(q)),\\
&(\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b})
 (\epsilon^{\dot c\dot d}q_{+\dot c}\bar\lambda^C_{\dot d}(p))
 (\epsilon^{\dot e\dot f}p_{+\dot e}V^D_{+\dot f}(q)),\\
&(\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b})
 (\epsilon^{\dot c\dot d}q_{+\dot c}\bar\lambda^C_{\dot d}(p))
 (\epsilon^{\dot e\dot f}q_{+\dot e}V^D_{+\dot f}(q)).
\end{aligned}
\]

The four coefficients remain independent for each unreduced
original colour tensor with indices \(A,B,E,C,D\).
No trace or large-colour limit is taken.

The apparent additional tensor with
\((\epsilon p q)^2(\epsilon\bar\lambda V)\) is the second basis
tensor minus the third, by the exact two-dimensional Schouten
identity. All three infinitesimal right-spin generators annihilate
each displayed basis tensor.

The first two tensors contain
\(\epsilon^{\dot c\dot d}p_{+\dot c}\bar\lambda_{\dot d}\),
the original gaugino equation-of-motion polynomial. They are
retained. Gaugino on-shell data annihilate both tensors at every
momentum, so two such samples cannot determine the four original
coefficient tensors.

No transversality condition is imposed on the vector output.
Its off-shell Ward identity can involve the antifield and
equation-of-motion components of the complete source differential.

### Exact recovery without a state restriction

[The executable certificate](derivative_q2_ansatz.py) stores all
sixteen original Majorana/vector entries of each of the four
tensors. Four independent entries recover their coefficients.
The determinant of that exact measurement matrix is

\[
-\bigl(\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b}\bigr)^8.
\]

The stored recovery example uses

\[
p=(1,2,3,4),\qquad q=(5,7,11,13),
\]
\[
p^2=30,\qquad q^2=364,\qquad p\cdot q=104,\qquad
p^2q^2-(p\cdot q)^2=104,
\]
\[
\epsilon^{\dot a\dot b}p_{+\dot a}q_{+\dot b}=6-2i.
\]

Both momenta are unrestricted and non-null. The complete exact
inverse matrix is in
[derivative_q2_ansatz.json](derivative_q2_ansatz.json).
After coefficient recovery all sixteen original tensor entries
are reconstructed and checked. The certificate passes 110 exact
checks and its independent byte replay passes:

    python stage28/derivative_q2_ansatz.py --check

The prospective one-field output with five derivatives also
vanishes by representation theory:
\(\operatorname{Sym}^5(\mathbf2)\otimes\mathbf2\)
has no singlet. This fact does not determine any of the four
two-field coefficients.

## 4. Independent audit of the original two-loop primitive

[The primitive packet](two_loop_primitive.md) gives a labelled
original contraction, rather than a completed source differential.
Its source coefficient agrees with the original linear field
strength, its three Majorana propagator orientations follow the
literal slot ordering, and its action expansion is

\[
\frac1{3!}\left(\frac g2\right)^3 i(-i)^3=-\frac{g^3}{48}.
\]

The first three contracted fermion pairs are adjacent in their
original Grassmann order. Their Wick sign is positive. The \(3!\)
label permutations are not included in this one-contraction weight.

With \(U\) the original quadratic determinant in the primitive
packet, its rank-four hatted moment is

\[
(d-4)(d-2)\,
\frac{\alpha_2+\alpha_3+\alpha_4}{2U}\,
\frac{\alpha_3}{2U}.
\]

Its matrix word vanishes because the product of the two original
linear-source Clifford matrices has zero lower rows. The third
single-hatted-propagator branch vanishes for the same reason.
This is an arbitrary-momentum matrix identity.

For the remaining two branches, the exact anticommutator removes
the loop-vector term through the original source row identity.
The resulting three-random-momentum word has only a product of
means and three possible covariance terms. Every covariance term
vanishes as a complete original matrix. Thus external degrees
zero and two vanish identically, and the degree-four product of
means is the complete Gaussian numerator.

I separately checked all 32 original entries in the two-tensor
reduction against the complete basis in Section 3. In the
original gamma and Fourier conventions:

- The first primitive tensor is \(-i\) times the second basis
  tensor. It retains the gaugino equation-of-motion factor.
- The second primitive tensor is \(-i\) times the fourth basis
  tensor. It is nonzero.

I also reconstructed the quadratic matrix directly from the five
displayed propagator denominators, then derived its two means and
its complete external exponential. They agree exactly with the
primitive packet.

For \(A=\alpha_0+\alpha_1\),
\(B=\alpha_2+\alpha_4\), \(C=\alpha_3\), and the two relative
parameters, the absolute Jacobian is \(AB\).
Using \(C=ABt/(A+B)\), the two remaining \(C\) integrals are,
before choosing a projective section,

\[
\frac{5A^2+6AB+2B^2}{144A(A+B)^3},
\qquad
\frac{2A+B}{144(A+B)^3}.
\]

Setting \(A+B=1\) therefore gives

\[
\frac1{72A}+\frac1{72}+\frac A{144},
\qquad
\frac{1+A}{144}.
\]

The second coefficient is absolutely convergent and integrates
to \(1/96\). The first has a source-boundary logarithm and cannot
be assigned a dimensional minimal-subtraction finite part by
discarding that logarithm.

Combining the convergent coefficient with the literal original
weight gives \(-g^3/4608\), with the two loop factors and the full
colour tensor exactly as recorded in the primitive packet.
All 41 independent symbolic tensor, quadratic-form, Jacobian,
beta-integral and normalization checks passed.

The bidegree distinction must be made at the correct stage.
The second original tensor has raw momentum bidegree \((1,3)\).
The preserved
[class-analysis program](../stage26/twoloop/analyze_fff.py)
explicitly shifts raw degree by \((+1,-1)\), from its gaugino
and field-strength replacements. Thus this original tensor feeds
the class bidegree \((2,2)\). That observation does not complete
its forest subtraction or the other original contractions.

## 5. Ordinary bulk counterterm cographs

[The ordinary bulk forest packet](two_loop_bulk_forests.md)
passes at its precise scope: the leading order-\(g^3\)
\(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda,V\)
ordinary antifield-free bulk minimal-subtraction cographs vanish.
The source, contact, finite restoring, and antifield terms are
outside this statement.

I independently reproduced all eighteen species-census cases
using ordered ring legs, rather than the packet's unrestricted
matching and edge-deletion algorithm. The counts agree exactly.
The three coupling possibilities are exhaustive: a degree-two
two-point counterterm with one ordinary cubic vertex; a degree-three
cubic counterterm; or a degree-two two-point counterterm with a
degree-one source. Two separate ordinary one-loop counterterms
already cost \(g^4\).

The internal-source-fermion cases reduce to the original
\(E_{\mathfrak f}\mathfrak f\to\Lambda\) bubble with scalar weights.
The full gaugino insertion reduces to such a weight by
\(\slashed q^3=-q^2\slashed q\), retaining
\(q^2=\bar q^2+\hat q^2\). The vector insertion does so by
the exact original source transversality. The ordinary
momentum-independent gaugino-vector vertex pole has the full
\(\gamma_M\) tensor. No independent \(\gamma_5\) tensor occurs in
this original vectorlike bulk action; finite restoring terms are
excluded from this argument.

The bubble zero holds with an open external hatted momentum.
In addition to checking the complete four-dimensional source
rows, I used a five-dimensional Clifford realization with all
external spinor entries open, a symbolic external hatted momentum,
and Gaussian mean and covariance left symbolic. All sixteen
entries of the two source rows vanish exactly. The numerator's
odd hatted branch was integrated with its open momentum retained.
No output equation of motion was imposed.

For the nonlinear-curvature source, species matching forces the
evanescent-variation fermion external, and its physical external
hatted derivative is zero. For the nonlinear evanescent variation,
the full mixed vector counterterm gives the stronger pointwise
identity

\[
-\hat q_m\bar q_\nu\,
\frac{\delta\mathfrak f_{\rm lin}(q)}{\delta V_\nu(q)}=0.
\]

This uses the original linear-source transversality while
retaining \(\hat q_m\). A metric mass counterterm has no mixed
hatted/barred entry. Thus the nonlinear case is covered without
extending the scalar-bubble argument beyond its applicability.

The packet's 107-check byte replay passed:

    python stage28/two_loop_bulk_forests.py --check

## 6. Remaining calculation

The complete source result still requires the denominator nodes
to be integrated into the original proper-source forest operation,
the open source and contact counterterms, the finite restoring/source
normalization, the remaining original graph families, and the
separate action-breaking and antifield terms. Section 5 removes
the specified ordinary bulk cographs from the direct-source family.
The four-tensor theorem can organize that exact calculation:
after locality is established, determine four coefficients for
each unreduced colour tensor from unrestricted original entries
and reconstruct the complete output.

Neither the tensor ansatz nor the single convergent primitive
supplies those unevaluated coefficients.
