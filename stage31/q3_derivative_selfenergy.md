# Every ordinary derivative word in the original three-loop self-energy source family

This extends the original [two-gauge](../stage30/q3_source_selfenergy.md),
[two-matter](../stage30/q3_matter_source_selfenergy.md) and
[mixed](../stage30/q3_mixed_source_selfenergy.md) source calculations to
every finite ordered ordinary derivative word. All twelve species/placement
assignments, both Majorana output indices, the original colour order and
the full barred and hatted external momentum remain. The result is an exact
meromorphic Gamma-function expression, together with every pole and finite
coefficient through total derivative order two.

The source is

\[
\left(\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
       \bar\lambda^A_{\dot a}\right)
\left(\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
       \bar\lambda^B_{\dot b}\right).
\]

Its total momentum is zero. Its outputs are
\(\Lambda^C_c(p),\Lambda^D_d(-p)\), with \(p^2>0\).
The gauge coupling degree is six, the matter masses and superpotential
couplings are zero, and the loop order is three. These are the ordinary
derivative terms in the expansion of the requested covariant derivative
sources. Terms in which a covariant derivative itself supplies a vector
vertex are separate graph families and are not assigned a value here.

The calculation supplies the ordinary-source data for this complete
specified graph family. It does not supply all three-loop source graphs,
the finite restoring insertions, the classical-source partners, the
action-breaking graphs, the complete regular-basis overall source
subtraction or the physical-current matching. It therefore is not a
formula for the complete physical \(Q_3\).

## 1. Original derivative numerator and complete spinor factors

Use the inherited action convention \(\exp(S/\hbar)\), propagator
\(-i\slashed k C_d^{-1}/k^2\), and Fourier convention \(e^{ikx}\).
Route the first source factor with momentum \(k\), and the second with
\(-k\). The derivative insertion multiplies the original numerator by

\[
i^{r+s}(-1)^s
\prod_{u=1}^{r} k_{+\dot a_u}
\prod_{v=1}^{s} k_{+\dot b_v}.
\tag{1}
\]

Here \(k_{+\dot a}=\sigma^R_{+\dot a}\bar k_R\), with the original
barred sigma matrices. Let \(h=r+s\) only for counting the ordered
derivative positions in the formulas below. Every position retains its
original dotted index. The exact identity

\[
\sigma^R_{+\dot a}\sigma_{R+\dot b}=0
\tag{2}
\]

eliminates Gaussian contractions between two derivative momenta. It does
not eliminate their contractions with the two original numerator indices
\(N,P\). Those surviving contractions produce three tensor structures
absent from the undifferentiated answer.

The outer source factor remains

\[
\sum_M
 [e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
 [e_{\bar\lambda_{\dot b}}^T\gamma_P\gamma_M]_d .
\tag{3}
\]

Both columns \(c,d\) are complete original Majorana indices. No
terminal hatted spinor rows are contracted. The source rows in (3) are
the same original operator embeddings used in Stage 30. The sixteen
literal outer Majorana Wick contractions retain their direct coefficient
\(+1\) and exchanged coefficient \(-1\). For the exchanged term,
exchange \((C,c,p)\) and \((D,d,-p)\) everywhere; in particular the
new odd-derivative kernels change sign when \(p\) changes sign.

## 2. Every derivative-dependent proper source counterterm is retained

Adding derivatives changes the superficial degrees of proper subgraphs.
It is not valid to reuse the old assertion that the two bulk self-energies
are the only divergent proper subgraphs. Already two derivatives produce
new source-containing divergent candidates.

The original three-loop graph is a cycle from the source to the two
external gaugino vertices, with two parallel fermion/boson bubbles inserted
along its two fermion paths. Any one-particle-irreducible subgraph that
contains the source must retain every path edge and at least one edge of
each parallel bubble. It therefore contains every vertex of the full
graph. Contracting such a proper source subgraph identifies all these
vertices; every omitted edge is a massless tadpole at one local source
counterterm.

The source counterterm, including derivatives and its recursively prepared
inner counterterms, is a polynomial in its external momenta. Its cograph
is therefore a finite sum of products of polynomial-weighted massless
tadpole integrals. Each is zero in dimensional regularization. The same
argument applies to every forest containing one or more of these source
subgraphs: after the maximal source subgraph is contracted, at least one
such omitted edge remains. Consequently these forests have zero
cographs, even when the source-subgraph pole itself is nonzero.

The [independent forest calculation](q3_derivative_forest_review.md)
classifies these subgraphs at arbitrary loop order and gives a nonzero
two-derivative source pole as a control. The present executable separately
examines all \(12(2^9-1)=6132\) nonempty edge subsets of the twelve
original species/placement graphs. It verifies that every proper
source-containing cycle spans all vertices and records every omitted
tadpole edge. No auxiliary infrared mass is introduced.

Thus precisely four forests per placement can contribute to this family:
neither original self-energy contracted, either one contracted, and both
contracted. There are forty-eight contributing forest slots. The other
source-counterterm forests are retained by the preceding zero-cograph
proof, not discarded by an incorrect power count.

## 3. Full original sewn numerator for every species assignment

The gauge self-energy contains
\((1-\epsilon)C_d\slashed k\); the matter self-energy contains
\(C_d\bar{\slashed k}\). Their original action and Majorana factors
are those independently derived in Stage 30. The original Clifford
identities

\[
\slashed k^2=-k^2,\qquad
\slashed k\bar{\slashed k}\slashed k
=k^2\bar{\slashed k}-2\bar k^2\slashed k
\tag{4}
\]

give the following polynomials multiplying
\(k_Nk_P/(k^2)^2(k-p)^2\). The symbol \(m\) in the next section is
the exponent of \(\bar k^2/k^2\) in these explicit polynomials.

| Matter insertions on the two source paths | Index block | Polynomial |
|---|---|---|
| none | every block | \(1\) |
| one on the first | \(N\) barred | \(2\bar k^2/k^2-1\) |
| one on the first | \(N\) hatted | \(2\bar k^2/k^2\) |
| one on the second | \(P\) barred | \(2\bar k^2/k^2-1\) |
| one on the second | \(P\) hatted | \(2\bar k^2/k^2\) |
| two on the first | \(N\) barred | \(4(\bar k^2)^2/(k^2)^2-3\bar k^2/k^2\) |
| two on the first | \(N\) hatted | \(4(\bar k^2)^2/(k^2)^2-\bar k^2/k^2\) |
| two on the second | \(P\) barred | \(4(\bar k^2)^2/(k^2)^2-3\bar k^2/k^2\) |
| two on the second | \(P\) hatted | \(4(\bar k^2)^2/(k^2)^2-\bar k^2/k^2\) |
| one on each | \(N,P\) barred | \(4(\bar k^2)^2/(k^2)^2-4\bar k^2/k^2+1\) |
| one on each | one barred, one hatted | \(4(\bar k^2)^2/(k^2)^2-2\bar k^2/k^2\) |
| one on each | \(N,P\) hatted | \(4(\bar k^2)^2/(k^2)^2\) |

The two gauge insertions have three placements, the two matter insertions
have three, and the mixed insertions have six ordered placements. A gauge
insertion before or after a matter insertion gives the same kinematic
polynomial but keeps its own original colour order. The polynomials above
hold in every forest: the strict matter counterterm also contains barred
slash, and the strict gauge counterterm contains full slash.

## 4. Exact Gaussian calculation for every ordered word

After \(b\in\{0,1,2\}\) uncontracted bubbles have been integrated,
the outer integral corresponding to a monomial of exponent \(m\) is

\[
\left(\frac{e^{\gamma_{\mathrm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{(\bar k^2)^m k_Nk_P
       \prod_{u=1}^{h}k_{+\dot a_u}}
     {(k^2)^{2+m+b\epsilon}(k-p)^2}.
\tag{5}
\]

The combined list \(\dot a_1,\ldots,\dot a_h\) in (5) lists the
first source word followed by the second; it does not identify different
dotted indices. Feynman parametrization followed by
\(k=\ell+(1-x)p\) evaluates (5). A convenient derivation first
introduces a scalar generating parameter for \(\bar k^2\). For Gaussian
variance \(a\) and barred squared mean \(B\), its exact normalized
generating function is

\[
(1-2at)^{-2}\exp\!\left(\frac{Bt}{1-2at}\right).
\tag{6}
\]

Every barred mean or covariance supplies one additional
\((1-2at)^{-1}\). Differentiating (6) \(m\) times and extracting the
term with \(B^j\) gives exactly

\[
\frac{m!}{j!}\binom{m+v+1}{m-j}(2a)^{m-j}B^j,
\qquad 0\leq j\leq m,
\tag{7}
\]

where \(v\) counts those additional barred factors. The complete values
of \(v\) and the number \(t\) of Gaussian covariances are in the
following table. In this table the parameter \(t\) is the integer
covariance count, not the generating parameter in (6).

| Exact external tensor | Allowed \(N,P\) block | \(t\) | \(v\) |
|---|---|---:|---:|
| \(\bar g_{NP}\prod_u p_{+\dot a_u}\) | barred, barred | 1 | \(h+1\) |
| \(\hat g_{NP}\prod_u p_{+\dot a_u}\) | hatted, hatted | 1 | \(h\) |
| \(p_Np_P\prod_u p_{+\dot a_u}/p^2\) | barred, barred | 0 | \(h+2\) |
| \(p_Np_P\prod_u p_{+\dot a_u}/p^2\) | barred, hatted or hatted, barred | 0 | \(h+1\) |
| \(p_Np_P\prod_u p_{+\dot a_u}/p^2\) | hatted, hatted | 0 | \(h\) |
| \(\sum_j\sigma_{N+\dot a_j}p_P\prod_{u\ne j}p_{+\dot a_u}\) | barred, barred | 1 | \(h+1\) |
| \(\sum_j\sigma_{N+\dot a_j}p_P\prod_{u\ne j}p_{+\dot a_u}\) | barred, hatted | 1 | \(h\) |
| \(\sum_j\sigma_{P+\dot a_j}p_N\prod_{u\ne j}p_{+\dot a_u}\) | barred, barred | 1 | \(h+1\) |
| \(\sum_j\sigma_{P+\dot a_j}p_N\prod_{u\ne j}p_{+\dot a_u}\) | hatted, barred | 1 | \(h\) |
| \(p^2\sum_{j\ne l}\sigma_{N+\dot a_j}\sigma_{P+\dot a_l}\prod_{u\ne j,l}p_{+\dot a_u}\) | barred, barred | 2 | \(h\) |

Each momentum in a tensor row carries the barred/hatted type specified
by that row. The single sums are absent at \(h=0\); the last row is
absent at \(h=0,1\). The sum \(j\ne l\) is over ordered pairs and
already contains both assignments. There is no additional factor of
two or one-half.

For each row, its complete coefficient in (5) is

\[
\boxed{
\begin{aligned}
&\frac{e^{\gamma_{\mathrm E}\epsilon}(\mu^2)^\epsilon}
       {16\pi^2(p^2)^{(b+1)\epsilon}}
\sum_{j=0}^{m}
\frac{m!}{2^t j!}\binom{m+v+1}{m-j}
\left(\frac{\bar p^2}{p^2}\right)^j
\\[-2pt]
&\quad\times
\frac{
 \Gamma(1+j-t+(b+1)\epsilon)
 \Gamma(m-j+t+1-\epsilon)
 \Gamma(h+2+j-t-(b+1)\epsilon)}
 {\Gamma(m+2+b\epsilon)
  \Gamma(m+h+3-(b+2)\epsilon)}.
\end{aligned}}
\tag{8}
\]

All momentum dependence not in (8) is displayed in its tensor row. In
particular the last row includes \(p^2\), and the momentum row includes
\(1/p^2\). Formula (8) is a meromorphic dimensional integral; its
Gamma functions at nonpositive integer arguments are continued before
Laurent expansion. It is not a Taylor integral with an auxiliary mass.
The finite products, sums and Gamma functions in (8) evaluate every
finite derivative word without an unevaluated momentum or parameter
integral.

## 5. Every proper forest and original colour ordering

For each of the four forests multiply the coefficient in (8) by

\[
\left[
e^{\gamma_{\mathrm E}\epsilon}(\mu^2)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\right]^b
\tag{9}
\]

and by the appropriate entry in the following table. The factor
\((p^2)^{-b\epsilon}\) is already present in (8), so (8)–(9) together
contain \((\mu^2/p^2)^{(b+1)\epsilon}\).
Each one-loop bubble also supplies \(1/(16\pi^2)\); every contracted
bubble carries the same loop normalization. The final common loop and
coupling factor is \(g^6/(16\pi^2)^3\).

| Ordered bubble species | both contracted, \(b=0\) | first contracted, \(b=1\) | second contracted, \(b=1\) | neither contracted, \(b=2\) |
|---|---:|---:|---:|---:|
| gauge, gauge | \(1/\epsilon^2\) | \(-(1-\epsilon)/\epsilon\) | \(-(1-\epsilon)/\epsilon\) | \((1-\epsilon)^2\) |
| gauge, matter | \(1/\epsilon^2\) | \(-1/\epsilon\) | \(-(1-\epsilon)/\epsilon\) | \(1-\epsilon\) |
| matter, gauge | \(1/\epsilon^2\) | \(-(1-\epsilon)/\epsilon\) | \(-1/\epsilon\) | \(1-\epsilon\) |
| matter, matter | \(1/\epsilon^2\) | \(-1/\epsilon\) | \(-1/\epsilon\) | \(1\) |

Apply the polynomial coefficients of Section 3 to the \(m=0,1,2\)
coefficients in (8), add these four actual forests, multiply by the
original spinor tensor (3) and derivative factor (1), and retain the
original ordered colour factor of the placement. This gives the complete
specified family at every \(r,s\).

The three gauge colour factors are exactly the three expanded sums in
[Stage 30, equation (6)](../stage30/q3_source_selfenergy.md), the three
matter factors are the corresponding ordered products of two
\(\sum_{i,j}(\rho_A)^i{}_j(\rho_B)^j{}_i\) factors, and all six
mixed colour sums are displayed separately in
[the original mixed calculation](../stage30/q3_mixed_source_selfenergy.md).
No Casimir, representation reality condition or interchange of two
matrix factors has been used. Derivatives multiply momentum numerators
and leave these literal colour contractions and Majorana permutations
unchanged.

## 6. Pole and finite results, and checks

For one derivative in the pure-gauge family, the metric and each of the
two single-contraction tensor coefficients are exactly

\[
\begin{aligned}
&\frac{1}{36\epsilon^3}+\frac{5}{216\epsilon^2}
 -\frac{17}{1296\epsilon}\\
&\quad-\frac{1}{36}\log^3\frac{p^2}{\mu^2}
 +\frac{5}{72}\log^2\frac{p^2}{\mu^2}
 -\frac{37}{216}\log\frac{p^2}{\mu^2}
 +\frac{\zeta(3)}{18}-\frac{49}{7776}
\end{aligned}
\tag{10}
\]

through the finite term. Its momentum-product coefficient has zero poles
and finite value

\[
\frac13\log^2\frac{p^2}{\mu^2}
-\frac29\log\frac{p^2}{\mu^2}+\frac{11}{27}.
\tag{11}
\]

For two derivatives, the new pure-gauge double-contraction tensor has
the full pole

\[
-\frac1{144\epsilon^3}-\frac7{1728\epsilon^2}
+\frac{107}{20736\epsilon}.
\tag{12}
\]

There is also an explicit finite contribution when the hatted metric in
(3) is expanded in the regular open Clifford basis. Its scalar identity
term carries the exact factor \(-2\epsilon\). Multiplication by the
hatted-metric coefficient, followed by strict overall pole subtraction
in that basis, produces the following finite scalar coefficients:

| Original self-energy placement | no derivative | one derivative | two derivatives |
|---|---:|---:|---:|
| two gauge insertions, each of the three placements | \(1/8\) | \(17/648\) | \(29/5184\) |
| one gauge and one matter insertion, each of the six ordered placements | \(25/81\) | \(179/1728\) | \(3911/81000\) |
| two matter insertions on the same path, either path | \(367/1296\) | \(47611/432000\) | \(28247/486000\) |
| one matter insertion on each path | \(185/432\) | \(4421/27000\) | \(4151/48600\) |

Each entry multiplies its own original colour factor, (1),
\(\prod_u p_{+\dot a_u}\), the scalar source rows
\([e_{\bar\lambda_{\dot a}}^T]_c
[e_{\bar\lambda_{\dot b}}^T]_d\), and
\(g^6/(16\pi^2)^3\). These are exactly minus twice the corresponding
simple-pole coefficients. Every nonscalar Clifford tensor and every
finite momentum term remains. The table isolates the contribution from
the metric dimension; it does not replace the full finite amplitude or
establish physical-current matching.

The machine-readable [complete certificate](q3_derivative_selfenergy.json)
contains every individual forest and all Laurent coefficients through
the finite term for total derivative orders zero, one and two, with all
twelve placements and every allowed tensor block. The
[explicit coefficient tables](q3_derivative_coefficients.md) display all
these pole and finite coefficients. The exact formula (8), rather than
extrapolation from these tables, establishes arbitrary derivative order.

The independent coordinate Gaussian check integrates all unsummed
\(N,P\) entries with one and three hatted directions. These checks
validate the tensor polynomial; the hatted dimension in the actual
integral remains \(-2\epsilon\). A separate Gamma-recurrence check
contracts the first-derivative rank-three integral in \(N,P\) and
recovers the vector bubble. The zero-word evaluation reproduces the
seven previously calculated gauge/matter metric pole blocks and the
two full pure-gauge finite coefficients.

All prepared poles are local. Momentum-row poles vanish. Metric and
single-contraction poles are independent of \(\log(p^2/\mu^2)\) and
\(\bar p^2/p^2\). Double-contraction poles may contain one power of
\(\bar p^2/p^2\): its tensor contains \(p^2\), so this is exactly a
local \(\bar p^2\) term. Treating this polynomial term as a nonlocal
pole would be an error. All finite logarithms and all finite hatted
momentum terms remain in the certificate.

```bash
python stage31/q3_derivative_selfenergy.py --check
python stage31/q3_derivative_forest_review.py --check
```

The two new derivative-contraction classes give nonzero pure-gauge poles.
Consequently multiplication of the old zero-derivative answer by external
momenta fails already for one derivative and misses an additional
double-contraction tensor at two derivatives. The unequal single-forest
weights in mixed gauge/matter assignments provide a second negative
control. Neither an ordinary-source coefficient nor its finite
logarithms is identified with a local physical charge by these checks.
