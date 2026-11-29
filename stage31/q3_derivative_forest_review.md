# Derivative source subgraphs: nonzero poles and vanishing cographs

This independently audits the ultraviolet forests needed by the
[three-loop derivative calculation](q3_derivative_selfenergy.md).
The graph family is the original massless two-gaugino source triangle
with serial original one-loop self-energies on its two fermion lines.
Every original external spinor stays open. The derivatives in this
packet are the ordinary-derivative term of the original ordered
covariant source; additional source-connection graphs are separate.

The result has two parts:

1. Starting with two source derivatives, the original graph has
   additional divergent source subgraphs. Their local poles need not
   vanish. The undifferentiated subgraph census cannot be reused as a
   statement that these subgraphs are absent.
2. Every such source counterterm leaves only polynomial-weighted
   massless tadpoles in its actual cograph. Its contribution to this
   restricted massless original family is therefore exactly zero in
   dimensional regularization. After including these zero terms, the
   nonzero possible proper-forest contributions are precisely the
   original independent self-energy counterterms.

This is a forest theorem for the specified original family. It is not
a calculation of the other three-loop graph families or a physical
supercharge coefficient.

## 1. Complete graph classification, at arbitrary loop and derivative order

Use the existing loop label \(n\): there are \(n-1\) original
self-energy bubbles, distributed in any order along the two source
fermion lines. Each bubble has two vertices joined by one fermion and
one vector edge. The fermion segments between bubbles and the final
vector joining the two output vertices are the remaining backbone.

Let \(h\) be the number of ordinary holomorphic derivatives at the
bilinear source. In the following counting only, \(v\) and \(f\)
count omitted vector and omitted fermion edges of a source-containing
subgraph.

**Source-subgraph classification.** Every one-particle-irreducible
subgraph containing the source must contain the entire backbone and
every original vertex. At each bubble it contains either both edges,
only the fermion, or only the vector. A proper such subgraph therefore
satisfies

\[
1\leq v+f\leq n-1.
\]

Its exact number of loops, superficial degree, and multiplicity are

\[
\boxed{
\begin{aligned}
\text{loops}&=n-v-f,\\
\text{superficial degree}&=h-2v-3f,\\
\text{multiplicity}&=\frac{(n-1)!}{v!f!(n-1-v-f)!}.
\end{aligned}}
\tag{1}
\]

**Proof.** The source has two incident fermion lines. A connected
subgraph containing only one of them has a bridge and is not
one-particle irreducible. A cycle through both must traverse both
source-to-output paths and the joining vector. Every successive
bubble must consequently be traversed by at least one of its two
parallel edges. Conversely these choices give a cycle through all
vertices, with possible additional parallel edges; deleting any one
edge leaves it connected.

The full graph has \(2n\) fermion edges, \(n\) vector edges,
\(2n+1\) vertices, and \(n\) loops. Removing one parallel vector
lowers its ultraviolet degree by \(4-2=2\); removing one parallel
fermion lowers it by \(4-1=3\). The source supplies the additional
degree \(h\). The choices of the omitted parallel edges give the
multinomial coefficient in (1). There are exactly

\[
3^{n-1}-1
\]

proper source-containing one-particle-irreducible subgraphs before
the degree test. This proves (1) without extrapolating a finite graph
enumeration.

At three loops every placement therefore has the following additional
source cycles:

| Omitted vectors \(v\) | Omitted fermions \(f\) | Multiplicity | Loops | Degree |
|---:|---:|---:|---:|---:|
| 1 | 0 | 2 | 2 | \(h-2\) |
| 0 | 1 | 2 | 2 | \(h-3\) |
| 2 | 0 | 1 | 1 | \(h-4\) |
| 1 | 1 | 2 | 1 | \(h-5\) |
| 0 | 2 | 1 | 1 | \(h-6\) |

In particular \(h=1\) adds no divergent proper source subgraph,
whereas \(h=2\) adds two. At \(h=2\), each of the latter
can contain the other complete self-energy bubble in a nested forest.
Thus there are four additional proper forests per placement, besides
the four original bulk-only forests. Their cographs, rather than their
local source poles, vanish.

## 2. Why every added source-forest contribution is zero

Take a maximal source-containing member of any proper forest. It
contains every original vertex by (1). Its strict counterterm, after
its own proper subdivergences have been subtracted, is local. Thus
its dependence on every momentum entering it is polynomial, including
the momenta of the omitted edges.

After this subgraph is contracted, each omitted edge has both ends
at the same local source vertex. These are the entire cograph. A
vector supplies \(1/\ell^2\), and a fermion supplies the original
\(-i\slashed\ell C_d^{-1}/\ell^2\). The counterterm supplies
only a polynomial. Expanding that finite polynomial makes every
term a product of integrals of the form

\[
\int\frac{\mathrm d^{4-2\epsilon}\ell}
              {(2\pi)^{4-2\epsilon}}
\frac{\ell_{M_1}\cdots\ell_{M_r}}{\ell^2}=0,
\qquad r\geq0.
\tag{2}
\]

The equality is the massless scaleless integral in dimensional
regularization. Original external momenta occur only as coefficients
of this polynomial, so they cannot put a scale in any denominator in
(2). All open gamma matrices, colour factors, and spinor indices
multiply the same zero integrals. Nested source subtractions change
the local polynomial, and do not change this argument.

These tadpoles are infrared integrable near four dimensions: their
radial power is \(1+r-2\epsilon\), and the original fermion
numerator only improves that degree. This is not the replacement of
an infrared-singular logarithmic bubble by zero. No auxiliary mass is
introduced in these actual cographs.

Consequently, for every finite derivative degree and every finite
loop order in this massless family,

\[
\boxed{
\text{nonzero possible proper forests per placement}=2^{n-1}.}
\tag{3}
\]

Equation (3) now includes an explicit evaluation of the additional
source forests. It does not assert their absence or use a reduced
propagator. The same spanning-vertex argument applies when a complete
original matter self-energy replaces one of the gauge bubbles; the
omitted-edge cographs still contain the original massless propagators
and local polynomials. Physical matter masses would invalidate that
massless-tadpole conclusion and are not included in this calculation.

## 3. An actual nonzero source-subgraph pole at derivative degree two

For the pure-gauge graph, omit a vector from one bubble and retain the
other bubble. The omitted vector's two endpoints are external vectors
of the source subgraph, with indices \(\alpha,\beta\). Place two
ordinary derivatives, with dotted indices \(\dot u,\dot v\), on
the first source gaugino. At the local ultraviolet order, its original
open outer numerator is

\[
\begin{aligned}
k_{+\dot u}k_{+\dot v}\sum_M
&[e_{\bar\lambda_{\dot a}}^T
\slashed k\gamma_\alpha\slashed k\gamma_\beta
\slashed k\gamma_M]_c\\
&\times[e_{\bar\lambda_{\dot b}}^T
\slashed k\gamma_M]_d .
\end{aligned}
\tag{4}
\]

The denominator after the retained complete gauge self-energy is
integrated is \((k^2)^{5+\epsilon}\). Both \(c,d\) are full
original Majorana indices. The four gamma-momentum factors and the
two derivative momenta in (4) are all retained.

For an explicit completely indexed angular statement, introduce six
summation indices \(R,S,N_1,N_2,N_3,N_4\). The full continued
rank-six angular tensor multiplying the scalar radial integral is

\[
\begin{aligned}
\sigma^R_{+\dot u}\sigma^S_{+\dot v}
\sum_{\substack{\text{15 pairings of}\\
                 R,S,N_1,N_2,N_3,N_4}}
\prod_{\{I,J\}\text{ in the pairing}}g_{IJ}
\sum_M&[e_{\bar\lambda_{\dot a}}^T
\gamma_{N_1}\gamma_\alpha\gamma_{N_2}\gamma_\beta
\gamma_{N_3}\gamma_M]_c\\
&\times[e_{\bar\lambda_{\dot b}}^T
\gamma_{N_4}\gamma_M]_d.
\end{aligned}
\tag{5}
\]

This expression retains the barred and hatted summands and their
independent open Clifford tensors. Terms pairing \(R\) directly
with \(S\) vanish because
\(\sigma^R_{+\dot u}\sigma_{R+\dot v}=0\). The other
pairings need not vanish: derivative momenta can pair with the four
original fermion momenta.

An independent Gaussian Wick calculation in the original manuscript
gamma conventions gives a nonzero coefficient of the barred basis
part of (5). For

\[
(\dot a,\dot b)=(+,-),\qquad
(\dot u,\dot v)=(+,-),\qquad
(\alpha,\beta)=(0,1),
\]

the complete four-by-four matrix in the original output ordering
\((\lambda_+,\lambda_-,\bar\lambda_{\dot+},
\bar\lambda_{\dot-})\) has only

\[
\boxed{
\text{entry }(\bar\lambda_{\dot+},\bar\lambda_{\dot-})=-64i,
\qquad
\text{entry }(\bar\lambda_{\dot-},\bar\lambda_{\dot+})=64i.}
\tag{6}
\]

No terminal spinor state or equation of motion is inserted. The
independent hatted basis terms in (5) remain; (6) is a witness that
the complete source pole cannot be declared zero by holomorphic
nullness. The reversed barred-vector order \((1,0)\) gives zero
for this same source assignment, so symmetrizing the two external
bosonic attachments does not cancel (6).

The ordered colour tensor also need not vanish. With the original
\(SU(2)\) convention \(F_{abc}=\epsilon_{abc}\), source
colours \(A=B=1\), output fermion colours \(C=D=2\), and both
external vector colours equal to zero, its direct ordered value is

\[
\sum_{u,v,w,x,y,m=0}^{2}
F_{1u0}F_{uv0}F_{vxy}F_{wxy}F_{w2m}F_{12m}
=-2.
\tag{7}
\]

Equations (6)–(7) are a nonzero original tensor and colour witness;
they are not a sum of all other source-connection graphs.

## 4. Exact proper-prepared radial pole

The two source derivatives contribute \(i^2=-1\). Relative to
the original two-propagator source triangle, the additional two
fermion propagators contribute \((-i)^2=-1\). Their product
is \(+1\), so (4) has the original positive relative sign.
The retained gauge self-energy multiplies its original propagator
by the positive scalar factor proved in
[Stage 30](../stage30/q3_source_selfenergy.md).

For the pole calculation only, use an auxiliary mass \(m>0\)
in the outer radial denominator. In units
\((16\pi^2)^{-2}\), and with the tensor (5), the coupling, and
the original ordered colour tensor removed, the unsubtracted and
proper-counterterm scalar contributions are

\[
\begin{aligned}
&e^{2\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{m^2}\right)^{2\epsilon}
\frac{(1-\epsilon)\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\frac{\Gamma(2\epsilon)}{8\Gamma(5+\epsilon)},\\[2mm]
&-\frac1\epsilon e^{\gamma_{\mathrm E}\epsilon}
\left(\frac{\mu^2}{m^2}\right)^\epsilon
\frac{\Gamma(\epsilon)}{8\Gamma(5)}.
\end{aligned}
\tag{8}
\]

The rank-six radial factor follows directly from

\[
\frac{\Gamma(5-\epsilon)}{\Gamma(2-\epsilon)}
\frac1{(4-2\epsilon)(6-2\epsilon)(8-2\epsilon)}
=\frac18.
\]

Changing the inner power \((k^2)^{-\epsilon}\) to
\((k^2+m^2)^{-\epsilon}\) in this pole rearrangement has a
factor of \(\epsilon\) and lowers the ultraviolet degree by
two. It changes no pole of the properly prepared result. The actual
massless cographs in Section 2 are not assigned this auxiliary mass.

Using \(\sum_{j=1}^{4}j^{-1}=25/12\), the two double-pole
coefficients in (8) are \(1/384\) and \(-1/192\). Their
mass logarithms cancel in the simple pole, giving exactly

\[
\boxed{
\text{proper-prepared scalar poles}
=-\frac1{384\epsilon^2}-\frac{13}{4608\epsilon}.}
\tag{9}
\]

Before any epsilon-dependent Clifford decomposition, (9) is the scalar
coefficient of the full tensor (5). Such a decomposition contributes
additional simple-pole coefficients and must be performed for a full
open-basis counterterm. For the witness (6), the leading double-pole
coefficient before its original colour and coupling factors is already
unambiguously nonzero:

\[
(-64i)\left(-\frac1{384\epsilon^2}\right)
=\boxed{\frac{i}{6\epsilon^2}}.
\tag{10}
\]

The auxiliary-mass finite part is not calculated or identified with a
physical finite source amplitude. The purpose of (8)–(10) is to verify
that the zero cograph theorem cannot be replaced by an assertion that
the new source counterterms themselves vanish.

## 5. Independent verification

Run

```bash
python stage31/q3_derivative_forest_review.py --check
```

The certificate independently enumerates all relevant edge subsets
for every distribution through four loops, checks their exact
classification against (1), lists every additional three-loop forest
through derivative degree six, and records the actual omitted-edge
cographs. It evaluates all sixteen barred external-vector assignments
of the rank-six witness with every original output column open, its
nonzero original \(SU(2)\) colour factor, and the proper-prepared
radial poles. The arbitrary-order conclusions follow from Sections
1–2; the finite enumerations are independent checks of those proofs.

## 6. Separate evaluation of new derivative integrals

The program also derives the first-derivative outer integral directly.
For \(b\) uncontracted gauge bubbles its metric and single-derivative
contractions have the exact Gamma factor

\[
\frac{\Gamma((b+1)\epsilon)\Gamma(2-\epsilon)
\Gamma(2-(b+1)\epsilon)}
{2\Gamma(2+b\epsilon)\Gamma(4-(b+2)\epsilon)},
\]

and its three-momentum contraction has

\[
\frac{\Gamma(1+(b+1)\epsilon)\Gamma(1-\epsilon)
\Gamma(3-(b+1)\epsilon)}
{\Gamma(2+b\epsilon)\Gamma(4-(b+2)\epsilon)}.
\]

The Feynman-parameter mean powers are respectively \((1-x)\) and
\((1-x)^3\). With the original inner gauge bubble factors and
all four proper forests, each first-derivative metric or single-
derivative tensor coefficient has poles

\[
\frac1{36\epsilon^3}+\frac5{216\epsilon^2}
-\frac{17}{1296\epsilon},
\]

and complete finite term

\[
-\frac1{36}\log^3\frac{p^2}{\mu^2}
+\frac5{72}\log^2\frac{p^2}{\mu^2}
-\frac{37}{216}\log\frac{p^2}{\mu^2}
+\frac{\zeta(3)}{18}-\frac{49}{7776}.
\]

The momentum tensor has zero poles and finite coefficient

\[
\frac13\log^2\frac{p^2}{\mu^2}
-\frac29\log\frac{p^2}{\mu^2}+\frac{11}{27}.
\]

The independent expansion also checks the complete poles and finite
coefficient of the second-derivative double-contraction tensor. It
retains the negative shift in
\(\Gamma(-1+(b+1)\epsilon)\) and reproduces the poles

\[
-\frac1{144\epsilon^3}-\frac7{1728\epsilon^2}
+\frac{107}{20736\epsilon}.
\]

All twelve Laurent coefficients, including all three finite
coefficients, agree with the primary calculation. The review uses a
separate short-array Gamma expansion and imports none of its
integration functions. The other matter/mixed finite blocks are not
claimed as independently replayed here.
