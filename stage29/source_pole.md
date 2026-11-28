# The missing ordinary two-gaugino source pole

The original ordered source is
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\), with no
derivative insertions. Its complete ordinary one-loop, order-\(g^2\),
two-gaugino pole is calculated below. Both output spinor indices remain
open in the original dimensionally continued theory. In particular,
the pole includes two evanescent source tensors that disappear if one
prematurely pairs each output with the physical constant spinor.

The calculation uses the action, charge conjugation, Feynman gauge and
\(\exp(S/\hbar)\) convention of
[Stage 25](../stage25/conventions.py). It fills the two-fermion block
left open in
[the preceding source calculation](../stage28/two_loop_barlambda_pair_source.md).
It does not calculate the rigid-degree-one source poles or the complete
two-loop supercharge.

## 1. All original contractions and their signs

At rigid degree zero, the complete original vertex census has only
one one-particle-irreducible family with the specified source and two
gaugino outputs: the triangle containing two original
\((\Lambda,V,\Lambda)\) action vertices. There are eight contractions
before assigning the two distinct ordered external colours, and sixteen
after that assignment. Neither source leg can be external in a
one-particle-irreducible graph of this family.

Each Majorana action vertex carries \(1/2\); the action expansion has
\(1/2!\). Thus each labelled contraction starts with \(1/8\).
The two source fermion momenta in the ultraviolet numerator are
\(k,-k\). Their two propagator phases \((-i)^2\) cancel the sign
from these opposite momenta.

The original vertex identity is

\[
(C_d\gamma_M)^T=C_d\gamma_M.
\]

For the two choices of internal fermion slot, the literal contractions
are respectively

\[
e_{\bar\lambda_{\dot a}}^T
(-i\slashed k C_d^{-1})\frac{C_d\gamma_M}{2},
\qquad
e_{\bar\lambda_{\dot a}}^T
(-i\slashed k C_d^{-1})\frac{(C_d\gamma_M)^T}{2}.
\]

Both equal \(-i e_{\bar\lambda_{\dot a}}^T\slashed k\gamma_M/2\).
The source row includes its original hatted constant-spinor endpoint.
The output column remains the entire original spinor column.

The literal Grassmann permutation and the original antisymmetric colour
tensor give

| Ordered colour | Labelled contractions | Coefficient of each contraction | Sum |
|---|---:|---:|---:|
| \(\sum_xF_{ACx}F_{BDx}\) | 8 | \(1/8\) | \(1\) |
| \(\sum_xF_{ADx}F_{BCx}\) | 8 | \(-1/8\) | \(-1\) |

In the second row the two output spinor slots are exchanged. No colour
trace or equation of motion is used. The certificate records the original
slots, the complete fermion permutation, both unsimplified colour triples,
and both signs for each of the sixteen contractions.

The same two-gaugino block holds in a general renormalizable
\(\mathcal N=1\) gauge theory with matter. The two action vertices
must supply four gaugino slots. A gauge gaugino–matter Yukawa vertex
has one such slot and a superpotential vertex has none. They therefore
cannot occur in this particular one-loop output block. This statement
does not exclude mixing into other matter-containing outputs.

## 2. Full-dimensional ultraviolet integral

The triangle is logarithmically divergent. Differentiating in any
external momentum lowers its ultraviolet degree, so its pole is
independent of every barred and hatted external momentum. For this
primitive one-loop graph, an auxiliary mass \(m>0\) gives an
infrared-safe evaluation of that pole. It is not used to assign the
finite nonlocal amplitude.

With \(d=4-2\epsilon\) and the existing modified-minimal-subtraction
measure, the exact tensor integral is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{\mathrm d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_Nk_P}{(k^2+m^2)^3}\\
&\hspace{12mm}=
\frac{\delta_{NP}}{64\pi^2}
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{m^2}\right)^\epsilon\Gamma(\epsilon).
\end{aligned}
\tag{1}
\]

Indeed, isotropy contributes \(\delta_{NP}/d\), while the radial
integral of \(k^2/(k^2+m^2)^3\) contributes
\(d\Gamma(\epsilon)/4\). Their product is exactly
\(\delta_{NP}\Gamma(\epsilon)/4\). In units
\(1/(16\pi^2\epsilon)\), the tensor residue is \(1/4\).

Before minimal subtraction, the complete direct ordered-colour tensor
therefore has the factor

\[
\frac14\sum_{M,N}
\left[e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M\right]_c
\left[e_{\bar\lambda_{\dot b}}^T\gamma_N\gamma_M\right]_d.
\tag{2}
\]

Here \(c,d\) are the two full original output spinor indices.
The sums include all barred and hatted vector and momentum directions.

## 3. Strict minimal subtraction in the open Clifford basis

The original hatted algebra is

\[
\Gamma^m\Gamma^n=-\hat g^{mn}+\Gamma^{[m}\Gamma^{n]},
\qquad \hat g^m{}_m=d-4.
\]

The two hatted-gamma factors in (2) obey the exact tensor identity

\[
\sum_{m,n}\Gamma^m\Gamma^n\otimes\Gamma_m\Gamma_n
=(d-4)\,1\otimes1
+\sum_{m,n}\Gamma^{[m}\Gamma^{n]}
       \otimes\Gamma_{[m}\Gamma_{n]}.
\tag{3}
\]

The mixed scalar/blade terms vanish by their actual symmetric–antisymmetric
index contractions. The second term in (3) remains an open tensor.

The explicit first term gives

\[
\frac{d-4}{4\epsilon}=-\frac12.
\tag{4}
\]

It therefore contributes no pole in the regular basis consisting of
barred tensors, hatted rank-one tensors and hatted antisymmetric
rank-two tensors. Its finite coefficient is not an extra source
counterterm in strict minimal subtraction. Equation (4) by itself is
not the finite part of the complete physical triangle.

The complete pole is

\[
\boxed{
\begin{aligned}
&\left.\Gamma^{(1)}
 [\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b};
  \Lambda^C_c,\Lambda^D_d]\right|_{\mathrm{pole}}\\
&=\frac{g^2}{64\pi^2\epsilon}
\sum_x F_{ACx}F_{BDx}
\left\{
\sum_{M,N}
 [e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_c
 [e_{\bar\lambda_{\dot b}}^T\gamma_N\gamma_M]_d
 -(d-4)[e_{\bar\lambda_{\dot a}}^T]_c
         [e_{\bar\lambda_{\dot b}}^T]_d
\right\}\\
&\quad-\frac{g^2}{64\pi^2\epsilon}
\sum_x F_{ADx}F_{BCx}
\left\{
\sum_{M,N}
 [e_{\bar\lambda_{\dot a}}^T\gamma_N\gamma_M]_d
 [e_{\bar\lambda_{\dot b}}^T\gamma_N\gamma_M]_c
 -(d-4)[e_{\bar\lambda_{\dot a}}^T]_d
         [e_{\bar\lambda_{\dot b}}^T]_c
\right\}.
\end{aligned}}
\tag{5}
\]

The displayed subtraction removes only the explicit scalar factor in
(3). It does not set hatted gamma matrices, hatted index sums, or any
output spinor to zero. The minimal-subtraction source counterterm is
the negative of (5).

For a fully indexed statement, let \(u,v\) be the open hatted spinor
indices of the two output gauginos. In units
\(g^2\sum_xF_{ACx}F_{BDx}/(16\pi^2\epsilon)\), the direct
ordered-colour part of (5) has the following complete spinor blocks:

\[
\begin{aligned}
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
&\longrightarrow \lambda^C_{\alpha,u}\lambda^D_{\beta,v}:\\
&\quad
\epsilon_{\dot a\dot b}\epsilon_{\alpha\beta}
\sum_m(s_0^T\widehat C\Gamma^m)_u
       (s_0^T\widehat C\Gamma_m)_v,
\end{aligned}
\tag{6}
\]

\[
\begin{aligned}
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
&\longrightarrow
 \bar\lambda^C_{\dot c,u}\bar\lambda^D_{\dot d,v}:\\
&\quad
2\epsilon_{\dot a\dot b}\epsilon_{\dot c\dot d}
 (s_0^T\widehat C)_u(s_0^T\widehat C)_v\\
&\qquad+
\frac14\delta_{\dot a\dot c}\delta_{\dot b\dot d}
\sum_{m,n}
(s_0^T\widehat C\Gamma^{[m}\Gamma^{n]})_u
(s_0^T\widehat C\Gamma_{[m}\Gamma_{n]})_v.
\end{aligned}
\tag{7}
\]

Both mixed dotted–undotted output blocks are zero. The epsilons are
the original lower-index \(\mathrm{EPS\_DOWN}\) tensors. The
Kronecker deltas in (7) state equality of the original component
labels; no spinor index is contracted away. The crossed-colour term
is minus these tensors with the two complete output slots exchanged.

Equations (6) and (7) show explicitly why a physical external check
alone is insufficient for this source subgraph. Their open hatted
rank-one and rank-two tensors are nonzero.

## 4. Physical-output check and the source-forest implication

For the separate check with physical external states, the original
commuting spinor identities give

\[
s_0^T\widehat C s_0=1,\qquad
s_0^T\widehat C\Gamma^m s_0=0,\qquad
s_0^T\widehat C\Gamma^{[m}\Gamma^{n]}s_0=0.
\]

Only after this final external pairing, the answer is

\[
\boxed{
\frac{2g^2}{16\pi^2\epsilon}
\epsilon_{\dot a\dot b}\epsilon_{\dot c\dot d}
\sum_x\bigl(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\bigr).
}
\tag{8}
\]

Every other physical chirality block is zero. The frozen original Wick
engine independently reproduces all entries of (8), for all four
ordered source dotted-index pairs and both literal colour structures.
This check does not replace the open counterterm (5).

The retained rank-two source tensor can contribute to the outstanding
rank-three source forests. The exact sewing identity is

\[
\Gamma^{[m}\Gamma^{n]}\Gamma^r
=\Gamma^{[m}\Gamma^n\Gamma^{r]}
 -\hat g^{nr}\Gamma^m+\hat g^{mr}\Gamma^n.
\]

Consequently,

\[
\sum_{m,n,r}
\left(s_0^T\widehat C\Gamma^{[m}\Gamma^{n]}\Gamma^r s_0\right)^2
=\sum_{m,n,r}
\left(s_0^T\widehat C\Gamma^{[m}\Gamma^n\Gamma^{r]}s_0\right)^2.
\tag{9}
\]

The direct ordered-colour source-pole coefficient of this tensor is
\(1/(4\epsilon)\); the counterterm coefficient is
\(-1/(4\epsilon)\), in units \(g^2/(16\pi^2)\), before
the remaining graph's own numerator, colour and integration factors.
Equation (9) supplies the open source tensor needed for that sewing.
It does not assert its survival or cancellation in the full two-loop
sum.

## 5. Verification and remaining scope

[source_pole.py](source_pole.py) produces
[source_pole.json](source_pole.json), with 142 exact grouped checks.
The checks include the independent sixteen-contraction sign calculation,
the complete original-field topology census, full open matrix comparisons
in one and three hatted directions with two rationally normalized
constant states, and the frozen original-engine physical comparison.
The matrix realizations test the formal identities; no dimensional
continuation is inferred from their integer dimensions.

The missing work remains the other source-output species, covariant
derivative insertions, rigid-degree-one source poles, finite source and
current normalization, and the complete two-loop source/partner graph
sum. Equations (5)–(9) are source-renormalization data, not a completed
\(Q_2\) or \(Q_3\).

```bash
python stage29/source_pole.py --check
```
