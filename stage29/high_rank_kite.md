# The original rank-three two-loop witness: exact integral and open source forests

The unintegrated witness in [Stage 28](../stage28/two_loop_remaining_obstruction.md)
has now been integrated at nonexceptional physical momentum. Its two
overlapping ultraviolet subgraphs have been subtracted as **open tensors**,
before their fermion ends are sewn. For this particular coefficient their
subtractions agree with the scalar dimension-shift calculation. That
agreement is proved below; it is not assumed for other graphs.

The result requires both the coefficient of epsilon and the coefficient
of epsilon squared in the continued rank-three state invariant. The
original scalar normalization of the hatted spinor fixes neither number.
The complete source graph sum and finite symmetry-restoring source terms
remain outside this calculation. In particular, the following is not a
completed physical \(Q_2\).

Run the exact certificate from the repository root:

```bash
python stage29/high_rank_kite.py --check
```

The [program](high_rank_kite.py) and [full output](high_rank_kite.json)
record the original routing, all source dotted indices, all four original
output-spinor components, every vector-momentum coefficient, the separate
Majorana/Wick signs, and the two open forest calculations. No holomorphic
amplitude enters.

## 1. Original numerator, momentum routing, and measure

Use exactly the source, vertex, line, and external-slot assignment in
Stage 28's witness. The external gaugino has four-dimensional Euclidean
momentum \(p\), with \(p^2>0\). The field left at the source has momentum
\(v\). The frozen original routing gives the five internal momenta

\[
k,\qquad p-k,\qquad k-q,\qquad q,\qquad p-q.
\]

Thus the denominator is

\[
k^2(p-k)^2(k-q)^2q^2(p-q)^2. \tag{1}
\]

Every loop has the existing measure

\[
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\varepsilon
\frac{d^{4-2\varepsilon}k}{(2\pi)^{4-2\varepsilon}}.
\]

The two original hatted words, in traversal order, are

\[
\widehat{\slashed k}\widehat{\slashed q}\Gamma^m,
\qquad
(-\widehat{\slashed k})\Gamma_m(\widehat{\slashed k}-\widehat{\slashed q}).
\]

The rank-one commuting-state bilinear is zero by its transpose identity.
Consequently the complete product of these length-three words is

\[
-\sum_{a,b,c,d,m}
(s_0^T\widehat C\Gamma^{[abm]}s_0)
(s_0^T\widehat C\Gamma^{[cdm]}s_0)
\widehat k_a\widehat k_c\widehat q_b\widehat q_d. \tag{2}
\]

No assumption about the value of the rank-three bilinear is made.
The hatted Schwinger quadratic matrix is

\[
\begin{pmatrix}
\alpha_0+\alpha_1+\alpha_2&-\alpha_2\\
-\alpha_2&\alpha_2+\alpha_3+\alpha_4
\end{pmatrix}.
\]

The crossed and uncrossed Gaussian contractions in (2) give

\[
-\frac{\displaystyle\sum_{a,b,m}
(s_0^T\widehat C\Gamma^{[abm]}s_0)^2}
{4\big[(\alpha_0+\alpha_1+\alpha_2)
(\alpha_2+\alpha_3+\alpha_4)-\alpha_2^2\big]} . \tag{3}
\]

This is the determinant of the full two-momentum covariance, including
the crossed contraction. The extra inverse determinant in (3) changes
the scalar Feynman-parameter exponent to that of the five-line integral
in \(6-2\varepsilon\) dimensions. This is an exact Gaussian integration
identity inside the original \(4-2\varepsilon\)-dimensional calculation.
No change of the regulated field theory or its spinor algebra is made.

## 2. Exact nonexceptional-momentum scalar integral

For the scalar five-line integral, integration by parts with the vector
\(k-q\) gives

\[
\begin{aligned}
(D-4)\int\frac{d^Dk\,d^Dq}
 {k^2(k-p)^2q^2(q-p)^2(k-q)^2}
={}&2\int\frac{d^Dk\,d^Dq}
 {(k^2)^2(k-p)^2q^2(q-p)^2}\\
&-2\int\frac{d^Dk\,d^Dq}
 {(k^2)^2(k-p)^2(q-p)^2(k-q)^2}.
\end{aligned} \tag{4}
\]

The same common dimension-dependent measure is understood in all three
terms. The first right-hand integral factorizes. In the second, integrating
\(q\) first changes the exponent of \((k-p)^2\) to \(3-D/2\).
The one-loop parameter identity

\[
\int\frac{d^Dk}{\pi^{D/2}}
\frac1{(k^2)^a((k-p)^2)^b}
=(p^2)^{D/2-a-b}
\frac{\Gamma(a+b-D/2)\Gamma(D/2-a)\Gamma(D/2-b)}
{\Gamma(a)\Gamma(b)\Gamma(D-a-b)}
\tag{5}
\]

therefore evaluates (4) completely. At \(D=6-2\varepsilon\), after
removing the common \(p^2/(16\pi^2)^2\) associated with the original
two-loop measure, the scalar coefficient is

\[
\begin{aligned}
&\frac{e^{2\gamma_{\rm E}\varepsilon}}{1-\varepsilon}
\left(\frac{\mu^2}{p^2}\right)^{2\varepsilon}
\frac{\Gamma(\varepsilon-1)\Gamma(2-\varepsilon)^2}
     {\Gamma(4-2\varepsilon)}\\
&\quad\times\left[
\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)\Gamma(2-\varepsilon)}
     {\Gamma(3-2\varepsilon)}
-\frac{\Gamma(2\varepsilon-1)\Gamma(1-\varepsilon)\Gamma(3-2\varepsilon)}
     {\Gamma(\varepsilon)\Gamma(4-3\varepsilon)}
\right].
\end{aligned} \tag{6}
\]

Equation (4) is understood as a dimensionally regulated integration-by-parts
identity, with independent analytic shifts of the propagator powers used
before their meromorphic continuation to unit powers. Its factorized
right-hand integrals do not share an absolute-convergence strip at those
unit powers. Equation (5) is first evaluated on its own convergence domain
and then continued. The original complete graph with off-shell
\(p^2>0\) is free of infrared poles at \(\varepsilon=0\).

The original numerator (2) multiplies (6) by minus one quarter of the
state sum in (3). No external equation of motion is imposed.

## 3. The source triangle must be subtracted as an open tensor

The first triangle uses original edges \(0,1,2\). Its three hatted
fermion numerators require the complete tensor pole

\[
\begin{aligned}
&\operatorname{Pole}\left[
\int_k
\frac{\widehat k_a\widehat k_b(\widehat k-\widehat q)_c}
 {k^2(k-p)^2(k-q)^2}\right]\\
&\qquad=\frac1{16\pi^2\varepsilon}
\left[-\frac16\widehat g_{ab}\widehat q_c
       +\frac1{12}\widehat g_{ac}\widehat q_b
       +\frac1{12}\widehat g_{bc}\widehat q_a\right].
\end{aligned} \tag{7}
\]

Here \(\operatorname{Pole}\) extracts negative powers of epsilon;
the full Clifford and external-index tensors stay open. To obtain (7),
write \(k=\ell+yp+zq\) in the triangle parameters. Since
\(\widehat p=0\), the logarithmically divergent numerator is

\[
(z-1)\widehat g_{ab}\widehat q_c
 +z\widehat g_{ac}\widehat q_b
 +z\widehat g_{bc}\widehat q_a,
\]

times the centered covariance and its radial pole. The triangle
integrals of \(1\) and \(z\) are \(1/2\) and \(1/6\), respectively;
the covariance supplies the remaining factor \(1/2\).

Only now sew (7) to the original remaining chain. The three terms give,
in their displayed order,

\[
-\frac1{6\varepsilon}\sum_{a,b,d,m}
(s_0^T\widehat C\Gamma^{[abm]}s_0)
(s_0^T\widehat C\Gamma^{[adm]}s_0)\widehat q_b\widehat q_d,
\]

\[
-\frac1{12\varepsilon}\sum_{a,b,d,m}
(s_0^T\widehat C\Gamma^{[abm]}s_0)
(s_0^T\widehat C\Gamma^{[adm]}s_0)\widehat q_b\widehat q_d,
\qquad 0. \tag{8}
\]

The common factor \(1/(16\pi^2)\) is suppressed in (8).
The third zero can also be checked before antisymmetric expansion:

\[
\sum_b\Gamma^b\Gamma^m\Gamma_b=(d-6)\Gamma^m,
\qquad s_0^T\widehat C\Gamma^m s_0=0.
\]

This identifies a potentially dangerous finite term. The explicit
\((d-4)/\varepsilon\) scalar part would be removed when taking the
strict pole of an open coefficient. Its surviving chain is nevertheless
zero identically, so it makes no finite difference here.

After the **negative** of the pole (8) is inserted, the outer covariance
gives the contribution

\[
\frac{\displaystyle\sum_{a,b,m}
(s_0^T\widehat C\Gamma^{[abm]}s_0)^2}{8\varepsilon}
\frac{p^2}{(16\pi^2)^2}
e^{\gamma_{\rm E}\varepsilon}
\left(\frac{\mu^2}{p^2}\right)^\varepsilon
\frac{\Gamma(\varepsilon-1)\Gamma(2-\varepsilon)^2}
     {\Gamma(4-2\varepsilon)}.
\tag{9}
\]

The lower-order pole is retained through its outer integration; the
finite part of that integration is not set to zero.

## 4. The action-breaking triangle and its evanescent source tensor

The other triangle uses original edges \(2,3,4\). Its complete
two-index pole is

\[
\operatorname{Pole}\left[
\int_q\frac{\widehat q_b(\widehat k-\widehat q)_d}
 {q^2(q-p)^2(q-k)^2}\right]
=-\frac{\widehat g_{bd}}{4(16\pi^2)\varepsilon}. \tag{10}
\]

The open hatted Clifford tensor is not a scalar. In the actual reversed
word order its full decomposition is

\[
\sum_{b,m}\Gamma^b\Gamma^m\otimes\Gamma_m\Gamma_b
=(d-4)\,1\otimes1
-\sum_{b,m}\Gamma^{[bm]}\otimes\Gamma_{[bm]}. \tag{11}
\]

The rank-two tensor in (11) must be kept. Multiplication by the original
remaining outer slashes gives the rank-three pair in (2). Removing the
open evanescent tensor would lose this contribution.

Strict minimal subtraction does not include the finite
\((d-4)/\varepsilon\) scalar in its pole counterterm. For this
specific cograph, that scalar would multiply

\[
(s_0^T\widehat C\widehat{\slashed k}s_0)
(s_0^T\widehat C\widehat{\slashed k}s_0)=0.
\]

Thus strict subtraction of the original open tensor gives another
copy of (9). This proves the equality of the actual two open-tensor
subtractions with the two dimension-shifted scalar triangle subtractions
for this particular state coefficient. A bare dimension-shift identity
alone would not have established it.

The triangles share edge \(2\). They are neither nested nor disjoint,
so their product is not an allowed forest. The complete proper-forest
list for this branch consists of the empty forest and the two individual
triangles. The four-edge one-loop cycle is ultraviolet convergent.

## 5. Laurent coefficients and the finite continuation dependence

The table gives the scalar coefficient after removing
\(p^2/(16\pi^2)^2\). Each logarithm is exactly
\(\log(p^2/\mu^2)\). The original hatted word multiplies every
entry by minus one quarter of the sum in (3).

| Contribution | Coefficient of \(1/\varepsilon^2\) | Coefficient of \(1/\varepsilon\) | Finite coefficient |
| --- | ---: | --- | --- |
| Original bare integral (6) | \(-1/12\) | \(\tfrac16\log(p^2/\mu^2)-\tfrac12\) | \(-\tfrac16\log^2(p^2/\mu^2)+\log(p^2/\mu^2)-\tfrac{47}{24}+\tfrac{\pi^2}{72}\) |
| Sum of both proper counterterm cographs | \(1/6\) | \(-\tfrac16\log(p^2/\mu^2)+\tfrac49\) | \(\tfrac1{12}\log^2(p^2/\mu^2)-\tfrac49\log(p^2/\mu^2)+\tfrac{26}{27}-\tfrac{\pi^2}{72}\) |
| Prepared scalar integral | \(1/12\) | \(-1/18\) | \(-\tfrac1{12}\log^2(p^2/\mu^2)+\tfrac59\log(p^2/\mu^2)-\tfrac{215}{216}\) |

Both prepared poles are local. Omitting either triangle leaves a
nonzero \(\log(p^2/\mu^2)/\varepsilon\) coefficient; the program
retains this negative control.

Suppose the continued state invariant is regular and vanishes at
\(\varepsilon=0\), as required for an evanescent tensor with no
remaining hatted directions. In the next formula
\([\varepsilon^r]\) means its coefficient of \(\varepsilon^r\).
As in Stage 28's nested-master convention, first perform the terminal
state continuation, then minimally subtract the resulting scalar Laurent
series. In this explicitly specified convention, the finite integral of
the **original word** (2) is

\[
\boxed{
\frac{p^2}{(16\pi^2)^2}
\left[
\frac1{72}[\varepsilon]\sum_{a,b,m}
 (s_0^T\widehat C\Gamma^{[abm]}s_0)^2
-\frac1{48}[\varepsilon^2]\sum_{a,b,m}
 (s_0^T\widehat C\Gamma^{[abm]}s_0)^2
\right].} \tag{12}
\]

The logarithms in the prepared finite scalar column cannot contribute
to (12), because the state invariant has zero constant term. Its two
positive epsilon coefficients multiply the prepared simple and double
poles. Retaining only its first coefficient is therefore insufficient.
Neither coefficient is fixed or chosen in this packet.

There is a distinct overall source convention. Subtracting the formal
rank-three tensor pole before terminal continuation adds

\[
\frac{p^2}{4(16\pi^2)^2}
\left(\frac1{12\varepsilon^2}-\frac1{18\varepsilon}\right)
\sum_{a,b,m}(s_0^T\widehat C\Gamma^{[abm]}s_0)^2.
\tag{13}
\]

Its finite local term is minus (12). In that convention the isolated
branch has finite terminal value zero. Both prescriptions have the same
proper **open-tensor** triangle forest calculations in Sections 3 and 4;
they differ in the overall finite source normalization. The code checks
the difference explicitly. Identifying either one with the desired
physical source requires the corresponding source and partner matching.

## 6. Original spinor, colour, and orbit factors

For both source cases the canonical orbit has eight original Wick
contractions and the two identical gaugino-vector insertions carry
\(1/2!\). The original tensors and signs are

| Source | Original four-dimensional numerator | Wick/colour sign | Hatted-word orientation sign | Source-first action-breaking sign |
| --- | --- | ---: | ---: | ---: |
| \(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\) | \(-\tfrac i4\epsilon_{\dot b\dot e}\lambda_-^C(p)\mathfrak f^D_{\rm lin}(v)\) | \(+1\) | \(-1\) | \(+1\) |
| \(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\) | \(-\tfrac i4\epsilon_{\dot b\dot e}\lambda_-^C(p)\bar\lambda^D_{\dot a}(v)\) | \(-1\) | \(-1\) | \(-1\) |

Both therefore multiply (12) by

\[
i g^3\epsilon_{\dot b\dot e}\delta_{AD}
\sum_{x,y,z}F_{Bxy}F_{Cxz}F_{Eyz}
\]

and by the corresponding displayed pair of original external fields.
The two minus signs in this calculation have different origins. The
stored hatted-word orientation sign arises when an odd Clifford word is
traversed backwards through its charge-conjugation pairing. It does not
change the directed momentum vectors stored on that word. The program
reconstructs those vectors explicitly as
\((k,q,m)\) and \((-k,m,k-q)\); their exterior-product sign is
still minus one and is the sign in (2). Thus the orientation factor in
the table and the minus sign in (3) are both required and are not a
duplicate sign.

The field strength is precisely Stage 28's linear source tensor; no
nonlinear completion is inferred from this orbit alone. The program
reconstructs the original full tensor for every dotted source assignment
and all four vector-momentum coefficients. It also checks the original
orbit multiplicity from the Wick census.

These are off-shell source coefficients. Their \(p^2\) factor is kept;
no equation-of-motion identification is performed.

## 7. Scope of the new result

The calculation closes the nonexceptional-momentum scalar integration
and proper ultraviolet forests for the previously exhibited original
rank-three witness. It also shows explicitly how the open rank-two
source counterterm becomes a rank-three terminal state contraction.
The companion [ordinary pair-source pole](source_pole.md) computes that
missing source sector with all external spinors left open.

The subsequent [complete raw local sum](high_rank_sum.md) finds that
the mass-independent cubic Taylor coefficient of this state invariant
cancels separately in both raw families, for every dotted input, before
scalar integration. This is a stronger calculation than the single
witness, with its precise local scope stated there.

The proper source forests, finite symmetry-restoring source and action
insertions, and the source/partner/current normalization remain separate.
They cannot be inferred from that raw cancellation. Where a terminal
state invariant survives those complete operations, its compatible
epsilon continuation is still required. No physical \(Q_2\) value
is assigned to the single-orbit expression (12).
