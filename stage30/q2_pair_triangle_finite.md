# The nonzero finite ordinary two-hatted-vector source triangle

The original source is
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\).
The outputs are the two original hatted vectors
\(\widehat V_M^C(p),\widehat V_N^D(q)\), with arbitrary independent
full barred and hatted momenta. The source ultraviolet pole is zero.
Its complete ordinary finite amplitude is **nonzero**, including in
the kinematics required when one vector is an external barred-momentum
leg and the other is sewn into the next loop.

All formulas below are original amputated source vertices in the
Stage 25 action, charge-conjugation and \(\exp(S/\hbar)\) convention.
No source colour is traced. The hatted rank-three tensor is left as
its original constant-spinor bilinear; no value or dimensional
continuation for that bilinear is assigned.

## 1. Complete original attachments and coefficient

The source has two gaugino slots. At one loop, coupling degree two
and two vector outputs, the only original one-particle-irreducible
family has two gaugino-vector vertices. The complete species census
has eight attachments before assigning the two ordered external
vector colours and sixteen afterwards.

Use the original action slot order
\((\Lambda,V,\Lambda)\) at each vertex. For one ordering along the
source-to-source fermion path, the full numerator and denominator are

\[
\frac{
\slashed k\,\gamma_M(\slashed k-\slashed p)
\gamma_N(\slashed k-\slashed p-\slashed q)C_d^{-1}
}{
k^2(k-p)^2(k-p-q)^2
}.
\tag{1}
\]

All three slashes in (1) contain their full BMHV momentum.
The source rows are the original \(\dot a,\dot b\) rows, including
their original fixed hatted spinors.

For the canonical attachment, the source slots are \(0,1\), and
the two action vertices have slots \((2,3,4)\), \((5,6,7)\).
The literal Wick pairs are \((0,2),(1,7),(4,5)\).
Their fermion permutation is \((0,2,1,7,4,5)\), with sign \(-1\).
The last propagator reverses its path momentum, giving another
\(-1\). The two literal colour tensors are
\(F_{ACx}F_{xDB}=-F_{ACx}F_{BDx}\).
The three propagator phases give \((-i)^3=i\).
The two Majorana factors and the action expansion give
\((1/2)^2/2!=1/8\).
Thus this original attachment has coefficient
\(-ig^2F_{ACx}F_{BDx}/8\).

Every attachment is recorded independently:

| Ordered colour chain | Attachments | Coefficient per attachment | Complete coefficient |
|---|---:|---:|---:|
| \(F_{ACx}F_{BDx}\) | 8 | \(-i/8\) | \(-i\) |
| \(F_{ADx}F_{BCx}\) | 8 | \(-i/8\) | \(-i\) |

The common factor \(g^2\) is outside the last two columns.
There is no omitted source factor \(1/2\); the original source
fermions and the two external vector slots are ordered.
The identities
\((C_d\gamma_M)^T=C_d\gamma_M\) and
\((\gamma_MC_d^{-1})^T=\gamma_MC_d^{-1}\)
retain the original Majorana orientation throughout this calculation.

Reversing the complete source-to-source path gives the negative
transpose of its source-spinor matrix after
\(k\mapsto p+q-k\). The complete dotted matrix found below is
\(\epsilon_{\dot a\dot b}\) times its hatted tensor.
Consequently the reversed vector ordering gives the same kernel.
The full amplitude therefore has the unreduced colour sum

\[
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right).
\tag{2}
\]

## 2. Exact full-dimensional integration

Combine the three denominators with
\(x_0,x_1,x_2\geq0\), \(x_0+x_1+x_2=1\). The exact shift is

\[
\begin{aligned}
k&=\ell+(1-x_0)p+x_2q,\\
k-p&=\ell-x_0p+x_2q,\\
k-p-q&=\ell-x_0p-(1-x_2)q,\\
\Delta&=x_0x_1p^2+x_1x_2q^2+x_0x_2(p+q)^2.
\end{aligned}
\tag{3}
\]

Here all scalar products are full BMHV scalar products.
The loop dimension is \(d=4-2\epsilon\), with the repository's
modified-minimal-subtraction measure.

The complete isotropic Gaussian calculation uses

\[
\begin{aligned}
\sum_R\gamma_R\gamma_M\gamma_R
&=(d-2)\gamma_M,\\
\sum_R\gamma_R\gamma_M\slashed k\gamma_N\gamma_R
&=(d-6)\gamma_M\slashed k\gamma_N\\
&\quad+4\left(-k_M\gamma_N+g_{MN}\slashed k-k_N\gamma_M\right).
\end{aligned}
\tag{4}
\]

These are full Clifford identities; their hatted and barred terms
are not averaged separately.
The radial coefficient of the numerator quadratic in the loop momentum is
\(\Gamma(\epsilon)\Delta^{-\epsilon}/2\).
The loop-momentum-independent numerator has coefficient
\(\Gamma(1+\epsilon)\Delta^{-1-\epsilon}\).

Between the original two dotted source rows, the rank-one terms
in (4) vanish by the original chirality and transpose identities.
The coefficient quadratic in the loop momentum is exactly

\[
\begin{aligned}
&\epsilon_{\dot a\dot b}
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\\
&\quad\times
\left(
\big[-(d-2)+(d+2)x_0\big]\hat p_r
+\big[(d-2)-(d+2)x_2\big]\hat q_r
\right).
\end{aligned}
\tag{5}
\]

At \(d=4\), its complete simplex integral vanishes:

\[
\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
dx_0\,dx_2\,
\left[(6x_0-2)\hat p_r+(2-6x_2)\hat q_r\right]=0.
\tag{6}
\]

This is the direct ultraviolet-pole calculation for each ordered
chain. It independently confirms the earlier
[ordinary gauge identity](../stage28/two_loop_barlambda_pair_source.md).

The cubic shifted numerator is also evaluated completely.
Its apparent rank-five term contains three vectors in the span
of \(p,q\), and its exterior product is zero.
Its remaining barred two-gamma antisymmetric coefficient cancels
by

\[
\begin{aligned}
&\det\!\begin{pmatrix}-x_0&x_2\\-x_0&x_2-1\end{pmatrix}
\big((1-x_0)p+x_2q\big)\\
&-\det\!\begin{pmatrix}1-x_0&x_2\\-x_0&x_2-1\end{pmatrix}
\big(-x_0p+x_2q\big)\\
&+\det\!\begin{pmatrix}1-x_0&x_2\\-x_0&x_2\end{pmatrix}
\big(-x_0p-(1-x_2)q\big)=0.
\end{aligned}
\tag{7}
\]

Thus the complete source-spinor matrix is
\(\epsilon_{\dot a\dot b}\), with a hatted rank-three coefficient.
Equation (7) retains every original source dotted index.

## 3. Complete amplitude at every \(\epsilon\)

The apparent \(\Gamma(\epsilon)\) term can be integrated by parts
exactly. The two parameter vector fields

\[
\begin{pmatrix}x_0(1-x_0)\\-x_0x_2\end{pmatrix},
\qquad
\begin{pmatrix}x_0x_2\\x_2(x_2-1)\end{pmatrix}
\tag{8}
\]

have divergences \(1-3x_0\) and \(3x_2-1\), respectively.
Each has zero normal component on all three simplex edges.
Differentiating \(\Delta^{-\epsilon}\) produces
\(-\epsilon\Delta^{-1-\epsilon}\partial\Delta\), so that
\(\epsilon\Gamma(\epsilon)=\Gamma(1+\epsilon)\).
The explicit positive-\(\epsilon\) coefficient in (5) supplies
the remaining terms in this exact integration by parts.

The full original amplitude is

\[
\boxed{
\begin{aligned}
&\Gamma^{(1)}
\left[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b};
\widehat V_M^C(p),\widehat V_N^D(q)
\right]\\
&=-\frac{2ig^2}{16\pi^2}\,
\epsilon_{\dot a\dot b}
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right)
e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon
\Gamma(1+\epsilon)
\\
&\quad\times
\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
\frac{dx_0\,dx_2}{\Delta^{1+\epsilon}}
\Big\{
x_2\big[(1-x_2)q^2+x_0p\!\cdot q\big]\,
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat p_r
\\
&\qquad
-x_0\big[(1-x_0)p^2+x_2p\!\cdot q\big]\,
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat q_r
\\
&\qquad
+x_2\big[x_0\hat p_N+(1-x_2)\hat q_N\big]\,
(s_0^T\widehat C\Gamma^{[Mrs]}s_0)\hat p_r\hat q_s
\\
&\qquad
-x_0\big[(1-x_0)\hat p_M+x_2\hat q_M\big]\,
(s_0^T\widehat C\Gamma^{[Nrs]}s_0)\hat p_r\hat q_s
\Big\}.
\end{aligned}}
\tag{9}
\]

There is no ultraviolet pole in (9).
The complete ordinary finite amplitude is obtained by setting
\(\epsilon=0\) in this convergent kernel at nonexceptional Euclidean
external momenta. Equation (9), rather than only its finite limit,
retains the coefficients needed when the source is inserted into a
further divergent graph.

For comparison, expanding (5) before the integration by parts gives
the explicit finite local term

\[
\frac{\epsilon_{\dot a\dot b}}{3(16\pi^2)}
(s_0^T\widehat C\Gamma^{[MNr]}s_0)
(\hat p-\hat q)_r
\tag{10}
\]

for the ordered chain before its \(-ig^2\) colour factor.
Its other finite terms are the full shifted cubic numerator divided
by \(\Delta\) and the logarithmic simplex integral.
They are all included in (9); (10) alone is not the complete source
amplitude.

## 4. Exact nonzero checks with all vector indices retained

First take \(q=-p\), with \(p^2>0\).
Equation (9) integrates exactly:

\[
\begin{aligned}
&\Gamma^{(1)}
\left[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b};
\widehat V_M^C(p),\widehat V_N^D(-p)
\right]\\
&=-\frac{ig^2}{16\pi^2}\,
\epsilon_{\dot a\dot b}
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right)
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat p_r\\
&\quad\times
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{11}
\]

In the ordered kernel, the finite cubic, logarithmic and explicit
positive-\(\epsilon\) pieces are respectively
\(1/6,1/6,2/3\), and sum to \(1\).
The independent
[ordered-triangle calculation](ordered_triangle_review.py)
derives the same exact all-\(\epsilon\) coefficient with the
opposite plus-routing sign.

The next-loop application needs the first external momentum barred,
\(\hat p=0\). Equation (9) then gives

\[
\begin{aligned}
&\Gamma^{(1)}
\left[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b};
\widehat V_M^C(\bar p),\widehat V_N^D(q)
\right]\\
&=\frac{2ig^2}{16\pi^2}\,
\epsilon_{\dot a\dot b}
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right)
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat q_r\\
&\quad\times
e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon\Gamma(1+\epsilon)
\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
\frac{x_0[(1-x_0)p^2+x_2p\!\cdot q]}
     {\Delta^{1+\epsilon}}\,dx_0\,dx_2 .
\end{aligned}
\tag{12}
\]

This remaining-graph kinematics does not make the finite triangle
zero. For \(p^2=q^2>0\) and \(p\!\cdot q=0\), parameter interchange
gives the exact integral

\[
\int_{\substack{x_0,x_2\geq0\\x_0+x_2\leq1}}
\frac{x_0(1-x_0)}
     {x_0(1-x_0)+x_2(1-x_2)}
\,dx_0\,dx_2=\frac14.
\tag{13}
\]

The complete finite coefficient is therefore

\[
\boxed{
\frac{ig^2}{32\pi^2}\,
\epsilon_{\dot a\dot b}
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right)
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat q_r .
}
\tag{14}
\]

Neither hatted vector index has been selected.
Equations (11) and (14) are nonzero tensor checks of the unrestricted
kernel (9), not replacements for it.

## 5. The next open sewing and the remaining matching problem

Sew the second vector in (12) to the original gaugino-vector vertex
and the third original barred-gaugino source factor. The hatted
part of that propagator gives an open rank-two spinor row.
Varying the first hatted vector gives the distinct open row
\(\Xi^TC_d\hat\gamma_M\Lambda\).
After the hatted Gaussian contracts the two loop momenta, the
possible original tensor is

\[
\sum_{m,n,r}
(s_0^T\widehat C\Gamma^{[mnr]}s_0)
(s_0^T\widehat C\Gamma_{[nr]})_u
(s_0^T\widehat C\Gamma_m)_v.
\tag{15}
\]

The output hatted spinor indices \(u,v\) remain open.
The complete tensor (15) is nonzero.
Its metric contraction has two lines between the rank-three and
rank-two factors and one between the rank-three and rank-one
factors. There is no self-contraction of an antisymmetric blade.

The fixed-source identities
\(s_0^T\widehat C\Gamma_m s_0=0\) and
\(s_0^T\widehat C\Gamma_{[nr]}s_0=0\)
do not set either open row in (15) to zero.
Prematurely closing a remaining output with \(s_0\) erases this
nonzero tensor. An exploratory all-zero source-path argument that
made that replacement is invalid as an open-counterterm matching
proof and is not included among the validated results.

The exact nonzero kernel (12) must now be used together with the
overlapping proper ordinary source pole in
[Stage 29](../stage29/source_pole.md).
For example, the outer ultraviolet expansion of its scalar
integral has a parameter boundary containing
\(x_0(1-x_0)/[x_2(1-x_2)]\).
Expanding the finite inner amplitude only at \(\epsilon=0\) before
that remaining integration is therefore insufficient.
The all-\(\epsilon\) kernel (9) retains the required information.

This calculation supplies a concrete missing ordinary source
amplitude. It does not claim that the complete two-loop open
source/partner difference is zero, that the next sewing has been
renormalized, or that the physical current normalization is fixed.

[q2_pair_triangle_finite.py](q2_pair_triangle_finite.py) has 43 exact
checks. It records all sixteen original Wick/colour attachments,
the exhaustive original species census, the complete four-tensor
cubic numerator, the exact parameter integration by parts, both
nonzero checks, and every entry of (15) in an independent
three-hatted-direction realization with arbitrary symbolic
commuting spinor coordinates.
