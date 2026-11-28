# Exact nested dimensional forests through three loops and at arbitrary loop order

This calculation supplies an evaluated family of nested dimensional integrals
and their complete proper ultraviolet subtractions. Its numerator is a
passive open Clifford tensor: it is not an enumeration of supersymmetric
Yang–Mills graphs. In particular the three-loop numbers below are not a
claim to have calculated the complete physical \(Q_3\).

The family extends the nested two-loop control in
[Stage 28](../stage28/two_loop_masters.md). All proper subtractions are made
before the terminal Clifford sewing. A product of state bilinears on two
different fermion chains is a different tensor and is never substituted by
the same-chain identity used here.

## 1. Exact dimensionally regulated integral

Keep the repository measure in every loop,

\[
\int_k=
\left(\frac{e^{\gamma_{\mathrm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{\,4-2\epsilon}k}{(2\pi)^{4-2\epsilon}},
\qquad p^2>0.
\]

For \(n\geq1\), the scalar coefficient \(B_n\) is defined by the complete
denominator family

\[
\frac{B_n}{(16\pi^2)^n}
=\int_{k_1}\cdots\int_{k_n}
\prod_{j=1}^n\frac{1}{k_j^2(k_j-k_{j+1})^2},
\qquad k_{n+1}=p.
\tag{1}
\]

Only in this note, \(L=\log(p^2/\mu^2)\). Integrating \(k_1\), then
\(k_2\), and continuing in this order gives a one-loop bubble with
propagator powers \(1+(j-1)\epsilon,1\) at step \(j\). Therefore

\[
B_n=e^{n\gamma_{\mathrm E}\epsilon-n\epsilon L}
\prod_{j=1}^n
\frac{\Gamma(j\epsilon)\Gamma(1-j\epsilon)\Gamma(1-\epsilon)}
{\Gamma(1+(j-1)\epsilon)\Gamma(2-(j+1)\epsilon)}.
\tag{2}
\]

Every factor in (2) is obtained from the ordinary dimensionally regulated
massless bubble. Using \(\Gamma(1+z)=z\Gamma(z)\) makes the product telescope:

\[
\boxed{
B_n=
\frac{e^{n\gamma_{\mathrm E}\epsilon-n\epsilon L}
\Gamma(1+n\epsilon)\Gamma(1-\epsilon)^{n+1}}
{n!\epsilon^n\Gamma(1-(n+1)\epsilon)
 \displaystyle\prod_{j=2}^{n+1}(1-j\epsilon)}.}
\tag{3}
\]

This is an identity of meromorphic dimensional integrals. It is not an
asymptotic fit to a finite list of loop orders. Its leading pole is
\(1/(n!\epsilon^n)\).

The exact formal expansion needed by the implementation follows from

\[
\begin{aligned}
\log\bigl(n!\epsilon^n B_n\bigr)
={}&\left[\frac{n(n+3)}2-nL\right]\epsilon\\
&+\sum_{k=2}^{\infty}\frac{\epsilon^k}{k}
\left[
\sum_{j=2}^{n+1}j^k
+\zeta(k)\bigl((-n)^k+n+1-(n+1)^k\bigr)
\right].
\end{aligned}
\tag{4}
\]

To obtain any specified coefficient only finitely many terms of (4) are
needed. Euler's constant cancels with the measure exactly.

## 2. All proper subtractions

The proper divergent subgraphs of (1) are the initial nested blocks
\((k_1,\ldots,k_j)\), \(1\leq j<n\). Each has logarithmic ultraviolet
degree. A connected block beginning with \(k_j\), \(j>1\), has an
additional boundary propagator and ultraviolet degree \(-2\). Thus it is
not an extra divergent subgraph. At nonzero \(p^2\) the neighborhood of
\(\epsilon=0\) has no massless infrared poles.

Write \(P_n\) for the sum before the overall subtraction and \(C_n\)
for its minimal-subtraction counterterm. The latter consists only of the
negative powers of \(\epsilon\), with their signs reversed. Contracting
the maximal proper divergent subgraph in each nested forest gives

\[
\boxed{
P_n=B_n+\sum_{j=1}^{n-1}C_jB_{n-j},
\qquad
C_n=-\sum_{r=1}^{n}\frac{[\epsilon^{-r}]P_n}{\epsilon^r}.}
\tag{5}
\]

Here \([\epsilon^{-r}]P_n\) means the coefficient of
\(\epsilon^{-r}\). Every nested forest is included once because the
counterterm \(C_j\) already contains all proper forests internal to that
subgraph. Formula (5), with the evaluated input (3), determines this
family at every loop order without an unknown integral.

The counterterm coefficient multiplying a pole of order \(j\) consumes
positive powers through \(\epsilon^j\) in the remaining graph when its
finite part is computed. The program retains these coefficients; it
does not reinsert only the four-dimensional finite value of a lower graph.

The first three complete prepared scalar expressions are

\[
\begin{aligned}
P_1={}&\frac1\epsilon+2-L+\text{terms of positive epsilon degree},\\
P_2={}&-\frac1{2\epsilon^2}+\frac1{2\epsilon}
+\frac{L^2}{2}-3L+\frac{11}{2}
+\text{terms of positive epsilon degree},\\
P_3={}&\frac1{6\epsilon^3}-\frac1{2\epsilon^2}+\frac2{3\epsilon}
-\frac{L^3}{6}+2L^2-\frac{19L}{2}+17-\frac23\zeta(3)
+\text{terms of positive epsilon degree}.
\end{aligned}
\tag{6}
\]

In particular all the poles displayed in (6) are local. The executable
also gives every counterterm through six loops and checks their
independence of \(L\). No closed formula for those counterterms inferred
only from the six-loop data is being asserted.

## 3. Exact three-loop evanescent finite terms

Attach an open antisymmetric word
\(\Gamma^{[m_1\cdots m_r]}\) at the innermost source, inside every
initial-prefix subgraph. Place its sewing partner in the full outer graph,
outside every proper prefix. In this family the
scalar subgraphs multiply the first word without contracting its indices.
Consequently (5) is applied to the complete open tensor. Only after these
proper subtractions sew it to
\(\Gamma_{[m_1\cdots m_r]}\) on the same fermion chain.

With the original negative Clifford metric,

\[
\Gamma^{[m_1\cdots m_r]}\Gamma_{[m_1\cdots m_r]}
=(-1)^{r(r+1)/2}\prod_{j=0}^{r-1}(-2\epsilon-j).
\tag{7}
\]

Its finite coefficient after the final overall minimal subtraction is
the coefficient of \(\epsilon^0\) in the product of (7) and \(P_n\).
At rank two,

\[
\Gamma^{[mn]}\Gamma_{[mn]}=-2\epsilon-4\epsilon^2.
\]

Equations (6)–(7) then give the completely evaluated three-loop coefficient

\[
\begin{aligned}
&[\epsilon^0]
(-2\epsilon-4\epsilon^2)
\left(\frac1{6\epsilon^3}-\frac1{2\epsilon^2}
+\frac2{3\epsilon}\right)\\
&\hspace{20mm}=-\frac43+2=\boxed{\frac23}.
\end{aligned}
\tag{8}
\]

The physical loop measure restores the factor \((16\pi^2)^{-3}\).
The remaining overall poles before their subtraction are
\(-1/(3\epsilon^2)+1/(3\epsilon)\). At rank three the same-chain
Clifford factor is \(-4\epsilon-12\epsilon^2-8\epsilon^3\), giving

\[
-4\left(\frac23\right)
-12\left(-\frac12\right)
-8\left(\frac16\right)=\boxed{2}.
\tag{9}
\]

The rank-three result (9) is **not** the square of a rank-three
constant-spinor bilinear. The latter belongs to two distinct chains and
retains its continuation data, as in
[the original two-loop calculation](high_rank_kite.md).

If the entire scalar expression \(P_3\) were first minimally subtracted,
its finite remainder times (7) would instead have zero four-dimensional
limit. It would lose (8) and (9). Overall subtraction and evanescent
terminal sewing do not commute. Renormalizing the entire open amplitude
before adding an external sewing partner would define a different
source-normalization problem. Equations (8) and (9) use the specified
placement in the full graph, not a rule for arbitrary external sewing.

## 4. Verification and use

Run

```bash
python stage29/nested_forests.py --check
```

The independent comparator multiplies the individual bubble Gamma
functions, without using the telescoped formula or its exponential
recursion, through all coefficients required at three loops. Literal
finite-dimensional Clifford multiplication checks the antisymmetric-word
sewing independently. The two-loop prepared result is checked against
the previous Stage 28 calculation. Counterterm locality and the
noncommuting-subtraction control are separate checks.

The result is reusable when an actual source graph has this denominator
and this passive open-tensor structure. The original amplitude's
Majorana signs, vertex coefficients, colour tensor, source/partner
counterterms, and finite symmetry-restoring terms must still be supplied.
An arbitrary dimensional tensor graph cannot be replaced by (1), nor
can its open-tensor forest be inferred from its already-contracted scalar
integral.
