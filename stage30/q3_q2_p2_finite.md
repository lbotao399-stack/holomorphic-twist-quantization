# Independent finite evaluation of the original two-loop p² coefficient

## Result and precise scope

At the assigned nonexceptional barred momenta
\(\hat p=\hat r=0\), \(p^2=r^2=(p+r)^2=s>0\), the supplied original
source kernel plus its proper overlapping source counterterm gives

\[
\boxed{
s\left[
\frac1{24\epsilon^2}-\frac{11}{288\epsilon}
-\frac{497}{1728}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
+\frac{31}{144}\log\frac{s}{\mu^2}
-\frac1{24}\log^2\frac{s}{\mu^2}
\right].}
\]

The common factor is \(g^3/(16\pi^2)^2\), with the same unreduced
colour/dotted bracket and open rank-three/rank-two hatted tensor as in
`q3_q2_source_cograph.md`. The external hatted vector and gaugino indices
remain open. The displayed poles precede the final overall source
subtraction. This is an independently evaluated ordinary-source sector
at the stated momenta; it is not a complete \(Q_2\) recovery or a
full-momentum source identity.

The \(p^2\) part before adding the mixed numerator is

\[
\boxed{
\frac1{24\epsilon^2}-\frac7{144\epsilon}
-\frac{295}{864}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{6\sqrt3}
+\frac{17}{72}\log\frac{s}{\mu^2}
-\frac1{24}\log^2\frac{s}{\mu^2}.}
\]

## Original continued parameter integral

The earlier independent outer Gaussian calculation gives the following
\(p^2\) coefficient, with overall minus sign:

\[
-e^{2\gamma_E\epsilon}\mu^{4\epsilon}\Gamma(2\epsilon)
\int_0^1db\int_0^1dt
\int_{y,z\geq0,\ y+z\leq1}dy\,dz\,
t(1-b)\left[\frac{1-t}{b}+t(1-z)\right]
z^\epsilon[b(1-b)]^{-\epsilon}D^{-2\epsilon},
\]

where the original scalar denominator at these momenta is

\[
D=s\left[y(1-y)+z(1-z)t^2-yzt+\frac{zt(1-t)}b\right].
\]

The open Gaussian has already supplied its two-index hatted metric. No
trace of that open metric into \(-2\epsilon\) is taken.

### The singular endpoint is integrated before expansion

Write \(D=A_0+B_0/b\), with \(B_0=zt(1-t)s\). The term carrying
\((1-t)/b\) contains

\[
\int_0^1db\,b^{-1-\epsilon}(1-b)^{1-\epsilon}
(A_0+B_0/b)^{-2\epsilon}
=B_0^{-2\epsilon}\mathrm B(\epsilon,2-\epsilon)
{}_2F_1(2\epsilon,\epsilon;2;-A_0/B_0).
\]

Equivalently, the integrand on the left is
\(b^{\epsilon-1}(1-b)^{1-\epsilon}
B_0^{-2\epsilon}(1+A_0b/B_0)^{-2\epsilon}\).
The latter form displays the original endpoint directly.

For every positive integer \(n\), the coefficient of
\((-A_0/B_0)^n\) in this hypergeometric function starts with
\(2\epsilon^2/[n^2(n+1)]\). Consequently its nonconstant part,
after multiplication by the beta function, contributes

\[
2\epsilon\left[
\operatorname{Li}_2(-u)+(1+1/u)\log(1+u)-1
\right],\qquad u=A_0/B_0,
\]

to the required parameter expansion. The constant hypergeometric term
can be integrated exactly over all remaining parameters:

\[
s^{-2\epsilon}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)}{2-\epsilon}
\frac{\Gamma(2-2\epsilon)^2}{\Gamma(4-4\epsilon)}.
\]

This retains the endpoint pole and the terms required when it multiplies
the overall \(\Gamma(2\epsilon)\). The remaining hypergeometric
piece has logarithmic growth at the other boundaries; its weights make
the finite integral convergent.

## Independent finite-remainder reduction

The finite combination to evaluate is the regular denominator logarithm
minus the preceding hypergeometric remainder. Set \(s=1\) for this
dimensionless integral; the scale dependence is restored exactly below.
Change variables to \(w=zt\), \(h=1-t\). The domain becomes

\[
0\leq y\leq1,\quad0\leq w\leq1-y,\quad
0\leq h\leq\frac{1-y-w}{1-y},
\]

and the denominator is

\[
D=\Delta+\frac{wh(1-b)}b,
\qquad \Delta=w(1-w)+y(1-y)-wy.
\]

Use \(x=wh/\Delta\) only within the following scalar integrals.
The original regular \(b\) integral is

\[
\int_0^1(1-b)\log\left(\Delta+\frac{wh(1-b)}b\right)db
=\frac{\log\Delta}{2}
+\frac12\left[1-\frac1{(1-x)^2}\right]\log x
-\frac{x}{2(1-x)}.
\]

Denote this explicit function by \(L(x)\) in this paragraph and write

\[
H(x)=\operatorname{Li}_2(1-1/x)-\frac{\log x}{1-x}-1.
\]

The complete remaining integrand is
\((1-w-h)L(wh/\Delta)-hH(wh/\Delta)\).
Two direct derivatives perform its entire \(h\) integration:

\[
\begin{aligned}
\frac{d}{dx}\left[
\frac{x\log\Delta}{2}-\frac{x^2\log x}{2(1-x)}
\right]&=L(x),\\
\frac{d}{dx}\left[
\frac{x^2H(x)}2+\frac{x^2\log(\Delta x)}4+\frac{x^2}8
\right]&=x[L(x)+H(x)].
\end{aligned}
\]

Both primitives vanish at the lower endpoint. For the second, this follows
directly from
\(\operatorname{Li}_2(1-1/x)=-\operatorname{Li}_2(1-x)
-\tfrac12\log^2x\).

Next set \(w=(1-y)v\). The upper value of \(h\) is \(1-v\).
Averaging the scalar integrand under \(v\leftrightarrow1-v\), put
\(T=v(1-v)\). The remaining \(y\) integrals are precisely

\[
\begin{aligned}
&\frac14\int_0^1dy\,(1-y)\Bigg\{
\frac{2T[T+(1-T)y]}{1-T}
\log\bigl((1-y)[T+(1-T)y]\bigr)\\
&\qquad+
\left[\frac{1-2T}{2}-\frac{2T^2}{1-T}\right]
\log\bigl((1-y)T\bigr)
-(1-2T)\operatorname{Li}_2\left(-\frac{(1-T)y}{T}\right)
+\frac{3(1-2T)}4\Bigg\}.
\end{aligned}
\]

The logarithmic integrals are elementary. Integrating the dilogarithm
by parts uses, for positive \(k\),

\[
\begin{aligned}
\int_0^1(1-y)\operatorname{Li}_2(-ky)dy
={}&\frac12\operatorname{Li}_2(-k)
+\left(\frac34+\frac1k+\frac1{4k^2}\right)\log(1+k)
-\frac78-\frac1{4k}.
\end{aligned}
\]

The result, without any numerical fitting, is

\[
\begin{aligned}
\int_0^1dv\Bigg\{&
\frac{(1-2T)\operatorname{Li}_2(1-T)}8
+\frac{(1-2T)\log^2T}{16}\\
&+\left[-\frac T{24}+\frac5{16}
+\frac1{48(1-T)^2}-\frac1{12(1-T)^3}\right]\log T\\
&-\frac{65T}{144}+\frac{37}{96}
-\frac1{48(1-T)}-\frac1{12(1-T)^2}\Bigg\}.
\end{aligned}
\]

### Exact last integral

Integration by parts and beta-function derivatives give

\[
\begin{aligned}
\int_0^1(1-2T)\operatorname{Li}_2(1-T)\,dv
&=\frac{\pi^2}{9}-\frac8{27},\\
\int_0^1(1-2T)\log^2T\,dv
&=\frac{160}{27}-\frac{2\pi^2}{9},\\
\int_0^1\log T\,dv&=-2,\qquad
\int_0^1T\log T\,dv=-\frac5{18},\\
\int_0^1\frac{dv}{1-T}&=\frac{2\pi}{3\sqrt3},\\
\int_0^1\frac{dv}{(1-T)^2}&=\frac23+\frac{4\pi}{9\sqrt3},\\
\int_0^1\frac{\log T}{1-T}\,dv
&=-\frac4{\sqrt3}\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3}).
\end{aligned}
\]

The final line follows from the two roots of \(1-v+v^2\) and
\(\int_0^1v^n\log v\,dv=-1/(n+1)^2\). The other two logarithmic
denominators reduce without new transcendental integrals:

\[
\begin{aligned}
\int_0^1\frac{\log T}{(1-T)^2}\,dv
&=\frac23\int_0^1\frac{\log T}{1-T}\,dv
-\int_0^1\frac{dv}{1-T},\\
\int_0^1\frac{\log T}{(1-T)^3}\,dv
&=\frac23\int_0^1\frac{\log T}{1-T}\,dv
-\frac56\int_0^1\frac{dv}{1-T}
-\frac12\int_0^1\frac{dv}{(1-T)^2}.
\end{aligned}
\]

Their exact rational primitives are verified in the executable. Substitution
into the full last integral gives

\[
\boxed{\frac1{432}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{6\sqrt3}.}
\]

## Endpoint, bare graph, and proper counterterm

The endpoint's normalized gamma product has coefficients

\[
\frac1{24\epsilon^2}
+\frac1\epsilon\left(\frac{23}{144}-\frac1{12}\log\frac{s}{\mu^2}\right)
+\frac{517}{864}-\frac{23}{72}\log\frac{s}{\mu^2}
+\frac1{12}\log^2\frac{s}{\mu^2}-\frac{\pi^2}{144}.
\]

The regular parameter norm is \(1/18\); the integrated parameter
logarithm \(\log z-\log b-\log(1-b)\) has coefficient
\(1/108\). Including the finite remainder and the original overall
minus sign, the bare \(p^2\) scalar is therefore

\[
\begin{aligned}
&-\frac1{24\epsilon^2}
+\frac1\epsilon\left(-\frac3{16}+\frac1{12}\log\frac{s}{\mu^2}\right)
-\frac{173}{288}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{6\sqrt3}\\
&\qquad+\frac38\log\frac{s}{\mu^2}
-\frac1{12}\log^2\frac{s}{\mu^2}+\frac{\pi^2}{144}.
\end{aligned}
\]

The independently checked original source cograph, with its positive
\(1/2\) factor, gives

\[
\frac1{12\epsilon^2}
+\frac1\epsilon\left(\frac5{36}-\frac1{12}\log\frac{s}{\mu^2}\right)
+\frac7{27}-\frac5{36}\log\frac{s}{\mu^2}
+\frac1{24}\log^2\frac{s}{\mu^2}-\frac{\pi^2}{144}.
\]

Their sum is the boxed prepared \(p^2\) expression. Its nonlocal
simple pole cancels exactly. The separately evaluated mixed coefficient
in `q3_q2_outer_integral.md` contributes, because \(p\cdot r=-s/2\),

\[
\frac{s}{2}\left[
\frac1{48\epsilon}+\frac{31}{288}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac1{24}\log\frac{s}{\mu^2}\right].
\]

This yields the full boxed symmetric coefficient at the start.

## Reproduction

```bash
python stage30/q3_q2_p2_finite.py --check
```

The audit imports no calculation from the two-loop author's module. It
checks exact derivatives and endpoints, the first twelve independent
hypergeometric coefficients, the original change of integration
variables, the complete gamma expansion with both scale factors, and
the finite forest combination. Supplementary direct quadratures of
three original \(b\) integrals, two original \(h\) integrals, and the
final integral have residuals below \(10^{-65}\). These residual bounds
verify the analytic formulas; they do not replace any coefficient by a
numerical estimate.
