# Independent outer integration of the open two-loop mixed coefficient

For the supplied original inner kernel, the coefficient of `p dot r`
after the outer Gaussian shift has the following pole and finite
coefficients at the nonexceptional symmetric configuration
`p^2=r^2=(p+r)^2=s>0`:

\[
\boxed{
-\frac{\delta_{\widehat R\widehat T}\,p\cdot r}{(16\pi^2)^2}
\left[
\frac1{48\epsilon}+\frac{31}{288}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac1{24}\log\frac{s}{\mu^2}
\right].}
\tag{1}
\]

The original remaining spinor tensor multiplies (1). Its hatted
indices have not been traced or replaced by a dimension factor.
`Li_2` denotes the dilogarithm, defined by the analytic continuation
of `sum_{n>=1} z^n/n^2`.

Equation (1) is **only the coefficient of `p dot r` after the outer
shift**. The original `b p dot q` numerator also contributes to the
`p^2` coefficient under that shift. That part, the other `p^2`
numerator, and its overlapping proper-source subtraction remain
separate calculations. Equation (1) is not the complete physical
two-loop form factor or a recovered charge.

## 1. Input and exact outer Gaussian

The original ordered inner kernel supplied for this independent
calculation is

\[
-\frac{2\Gamma(1+\epsilon)}{16\pi^2}
\int_0^1db\int_0^{1-b}da\,
a\bigl[(1-a)p^2+b\,p\cdot q\bigr]
\bigl[a(1-a)p^2+b(1-b)q^2+2ab\,p\cdot q\bigr]^{-1-\epsilon}
S_{MNR}\hat q_R.
\tag{2}
\]

It is sewn with the original factor
`hat q_T/[q^2(q-r)^2]`. The assigned external kinematics have
`hat p=hat r=0`; the two hatted output indices remain open.

Set `a=(1-b)t`, with `0<=t<=1`. The original quadratic denominator is
exactly

\[
b(1-b)\left[(q+tp)^2+\frac{t(1-t)}b p^2\right].
\tag{3}
\]

Combine the three denominators with weights `1-y-z,y,z`, where
`y,z>=0` and `y+z<=1`. The exact outer shift is

\[
q=\ell+yr-ztp.
\]

The shifted scalar denominator is

\[
y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
+\frac{zt(1-t)}b p^2.
\tag{4}
\]

The numerator linear in `ell` integrates to zero. The two open hatted
momenta give the Gaussian tensor

\[
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{\hat\ell_R\hat\ell_T}
{(\ell^2+\text{expression (4)})^{3+\epsilon}}
=\frac{\delta_{\widehat R\widehat T}}
       {2(4\pi)^{2-\epsilon}}
\frac{\Gamma(2\epsilon)}{\Gamma(3+\epsilon)}
\bigl[\text{expression (4)}\bigr]^{-2\epsilon}.
\tag{5}
\]

In particular, (5) contains no factor `-2epsilon`: the two tensor
indices are open. With the normalized loop measure used in the
preceding packets, the complete supplied kernel becomes

\[
\begin{aligned}
&-\frac{e^{2\gamma_{\rm E}\epsilon}\mu^{4\epsilon}
          \Gamma(2\epsilon)}{(16\pi^2)^2}
\delta_{\widehat R\widehat T}S_{MNR}
\int_0^1db\int_0^1dt
\int_0^1dy\int_0^{1-y}dz\,
\frac{(1-b)t}{b}\,[b(1-b)]^{-\epsilon}z^\epsilon\\
&\qquad\times
\left[
\bigl(1-(1-b)t-bzt\bigr)p^2+b y\,p\cdot r
\right]\bigl[\text{expression (4)}\bigr]^{-2\epsilon}.
\end{aligned}
\tag{6}
\]

Equation (6) is an exact all-`epsilon` Gaussian representation of
the supplied kernel. Only its `p dot r` coefficient is integrated
through the finite term below.

## 2. Convergent mixed coefficient and logarithmic integral

The mixed coefficient has parameter weight

\[
(1-b)t y\,[b(1-b)]^{-\epsilon}z^\epsilon
\bigl[\text{expression (4)}\bigr]^{-2\epsilon}.
\]

Its value at `epsilon=0` is

\[
\int_0^1(1-b)\,db
\int_0^1t\,dt
\int_0^1dy\int_0^{1-y}y\,dz=\frac1{24}.
\tag{7}
\]

The independent parameter-logarithm contribution is

\[
\int db\,dt\,dy\,dz\,(1-b)t y
\bigl[\log z-\log b-\log(1-b)\bigr]=\frac1{144}.
\tag{8}
\]

Define the remaining logarithmic integral at this point by

\[
J=\int db\,dt\,dy\,dz\,(1-b)t y
\log\frac{\text{expression (4)}}{\mu^2}.
\tag{9}
\]

The pole and finite coefficient before the overall minus sign in
(6) are therefore

\[
\frac1{48\epsilon}+\frac1{288}-J.
\tag{10}
\]

Both (7) and (9) are convergent. No proper-pole residue is silently
identified with this finite logarithmic integral.

## 3. Exact reduction to two parameters

Set `w=z t`. At fixed `y,w`, the remaining `t` range is
`w/(1-y)<=t<=1`. The denominator (4) becomes

\[
w(1-w)p^2+y(1-y)r^2+2wy\,p\cdot r
+w(1-t)\frac{1-b}{b}p^2.
\]

For the next two displayed equations, write

\[
\Delta=w(1-w)p^2+y(1-y)r^2+2wy\,p\cdot r,
\qquad
Z=\frac{w(1-y-w)}{1-y}p^2.
\]

The exact elementary integration is

\[
\int_0^1db\,(1-b)\int_0^1dv\,
\log\left(\Delta+Zv\frac{1-b}{b}\right)
=\frac{\Delta\log\Delta-Z\log Z}{2(\Delta-Z)}.
\tag{11}
\]

It follows that

\[
\boxed{
J=\int_0^1dy\int_0^{1-y}dw\,
\frac{y(1-y-w)}{2(1-y)}
\left[
\log\frac{\Delta}{\mu^2}
+\frac{Z}{\Delta-Z}\log\frac{\Delta}{Z}
\right].}
\tag{12}
\]

The denominator difference has the exact positive form

\[
\Delta-Z=\frac{y}{1-y}
\bigl[wp+(1-y)r\bigr]^2.
\]

Equation (11) was derived by integrating the linear logarithm in
`v` and then its polynomial primitive in `b`. An independent
one-dimensional quadrature of that primitive checks the result.

## 4. Symmetric configuration and exact dilogarithm

At `p^2=r^2=(p+r)^2=s>0`, take `w=(1-y)t`. The denominator and bound
become

\[
\Delta=s(1-y)\bigl[y+(1-y)t(1-t)\bigr],
\qquad Z=s(1-y)t(1-t).
\]

After integrating `y`, equation (12) is

\[
\begin{aligned}
J={}&\frac1{24}\log\frac{s}{\mu^2}
+\frac14\int_0^1dt\Bigg[
\frac16\log[t(1-t)]
-\frac{\log[t(1-t)]}{6[1-t(1-t)]^3}
-\frac1{36}\\
&\hspace{42mm}
-\frac1{12[1-t(1-t)]}
-\frac1{6[1-t(1-t)]^2}
\Bigg].
\end{aligned}
\tag{13}
\]

The integrand in brackets tends to `-5/18` at either endpoint.
The remaining reduction follows from the exact rational derivative

\[
\frac{d}{dt}
\frac{(2t-1)t(1-t)\{1+3[1-t(1-t)]\}}
     {6[1-t(1-t)]^2}
=\frac1{[1-t(1-t)]^3}
-\frac2{3[1-t(1-t)]}-1.
\tag{14}
\]

The product of the rational function in (14) with `log[t(1-t)]`
vanishes at both endpoints. Integration by parts gives

\[
\begin{aligned}
\int_0^1\frac{\log[t(1-t)]}{[1-t(1-t)]^3}\,dt
={}&\frac23\int_0^1
\frac{\log[t(1-t)]}{1-t(1-t)}\,dt
-\frac13-\frac{7\pi}{9\sqrt3}.
\end{aligned}
\tag{15}
\]

The two rational integrals used here are

\[
\int_0^1\frac{dt}{1-t+t^2}=\frac{2\pi}{3\sqrt3},
\qquad
\int_0^1\frac{dt}{(1-t+t^2)^2}
=\frac23+\frac{4\pi}{9\sqrt3}.
\tag{16}
\]

Factorizing `1-t+t^2` with roots `e^(i pi/3)` and `e^(-i pi/3)`
and integrating the dilogarithm series yields

\[
\int_0^1\frac{\log[t(1-t)]}{1-t+t^2}\,dt
=-\frac4{\sqrt3}\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3}).
\tag{17}
\]

Combining (13)–(17) gives

\[
\boxed{
J=\frac1{24}\log\frac{s}{\mu^2}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac5{48}.}
\tag{18}
\]

Equations (10) and (18) prove (1), with the original minus sign
from the supplied inner kernel unchanged.

## Replay and boundary

`python stage30/q3_q2_outer_integral.py --check`

The certificate imports no result from the author's new integration
packet. Its 29 checks include exact Gaussian Gamma factors, all
parameter changes, the elementary logarithmic reduction, the rational
integration-by-parts identity and its boundary terms, and two
independent quadratures with residual bounds below `10^(-65)`.

The remaining `p^2` sector in (6) includes both
`1-(1-b)t` and `-bzt`. Its proper-source subtraction and the other
physical Ward terms are required before the entire finite two-loop
form factor can be assessed. No Ward cancellation was used to choose
the value or sign in (1).
