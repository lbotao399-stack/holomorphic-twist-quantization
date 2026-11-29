# Original one-Yukawa derivative outputs of the open completed pair

For the source

\[
\phi^i\bigl(\psi_+^j+i\sqrt2\bar F^{\ddagger j}\bigr),
\]

the finite local one-loop two-derivative output in the established
gaugeless source prescription is

\[
\boxed{
-\frac{i\sqrt2}{96\pi^2}
\left(y_{ijD}\bar\partial^2\phi^D
+\bar y^{ijD}\bar\partial^2\bar\phi_D\right).}
\tag{1}
\]

Here `bar-partial^2` contracts the four original barred derivative
directions. Both complete continued kernels are calculated below.
Their hatted poles and finite hatted remainders differ. No external
hatted momentum is set to zero.

The calculation uses the original weight `e^S`, the Majorana
propagator `-i slash(k) C_d^{-1}/k^2`, strict poles for the source and
its classical partner, and zero independent homogeneous finite source
and partner counterterms. The full momentum formulas below are for
the massless theory. The coefficient (1) is mass independent by
ultraviolet degree: a mass insertion lowers the possible external
derivative degree.

## 1. Original graphs and source-factor routing

The original Yukawa vertices are

\[
\frac12y_{ijk}\phi^i\Psi^{jT}C_d
\frac{1+\gamma_5}{2}\Psi^k,
\qquad
-\frac12\bar y^{ijk}\bar\phi_i\Psi_j^TC_d
\frac{1-\gamma_5}{2}\Psi_k.
\tag{2}
\]

The chirality matrices in (2) specify original field species; all
continued spinor entries remain in the propagators and in the open
ordinary-source output.

Take the external output momentum to be `p`. The original source
scalar factor carries `p-k`, and its original completed-fermion factor
carries `k`. The loop denominator is

\[
k^2(k-p)^2.
\tag{3}
\]

The corresponding differentiated source factors, if later inserted,
must retain these momenta. In the two-fermion classical partner, the
`psi_-` produced from the source scalar carries `p-k`, and the original
`psi_+` carries `k`.

| Original source and vertex | Labelled contractions |
| --- | ---: |
| `phi psi_+`, antiholomorphic Yukawa | 2 |
| `psi_- psi_+`, antiholomorphic Yukawa | 2 |
| `psi_- psi_+`, holomorphic Yukawa | 2 |
| `phi psi_+`, antiholomorphic scalar-derivative breaking | 2 |
| `phi psi_+`, holomorphic scalar-derivative breaking | 1 |

The ordinary `phi psi_+` source with one holomorphic Yukawa has no
scalar contraction. The original auxiliary vertices, the explicit
auxiliary-antifield source, and the auxiliary-antifield partner give no
one-particle-irreducible graph for this output. Their complete original
species pools are included in the certificate.

Each ordinary Yukawa retains its factor `1/2` and both Majorana
attachments. The two-fermion partner has the original ordered source
`psi_-^i psi_+^j`; its two Wick signs are `-1,+1`. They combine with
the transposed Yukawa matrix, rather than replacing the vertex by a
Dirac rule.

## 2. Ordinary source and classical partner

The already-used exact scalar bubble is

\[
B(p)=\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}.
\tag{4}
\]

The ordinary antiholomorphic source kernel is

\[
i\bar y^{ijD}
\int_k\frac{
s_+\bar{\slashed k}\,(1-\gamma_5)\Psi_D/2}
{k^2(k-p)^2}
=\frac{i}{2}\bar y^{ijD}
s_+\bar{\slashed p}\,\frac{1-\gamma_5}{2}\Psi_D\,B(p).
\tag{5}
\]

The original source row `s_+` is the `psi_+` row with its constant
hatted spinor factor. The exact vector bubble gives `p_M B(p)/2`.
The hatted numerator of (5) vanishes by the original chirality
matrices before integration, while its output spinor remains open.

The classical source partner is

\[
\begin{aligned}
Q_0\!\left[\phi^i
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right]
={}&-i\sqrt2\psi_-^i\psi_+^j
+2\psi_-^i\bar F^{\ddagger j}
-i\sqrt2\phi^i\bar W'^j.
\end{aligned}
\tag{6}
\]

The original additional one-hat constant-spinor word is exactly zero;
it is checked in the full continued matrices. The free contraction of
the last term in (6), at one antiholomorphic Yukawa, is independent of
external momentum. Its second momentum derivative is zero. The
massless tadpole itself is scaleless in DR.

The two literal Majorana contractions of the first term in (6) give
the symmetric integrated numerators

\[
\begin{aligned}
R^{(1)}(\psi_-^i\psi_+^j)\big|_{\bar y}
&=-\bar y^{ijD}\bar\phi_D
\int_k\frac{\bar k\cdot(\bar k-\bar p)}{k^2(k-p)^2},\\
R^{(1)}(\psi_-^i\psi_+^j)\big|_y
&=+y_{ijD}\phi^D
\int_k\frac{\hat k\cdot(\hat k-\hat p)}{k^2(k-p)^2}.
\end{aligned}
\tag{7}
\]

The executable retains the full uncontracted numerator, including its
antisymmetric barred tensor, and verifies that only its symmetric part
contracts with the exact bubble tensor. This is a tensor integration,
not a restriction of either original spinor.

## 3. Exact tensor integral and full Ward kernels

Feynman parametrization gives

\[
\boxed{
\int_k\frac{k_Mk_N}{k^2(k-p)^2}
=\left[
-\frac{p^2\delta_{MN}}{4(3-2\epsilon)}
+\frac{(2-\epsilon)p_Mp_N}{2(3-2\epsilon)}
\right]B(p).}
\tag{8}
\]

The two coefficients in (8) follow from the exact moments

\[
\begin{aligned}
\frac{\int_0^1x^{2-\epsilon}(1-x)^{-\epsilon}\,dx}
     {\int_0^1x^{-\epsilon}(1-x)^{-\epsilon}\,dx}
&=\frac{2-\epsilon}{2(3-2\epsilon)},\\
\frac{\Gamma(\epsilon-1)}{2\Gamma(\epsilon)}
\frac{\int_0^1x^{1-\epsilon}(1-x)^{1-\epsilon}\,dx}
     {\int_0^1x^{-\epsilon}(1-x)^{-\epsilon}\,dx}
&=-\frac1{4(3-2\epsilon)}.
\end{aligned}
\tag{9}
\]

Thus

\[
\begin{aligned}
R^{(1)}(\psi_-^i\psi_+^j)\big|_{\bar y}
&=\bar y^{ijD}
\frac{(3-\epsilon)\bar p^2+2\hat p^2}
     {2(3-2\epsilon)}B(p)\bar\phi_D,\\
R^{(1)}(\psi_-^i\psi_+^j)\big|_y
&=y_{ijD}
\frac{\epsilon\bar p^2+(2\epsilon-1)\hat p^2}
     {2(3-2\epsilon)}B(p)\phi^D.
\end{aligned}
\tag{10}
\]

The original derivative variation of (5), with
`Q_0 Psi(p)=-sqrt(2) slash(p) Xi barphi` in this channel and
`Xi_+=-1`, is

\[
-\frac{i\sqrt2}{2}\bar y^{ijD}\bar p^2 B(p)\bar\phi_D.
\tag{11}
\]

The `-R^{(1)}Q_0` term in recovery adds `+i sqrt(2)` times (10).
There is no direct bulk bracket producing a single scalar with two
derivatives at one Yukawa coupling. The resulting complete continued
Ward kernels are

\[
\boxed{
\begin{aligned}
\left.\text{ordinary source Ward sum}\right|_{\bar y,\,\partial^2}
&=i\sqrt2\bar y^{ijD}
\frac{\epsilon\bar p^2+2\hat p^2}{2(3-2\epsilon)}
B(p)\bar\phi_D,\\
\left.\text{ordinary source Ward sum}\right|_{y,\,\partial^2}
&=i\sqrt2 y_{ijD}
\frac{\epsilon\bar p^2+(2\epsilon-1)\hat p^2}
     {2(3-2\epsilon)}B(p)\phi^D.
\end{aligned}}
\tag{12}
\]

Equation (12) displays the ordinary continued Ward sum before its
explicit evanescent poles are subtracted; the recovered finite local
barred coefficient is (1). The full continued kernels remain available
for subsequent sewing.

## 4. Independent original action-breaking calculation

The relevant original action-breaking terms are

\[
\begin{aligned}
&-i\sqrt2y_{ijk}\phi^i(\hat\partial_m\bar\phi^j)
\Xi^TC_d\hat\gamma^m\frac{1+\gamma_5}{2}\Psi^k,\\
&-i\sqrt2\bar y^{ijk}\bar\phi_i(\hat\partial_m\bar\phi_j)
\Xi^TC_d\hat\gamma^m\frac{1+\gamma_5}{2}\Psi_k.
\end{aligned}
\tag{13}
\]

The original source-first breaking insertion has sign minus.
Together with the differentiated scalar momentum and the original
fermion propagator, it gives

\[
\begin{aligned}
y:\quad&
i\sqrt2 y_{ijD}\phi^D
\int_k\frac{\hat k\cdot(\hat k-\hat p)}{k^2(k-p)^2},\\
\bar y:\quad&
i\sqrt2\bar y^{ijD}\bar\phi_D
\int_k\frac{
\hat k\cdot(\hat k-\hat p)+\hat k\cdot\hat p}
{k^2(k-p)^2}\\
&=i\sqrt2\bar y^{ijD}\bar\phi_D
\int_k\frac{\hat k^2}{k^2(k-p)^2}.
\end{aligned}
\tag{14}
\]

In the antiholomorphic case, the first scalar attachment differentiates
the internal barred scalar and the second differentiates the external
one. They must both be retained. Equations (8) and (14) reproduce
(12) exactly, independently of the ordinary source/partner recovery
route. The original three-fermion breaking has no scalar contraction
with this source and does not contribute.

## 5. Poles and finite continued terms

The pole and finite coefficients of (12), with the field and Yukawa
factor suppressed only in these two lines, are respectively

\[
\begin{aligned}
\bar y:\quad
\frac{i\sqrt2}{16\pi^2}
\left[
\frac{\hat p^2}{3\epsilon}
+\frac{\bar p^2}{6}
+\hat p^2\left(\frac89-\frac13\log\frac{p^2}{\mu^2}\right)
\right],\\
y:\quad
\frac{i\sqrt2}{16\pi^2}
\left[
-\frac{\hat p^2}{6\epsilon}
+\frac{\bar p^2}{6}
+\hat p^2\left(\frac16\log\frac{p^2}{\mu^2}-\frac19\right)
\right].
\end{aligned}
\tag{15}
\]

The exact all-`epsilon` expressions are (12). Subtracting the full
hatted poles in (15) leaves the different displayed hatted finite
terms and the common barred coefficient `bar p^2/6`. Fourier
transformation of the latter gives (1).

## Replay and scope

`python stage30/q3_chiral_pair_derivative.py --check`

The certificate has nine original surviving matchings, four exact
full-spinor/hatted-state replays, 1104 checked entries, every original
momentum-index pair, both independent recovery routes, and the exact
Gamma-function ratios and Laurent coefficients. It covers this
two-derivative channel of the open completed pair. Its higher-coupling
scalar and mass polynomials and the general gauge-theory charges are
separate calculations.
