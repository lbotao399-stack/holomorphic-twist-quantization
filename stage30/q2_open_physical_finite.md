# Exact nonexceptional massless ordinary source coefficient

The original source is
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\), with outputs
\(\widehat V_M^D(p),\bar\lambda^C_{\dot c,u}(r)\).
The hatted vector index \(M\) and hatted spinor index \(u\) remain
open. This packet evaluates the pole and finite coefficient of the
original rank-three constant bilinear times the open rank-two row.
It includes the overlapping ordinary source counterterm.

The evaluated momenta satisfy

\[
\hat p=\hat r=0,\qquad
p^2=r^2=(p+r)^2=s>0,\qquad p\cdot r=-\frac{s}{2}.
\tag{1}
\]

These are specified nonexceptional external momenta. Internal hatted
momenta are integrated in \(4-2\epsilon\) dimensions, and neither
output index is closed with a constant spinor. The result is an
ordinary source coefficient at (1). It is not the full continued
finite source kernel for reinsertion and is not \(Q_2\).

## 1. Result with the original indices

The original vector propagator is
\(+\delta^{xy}g_{MN}/q^2\). With the original action and Majorana
conventions, the properly prepared source coefficient at (1) is

\[
\begin{aligned}
&\frac{g^3s}{(16\pi^2)^2}
\sum_{x,y}\Big[
\epsilon_{\dot a\dot b}\delta_{\dot e\dot c}
 (F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}\\
&\qquad-\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
 (F_{ADx}F_{Eyx}+F_{Ayx}F_{EDx})F_{BCy}\\
&\qquad+\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
 (F_{BDx}F_{Eyx}+F_{Byx}F_{EDx})F_{ACy}\Big]\\
&\quad\times
\sum_{n,r'}
(s_0^T\widehat C\Gamma^{[Mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u\\
&\quad\times\left[
\frac1{24\epsilon^2}-\frac{11}{288\epsilon}
-\frac{497}{1728}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
+\frac{31}{144}\log\frac{s}{\mu^2}
-\frac1{24}\log^2\frac{s}{\mu^2}
\right]+O(\epsilon).
\end{aligned}
\tag{2}
\]

Here \(\operatorname{Li}_2\) is the analytic continuation of
\(\sum_{n=1}^\infty z^n/n^2\). Subtracting the two displayed overall
local poles gives the finite ordinary source coefficient in strict
minimal subtraction. No additional finite source redefinition is
assigned in this calculation.

Before imposing the relation \(p\cdot r=-s/2\), the local pole of
this tensor at arbitrary barred external momenta is

\[
p^2\left[\frac1{24\epsilon^2}-\frac7{144\epsilon}\right]
-\frac{p\cdot r}{48\epsilon},
\tag{3}
\]

with the same explicit colour, dotted and open hatted factors in
(2). There is no \(r^2\) term in this ordinary source tensor pole.

## 2. Exact outer Gaussian before expansion

The full continued inner pair amplitude is
[q2_pair_triangle_finite.md, equation (9)](q2_pair_triangle_finite.md).
Its restriction to \(\hat p=0\), before the original colour and
Majorana attachment factors, is

\[
\begin{aligned}
&-\frac{2e^{\gamma_{\rm E}\epsilon}(\mu^2)^\epsilon
\Gamma(1+\epsilon)}{16\pi^2}
\epsilon_{\dot a\dot b}
(s_0^T\widehat C\Gamma^{[MNR]}s_0)\hat q_R\\
&\quad\times\int_0^1db\int_0^{1-b}da\,
\frac{a[(1-a)p^2+b\,p\cdot q]}
{[a(1-a)p^2+b(1-b)q^2+2ab\,p\cdot q]^{1+\epsilon}}.
\end{aligned}
\tag{4}
\]

Set \(a=(1-b)t\), combine the remaining denominators
\(q^2,(q-r)^2\) with the third denominator, and use simplex weights
\(1-y-z,y,z\). The shift is

\[
q=\ell+yr-ztp,\qquad
0<b,t<1,\quad y,z>0,\quad y+z<1.
\tag{5}
\]

The shifted denominator is

\[
y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
+\frac{zt(1-t)}b p^2.
\tag{6}
\]

The Gaussian with two open hatted momentum indices is

\[
\int\frac{d^{4-2\epsilon}\ell}{(2\pi)^{4-2\epsilon}}
\frac{\hat\ell_R\hat\ell_T}{(\ell^2+\text{(6)})^{3+\epsilon}}
=\frac{\hat g_{RT}}{2(4\pi)^{2-\epsilon}}
\frac{\Gamma(2\epsilon)}{\Gamma(3+\epsilon)}
[\text{(6)}]^{-2\epsilon}.
\tag{7}
\]

No factor \(-2\epsilon\) replaces \(\hat g_{RT}\). The original
spectator momentum is \(r-q\), its hatted numerator is
\(-\hat q_T\), and the final Clifford ordering is the one already
fixed in [q2_outer_source_pole.md](q2_outer_source_pole.md).
After those original attachment and ordering signs, the scalar
multiplying the explicit factors of (2), without \(s\), is exactly

\[
\begin{aligned}
&-e^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}
\Gamma(2\epsilon)
\int_0^1db\int_0^1dt\int_0^1dy\int_0^{1-y}dz\,
z^\epsilon[b(1-b)]^{-\epsilon}t(1-b)\\
&\qquad\times\left\{
\left[\frac{1-t}{b}+t(1-z)\right]p^2+y\,p\cdot r
\right\}[\text{(6)}]^{-2\epsilon}.
\end{aligned}
\tag{8}
\]

In particular the original \(b\,p\cdot q\) in (4) supplies both
\(by\,p\cdot r\) and \(-bzt\,p^2\) after (5). The latter is
included in the \(p^2\) coefficient of (8).

The scalar quadratic completion (5)–(6) remains valid for full
continued external momenta. Equation (8) additionally uses
\(\hat p=\hat r=0\) in its numerator. The other numerator terms
of the unrestricted inner equation (9), and the shifted hatted
numerators, must be restored before further divergent reinsertion.

## 3. The convergent mixed coefficient

The mixed parameter weight at \(\epsilon=0\) integrates to

\[
\int db\,dt\,dy\,dz\,t(1-b)y=\frac1{24},
\tag{9}
\]

and its parameter logarithms give

\[
\int db\,dt\,dy\,dz\,t(1-b)y
[\log z-\log b-\log(1-b)]=\frac1{144}.
\tag{10}
\]

The finite logarithmic integral at (1) is evaluated exactly:

\[
\begin{aligned}
&\int db\,dt\,dy\,dz\,t(1-b)y
\log\frac{\text{(6)}}{\mu^2}\\
&\qquad=\frac1{24}\log\frac{s}{\mu^2}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac5{48}.
\end{aligned}
\tag{11}
\]

One way to perform the integrations is \(w=zt\), followed by
\(w=(1-y)t\) after the first two integrations. The remaining
one-dimensional integral is

\[
\begin{aligned}
&\frac1{24}\log\frac{s}{\mu^2}
+\frac14\int_0^1dt\left\{
\frac{\log[t(1-t)]}{6}
-\frac{\log[t(1-t)]}{6[1-t(1-t)]^3}
-\frac1{36}\right.\\
&\left.\hspace{37mm}
-\frac1{12[1-t(1-t)]}
-\frac1{6[1-t(1-t)]^2}\right\}.
\end{aligned}
\tag{12}
\]

The exact integration-by-parts identities used below reduce (12)
to (11). Consequently the mixed scalar in (8) is

\[
-(p\cdot r)\left[
\frac1{48\epsilon}+\frac{31}{288}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
-\frac1{24}\log\frac{s}{\mu^2}
\right]+O(\epsilon).
\tag{13}
\]

The overlapping proper-source cograph has no \(p\cdot r\)
coefficient; its complete \(p^2\) contribution is retained next.

## 4. The original source subdivergence and its cograph

The \((1-t)/b\) part of (8) has a source subdivergence at
\(b=0\). Integrating this parameter before expanding gives

\[
\begin{aligned}
&[zt(1-t)p^2]^{-2\epsilon}
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)}{\Gamma(2)}\\
&\quad\times{}_2F_1\left(
2\epsilon,\epsilon;2;
-\frac{y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r}
{zt(1-t)p^2}\right).
\end{aligned}
\tag{14}
\]

For the regular \(t(1-z)\) part, replace
\(\Gamma(\epsilon)\Gamma(2-\epsilon)/\Gamma(2)\) by
\(\Gamma(1+\epsilon)\Gamma(2-\epsilon)/\Gamma(3)\)
and the second hypergeometric parameter by \(1+\epsilon\).

The term obtained by replacing the hypergeometric function in
(14) by \(1\) integrates completely:

\[
(p^2)^{-2\epsilon}
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)}{2-\epsilon}
\frac{\Gamma(2-2\epsilon)^2}{\Gamma(4-4\epsilon)}.
\tag{15}
\]

The regular part at zero \(\epsilon\) is \(1/18\). Equations
(8), (14) and (15) therefore give the bare \(p^2\) pole

\[
-p^2\left[
\frac1{24\epsilon^2}
+\frac{3/16-\log(p^2/\mu^2)/12}{\epsilon}
\right].
\tag{16}
\]

The source counterterm is the negative of
[Stage29/source_pole.md, equation (5)](../stage29/source_pole.md).
Its relevant original polynomial is

\[
-\frac{g^2}{4(16\pi^2)\epsilon}
\sum_xF_{aXx}F_{bYx}
\sum_{N,R}
\bigl[(s_0^T\widehat C\Gamma_{[NR]})_v
\bar\lambda^X_{\dot a,v}\bigr]
\bigl[(s_0^T\widehat C\Gamma^{[NR]})_w
\bar\lambda^Y_{\dot b,w}\bigr].
\tag{17}
\]

Differentiating the two ordered fermions in (17) supplies the
direct-minus-crossed pole vertex. There is no extra factor
\(1/2\). The explicit scalar \((4-2\epsilon)-4\) term is finite
in the original regular open Clifford basis and is absent from
the strict minimal-subtraction counterterm. That scalar term also
cannot give the required open rank-two row.

The original two-propagator Majorana chain is

\[
(-i\slashed k C_d^{-1})(C_d\gamma_M)
[-i(\slashed p-\slashed k)C_d^{-1}]^T
=\slashed k\gamma_M(\slashed k-\slashed p)C_d^{-1}.
\tag{18}
\]

Its complete continued matrix integral is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\slashed k\widehat\gamma_M(\slashed k-\slashed p)C_d^{-1}}
{k^2(k-p)^2}\\
&=-\frac2{16\pi^2}
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)^2}
{\Gamma(4-2\epsilon)}
[p^2\widehat\gamma_M-\hat p_M\slashed p]C_d^{-1}.
\end{aligned}
\tag{19}
\]

Thus the cograph's external-hat completion is retained explicitly.
At \(\hat p=0\), left multiplication by the internal source
rank-two row gives \(+2\epsilon_{\dot b\dot e}
(s_0^T\widehat C\Gamma^{[MNR]}s_0)\): the bubble coefficient
\(-2\) multiplies the original dotted \(\gamma_5^3=-1\).

There are twelve literal attachments: three graded source pairs,
two choices of external counterterm leg, and two original Majorana
orientations. For the pair \(a,b\), with remaining source factor
\(e\), the two external-leg sums are

\[
\begin{aligned}
&+\frac12\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
F_{aCx}F_{byx}F_{yDe},\\
&-\frac12\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
F_{ayx}F_{bCx}F_{yDe}.
\end{aligned}
\tag{20}
\]

The three ordered source pairs \((A,B;E),(A,E;B),(B,E;A)\)
carry signs \(+,-,+\). Their sum in (20) is exactly one half
the full bracket displayed in (2). The certificate proves this
universally using only antisymmetry and dummy-index relabelling;
it does not specialize the gauge group.

The complete counterterm cograph scalar is consequently

\[
\begin{aligned}
&+p^2e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)^2}
{2\epsilon\Gamma(4-2\epsilon)}\\
&=p^2\left[
\frac1{12\epsilon^2}
+\frac{5/36-\log(p^2/\mu^2)/12}{\epsilon}
+\frac7{27}-\frac5{36}\log\frac{p^2}{\mu^2}
+\frac1{24}\log^2\frac{p^2}{\mu^2}
-\frac{\zeta(2)}{24}\right]+O(\epsilon).
\end{aligned}
\tag{21}
\]

The nonlocal logarithmic poles cancel between (16) and (21).
Their sum is the \(p^2\) part of (3).

The other proper cycles are accounted for in the original graph
ledger: the two-vector pair triangle has zero pole, and the third
theta cycle leaves the original scaleless bridge. An external
gaugino which is an untouched source factor has a rank-zero open
row, so it does not contribute to this rank-three/open-two tensor.
The remaining ordinary two-gaugino/one-vector bubble is the exact
zero at arbitrary continued momenta. No whole ordinary source
amplitude is discarded on the basis of these statements.

## 5. Exact remaining finite \(p^2\) integral

The hypergeometric expansion used after (14) is

\[
\begin{aligned}
{}_2F_1(2\epsilon,\epsilon;2;-u)
=1+2\epsilon^2\left[
\operatorname{Li}_2(-u)
+\left(1+\frac1u\right)\log(1+u)-1
\right]+O(\epsilon^3).
\end{aligned}
\tag{22}
\]

The variable \(u\) here is exactly the positive ratio displayed
as the negative of the last argument in (14). This expansion
follows coefficient by coefficient from

\[
\frac{(2\epsilon)_n(\epsilon)_n}{(2)_n n!}
=\frac{2\epsilon^2}{n^2(n+1)}+O(\epsilon^3),
\qquad n\ge1.
\tag{23}
\]

The \(\Gamma(\epsilon)\) endpoint in (14) makes (22) contribute
to the finite two-loop coefficient. It cannot be dropped merely
because the hypergeometric difference starts at
\(\epsilon^2\).

For reproducibility, the regular logarithm and this singular
remainder can be integrated together. After \(w=zt\), the
denominator is

\[
w(1-w)p^2+y(1-y)r^2+2wy\,p\cdot r
+w(1-t)\frac{1-b}{b}p^2.
\tag{24}
\]

The integration in \(b\) and then \(t\), followed by
\(w=(1-y)t\), uses the following exact primitive identities.
Here \(x\) is the positive ratio of \(w(1-t)p^2\) to the first
three terms in (24); it lies between zero and one. The constant
\(v\) in these two primitive identities denotes the first three
terms in (24), divided by \(p^2\).

\[
\begin{aligned}
\frac{d}{dx}\left[
\frac{x}{2}\log v-\frac{x^2\log x}{2(1-x)}\right]
&=\frac12\log v
+\frac12\left[1-\frac1{(1-x)^2}\right]\log x
-\frac{x}{2(1-x)},\\
\frac{d}{dx}\left\{\frac{x^2}{2}
\left[\operatorname{Li}_2(1-1/x)-\frac{\log x}{1-x}-1\right]
\right\}
&+\frac{x}{2}[\log(vx)+1]\\
&=x\left\{\frac12\log v
+\frac12\left[1-\frac1{(1-x)^2}\right]\log x
-\frac{x}{2(1-x)}\right.\\
&\hspace{15mm}\left.
+\operatorname{Li}_2(1-1/x)-\frac{\log x}{1-x}-1\right\}.
\end{aligned}
\tag{25}
\]

The remaining \(y\) integral is elementary after one integration
by parts of the dilogarithm. At (1), the difference between the
regular logarithmic integral and the singular remainder in (22)
is exactly

\[
\begin{aligned}
\int_0^1dt\Bigg\{&
\frac{1-2t(1-t)}8\operatorname{Li}_2(1-t(1-t))
+\frac{1-2t(1-t)}{16}\log^2[t(1-t)]\\
&+\left[-\frac{t(1-t)}{24}+\frac5{16}
+\frac1{48[1-t(1-t)]^2}
-\frac1{12[1-t(1-t)]^3}\right]\log[t(1-t)]\\
&-\frac{65t(1-t)}{144}+\frac{37}{96}
-\frac1{48[1-t(1-t)]}
-\frac1{12[1-t(1-t)]^2}\Bigg\}\\
&=\frac1{432}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{6\sqrt3}.
\end{aligned}
\tag{26}
\]

In particular, (26) is an evaluated convergent integral, not a
formal subtraction prescription. Its exact reductions include

\[
\begin{aligned}
\int_0^1[1-2t(1-t)]\operatorname{Li}_2(1-t(1-t))\,dt
&=\frac{\pi^2}{9}-\frac8{27},\\
\int_0^1[1-2t(1-t)]\log^2[t(1-t)]\,dt
&=\frac{160}{27}-\frac{2\pi^2}{9},\\
\int_0^1\frac{dt}{1-t(1-t)}&=\frac{2\pi}{3\sqrt3},\\
\int_0^1\frac{dt}{[1-t(1-t)]^2}
&=\frac23+\frac{4\pi}{9\sqrt3},\\
\int_0^1\frac{\log[t(1-t)]}{1-t(1-t)}\,dt
&=-\frac4{\sqrt3}\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3}),\\
\int_0^1\frac{\log[t(1-t)]}{[1-t(1-t)]^2}\,dt
&=\frac23\int_0^1\frac{\log[t(1-t)]}{1-t(1-t)}\,dt
-\int_0^1\frac{dt}{1-t(1-t)},\\
\int_0^1\frac{\log[t(1-t)]}{[1-t(1-t)]^3}\,dt
&=\frac23\int_0^1\frac{\log[t(1-t)]}{1-t(1-t)}\,dt
-\frac56\int_0^1\frac{dt}{1-t(1-t)}\\
&\qquad-\frac12\int_0^1\frac{dt}{[1-t(1-t)]^2}.
\end{aligned}
\tag{27}
\]

The gamma product (15), multiplied by
\(e^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}
\Gamma(2\epsilon)\), has finite coefficient

\[
\frac{517}{864}
-\frac{23}{72}\log\frac{p^2}{\mu^2}
+\frac1{12}\log^2\frac{p^2}{\mu^2}
-\frac{\zeta(2)}{24}.
\tag{28}
\]

The regular parameter logarithms give \(1/216\), and their scale
factor gives \(-\log(p^2/\mu^2)/18\). Combining (21), (26) and
(28), with the overall bare minus sign of (8), gives

\[
\begin{aligned}
p^2\Bigg[&\frac1{24\epsilon^2}-\frac7{144\epsilon}
-\frac{295}{864}
+\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{6\sqrt3}\\
&+\frac{17}{72}\log\frac{s}{\mu^2}
-\frac1{24}\log^2\frac{s}{\mu^2}\Bigg]+O(\epsilon).
\end{aligned}
\tag{29}
\]

Equations (13) and (29), with \(p^2=s\) and
\(p\cdot r=-s/2\), give (2).

## 6. Full quadratic pole comparison with the original breaking

The frozen original graph ledgers contain every quadratic monomial
in the eight barred external momentum components. Summing their
colour tensors with absent entries retained as zero gives the
following raw action-breaking pole, multiplying the colour/dotted
bracket of (2) and the original open tensor

\[
\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v.
\tag{30}
\]

The scalar raw pole is

\[
ip^2\left[
\frac1{24\epsilon^2}
+\frac{1/144-\log(m^2/\mu^2)/12}{\epsilon}\right]
+\frac{i\,p\cdot r}{48\epsilon}.
\tag{31}
\]

The sum of both original strict proper forests is

\[
ip^2\left[
-\frac1{12\epsilon^2}
+\frac{1/24+\log(m^2/\mu^2)/12}{\epsilon}\right].
\tag{32}
\]

Their properly prepared sum is therefore

\[
ip^2\left[-\frac1{24\epsilon^2}+\frac7{144\epsilon}\right]
+\frac{i\,p\cdot r}{48\epsilon}.
\tag{33}
\]

The auxiliary-mass logarithm cancels exactly. All \(r^2\) and
anisotropic quadratic coefficients vanish separately. This is
checked for all eight source dotted assignments, all sixteen
original barred output entries and every canonical colour tensor.

The original variation is
\(s\widehat V_m=-i(s_0^T\widehat C\Gamma_m)_v\lambda_-^v\).
The overall source counterterm is the negative of (3).
Consequently its variation contributes

\[
ip^2\left[\frac1{24\epsilon^2}-\frac7{144\epsilon}\right]
-\frac{i\,p\cdot r}{48\epsilon},
\tag{34}
\]

and (33) plus (34) is zero in the full stated open tensor sector.
This is a complete quadratic pole comparison of these two
calculated blocks. It does not determine the finite current or
infer uncalculated lower contacts from a Ward identity.

The two forest labels `ct_ab` and `ct_bc` are assigned by the
original momentum routing. They are not two copies of the full
colour bracket. For source dotted indices \((0,0,1)\), their
nonzero pole entries have disjoint canonical colour/output support;
the union is the complete bracket. A preliminary ratio comparison
which omitted the absent entries falsely doubled (32). The final
certificate explicitly retains those zero entries and includes a
negative control showing that this false doubling does not cancel
(31) and (34). No frozen graph ledger or forest multiplicity was
changed.

## 7. Scope of finite recovery

There is no auxiliary mass in (2). For the isolated mixed
subintegral, the difference from the earlier radial finite number
\(1/288-\log(m^2/\mu^2)/24\), before its overall minus, is

\[
\frac5{48}
-\frac{\operatorname{Im}\operatorname{Li}_2(e^{i\pi/3})}{9\sqrt3}
+\frac1{24}\log\frac{m^2}{s}.
\tag{35}
\]

This does not convert the separate full massive-Taylor breaking
number \(-13i/288-i\log(m^2/\mu^2)/24\) into a physical
\(Q_2\). That breaking calculation uses a different mass
rearrangement and has additional graphs and contact terms.

The remaining recovery calculation requires the massless original
action-breaking coefficient, the unmixed-momentum lower and
antifield contacts, finite bulk-restoring/source Ward terms, the
unrestricted external-hat completion needed for reinsertion, and
the physical current normalization. The ordinary source
differential and that current normalization are not identified.

The executable certificate retains all twelve cograph attachments,
all eight dotted assignments, universal colour identities, the
original Majorana matrix chain, exact gamma and primitive
identities, and independent numerical checks of the convergent
integrals. The matrices with a finite number of hatted generators
are algebra checks with symbolic source spinors and open output
indices; the loop integrals themselves retain the continued
dimension. Run

```bash
python stage30/q2_open_physical_finite.py --check
```
