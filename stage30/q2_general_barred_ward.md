# Exact ordinary-source Ward difference at general barred momenta

This is an additive extension of
[the original massless calculation](q2_open_massless_breaking.md).
Its 102 graph weights and sixteen frozen numerator/forest ledgers are
unchanged. The equality extends to

\[
\widehat p=\widehat r=0,\qquad
p^2>0,\qquad r^2>0,\qquad(p+r)^2>0
\]

for Euclidean external momenta, including collinear nonexceptional
momenta. The individual finite form factors at general momenta are
retained as integrals.

## 1. Original open tensor and completed statement

For the source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\)
and outputs \(\lambda_-^{D,v}(p)\),
\(\bar\lambda^C_{\dot c,u}(r)\), the calculated tensor is

\[
\begin{aligned}
&\sum_{x,y}\Big[
\epsilon_{\dot a\dot b}\delta_{\dot e\dot c}
(F_{ADx}F_{Byx}+F_{Ayx}F_{BDx})F_{ECy}\\
&\quad-\epsilon_{\dot a\dot e}\delta_{\dot b\dot c}
(F_{ADx}F_{Eyx}+F_{Ayx}F_{EDx})F_{BCy}\\
&\quad+\epsilon_{\dot b\dot e}\delta_{\dot a\dot c}
(F_{BDx}F_{Eyx}+F_{Byx}F_{EDx})F_{ACy}\Big]\\
&\quad\times\sum_{m,n,r'}
(s_0^T\widehat C\Gamma^{[mnr']}s_0)
(s_0^T\widehat C\Gamma_{[nr']})_u
(s_0^T\widehat C\Gamma_m)_v.
\end{aligned}
\tag{1}
\]

Both hatted output spinor indices remain open. The constants and
charge-conjugation matrices in (1) are the original source and action
conventions. The original vector variation is

\[
s\widehat V_m^D
=-i(s_0^T\widehat C\Gamma_m)_v\lambda_-^{D,v}.
\tag{2}
\]

**For (1), the directly summed original action-breaking coefficient
equals the variation (2) of the independently calculated ordinary
source coefficient, before and after the separately evaluated proper
forests, for every stated momentum pair and every \(\epsilon\) by
meromorphic continuation.** Their Ward difference is exactly zero;
every Laurent coefficient of that difference, including the finite
coefficient, is zero.

This statement concerns these two calculated blocks. Other Clifford
tensors, additional source/antifield and finite bulk-restoring blocks,
nonzero external hatted momenta, arbitrarily differentiated sources,
matter sectors and the physical-current normalization remain separate.
It does not give the full \(Q_2\).

## 2. No symmetric relation in the original numerators or forests

The original numerator ledger keeps eight independent barred momentum
coordinates and all sixteen barred output entries. The five summed
Gaussian polynomials in
[the massless calculation, equations (9)–(10)](q2_open_massless_breaking.md)
are polynomial identities before any relation among
\(p^2,r^2,p\cdot r\). The exact change of parameters in its equation
(11) and the divergence in its equation (15) impose no such relation.

The new certificate checks every recorded numerator coefficient for
all eight dotted assignments. It also reaggregates the **individual**
proper-forest records before comparison with their stored totals.
Their \(p^2\) and \(r^2\) scale tags remain distinct; absent rows are
zero. The result is exactly

\[
-\frac{ig^3p^2}{(16\pi^2)^2}
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)^2}
{2\epsilon\Gamma(4-2\epsilon)}
\tag{3}
\]

times (1). No \(r^2\) or mixed term remains in this forest sum.
The 120 bubble cographs are integrated at their actual external
momentum. The 42 triangle cographs vanish in the coefficient of (1)
while the barred momenta remain symbolic. The 144 one-propagator
cographs are scaleless. These are the same 306 original proper cycles
as in the frozen calculation.

Equation (3) equals \(-i\) times the ordinary-source cograph, as
calculated from its original twelve Majorana attachments in
[the finite source calculation](q2_open_physical_finite.md).
Thus the forest equality already holds at general barred momenta.

## 3. Exact denominator bounds at general momenta

The common integration domain is
\(0<b,t<1\), \(y,z>0\), \(y+z<1\). The denominator obeys the
following unrestricted-invariant identity:

\[
\begin{aligned}
&y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
+\frac{zt(1-t)}b p^2\\
&=y(1-y-zt)r^2+zt(1-y-zt)p^2+yzt(p+r)^2
+\frac{zt(1-t)(1-b)}b p^2\\
&\geq \min\{r^2,(p+r)^2\}\,y(1-y)>0.
\end{aligned}
\tag{4}
\]

The exact nonnegative remainder after subtracting the lower bound is

\[
\begin{aligned}
&y(1-y-zt)\big[r^2-\min\{r^2,(p+r)^2\}\big]\\
&\quad+yzt\big[(p+r)^2-\min\{r^2,(p+r)^2\}\big]\\
&\quad+zt(1-y-zt)p^2+\frac{zt(1-t)(1-b)}b p^2,
\end{aligned}
\tag{5}
\]

where \(1-y-zt=(1-y-z)+z(1-t)\geq0\). Independently,

\[
\begin{aligned}
&y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
+\frac{zt(1-t)}b p^2\\
&=y(1-y-z)r^2+z(1-y-z)t^2p^2+yz(r+tp)^2
+\frac{zt(1-t)}b p^2\\
&\geq\frac{zt(1-t)}b p^2.
\end{aligned}
\tag{6}
\]

No lower bound on \((r+tp)^2\) is needed. For example,
\(r=-p/2\) has \((r+tp)^2=0\) at \(t=1/2\), while the
lower bound in (4) remains \(p^2y(1-y)/4>0\).

## 4. Integrated divergence and overlapping boundaries

After removing the common
\(ig^3e^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}
\Gamma(2\epsilon)/(16\pi^2)^2\), the directly summed bare
breaking minus the original variation of the bare source is

\[
\begin{aligned}
\frac1{2(1-2\epsilon)}
\int_0^1db\int_0^1dt\int_0^1dy\int_0^{1-y}dz\,
\begin{pmatrix}\partial_b&\partial_y&\partial_z\end{pmatrix}
\Bigg\{&b^{-\epsilon}(1-b)^{1-\epsilon}z^\epsilon\\
&\times\left[y(1-y)r^2+z(1-z)t^2p^2
+2yzt\,p\cdot r+\frac{zt(1-t)}b p^2\right]^{1-2\epsilon}\\
&\times\begin{pmatrix}b(1-b)/z\\by\\-b(1-z)\end{pmatrix}
\Bigg\}.
\end{aligned}
\tag{7}
\]

The identity giving (7) is checked separately in the three independent
invariants. Changing the original source sign fails that identity.

For real \(1/2<\epsilon<1\), the independent
[boundary review, version 2](q2_massless_boundary_review.md)
proves the five integrated face bounds and the three absolute-derivative
bounds. Its general bounds use exactly (4) and (6). The vanishing
factors on the four coordinate faces are, respectively,

\[
b^\epsilon,qquad(1-b)^{2-\epsilon},\qquad
z^\epsilon,\qquad y^{2-2\epsilon}.
\tag{8}
\]

On \(y+z=1\), the normal component is exactly
\(by-b(1-z)=0\). The bounds already integrate the other parameters,
including the endpoint weight
\([t(1-t)]^{1-2\epsilon}\), and therefore control overlapping
corners. The absolute derivatives are integrable; their normal
stationary equations have degrees two, two and three. Consequently
(7) is zero on a nonempty real interval of convergence, and its
meromorphic continuation is identically zero.

This proves the bare equality at general barred momenta. Equation (3)
and the independently calculated source cograph prove the prepared
equality without an additional finite assignment.

## 5. Exact prepared integral and scope of the evaluation

The complete prepared breaking scalar multiplying (1) can therefore
be written, for the entire stated momentum domain, as

\[
\begin{aligned}
\frac{ig^3}{(16\pi^2)^2}\Bigg\{&
e^{2\gamma_{\rm E}\epsilon}(\mu^2)^{2\epsilon}\Gamma(2\epsilon)
\int_0^1db\int_0^1dt\int_0^1dy\int_0^{1-y}dz\\
&\quad\times z^\epsilon[b(1-b)]^{-\epsilon}t(1-b)
\left[\left(\frac{1-t}b+t(1-z)\right)p^2+y\,p\cdot r\right]\\
&\quad\times\left[y(1-y)r^2+z(1-z)t^2p^2
+2yzt\,p\cdot r+\frac{zt(1-t)}b p^2\right]^{-2\epsilon}\\
&-p^2e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)^2}
{2\epsilon\Gamma(4-2\epsilon)}\Bigg\}.
\end{aligned}
\tag{9}
\]

Multiplying the independently calculated ordinary-source coefficient
by \(-i\), as prescribed by (2), gives exactly (9). Their Ward
difference is evaluated exactly to zero;
the individual general-momentum finite integral in (9) is not
claimed to have been integrated. The explicit symmetric finite
value remains the one in the frozen massless packet.

The original continued numerator representation remains available
for the selected graphs. The current integrated equality uses
\(\widehat p=\widehat r=0\); it does not extend that representation
to an evaluated unrestricted external-hat amplitude.

## Reproduction

```bash
python stage30/q2_general_barred_ward.py --check
```

The additive certificate passes **3,097 checks**. It records the
hashes of the sixteen unchanged graph ledgers, the independent v2
boundary certificate and the separately calculated source packet.
The only new files are this note,
[q2_general_barred_ward.py](q2_general_barred_ward.py) and
[q2_general_barred_ward.json](q2_general_barred_ward.json).
