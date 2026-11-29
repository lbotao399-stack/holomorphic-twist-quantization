# Every derivative in the mixed-Yukawa and mass-linear source blocks

The source and ordered derivative positions are those in equation (1)
of [the pure-Yukawa all-word calculation](chiral_derivative_yukawa.md).
The results below evaluate two additional coefficients of its original
off-shell Ward operation: the mass-degree-zero \(g^0y\bar y\)
two-field coefficient and the \(g^0ym,g^0y\bar m\) one-auxiliary
coefficient. All \(D_{+\dot a}\) contribute their ordinary derivative
terms in these zero-gauge-coupling coefficients.

The normalization is strict original source poles, the explicitly
calculated bulk restoration, and zero independent homogeneous finite
source/partner terms. The auxiliary field and its original antifield
completion are retained. These are specified-source Ward coefficients;
the remaining current normalization is not assumed.

## 1. Mixed Yukawa: the complete nonlocal cancellation

The two ordinary source graphs have external
\(\bar\phi_C(p),\psi^D(q)\) and
\(\bar\psi^C(p),F^D(q)\), respectively. The second is ultraviolet
finite and nonlocal, but is essential to the identity. Their original
matrix numerators and literal Wick signs were calculated in
[the mixed-source calculation](chiral_source_mixed.md).

Both graphs carry source momenta \(k+p+q,-k\). Consequently every
source derivative supplies the same polynomial in both graphs. Their
complete original supersymmetry variations combine by

\[
\bar{\slashed k}\bar{\slashed{k+p}}
-\bar{\slashed k}\bar{\slashed p}
=-\bar k^2\,1.
\tag{1}
\]

The identity holds before integration at arbitrary barred momenta and
with every original output spinor entry. In particular, the source
derivatives have not yet been replaced by constant shifted momenta:
the two separate gamma-matrix numerators can contract with them.

Only after (1) is established, write
\(-\bar k^2=-k^2+\hat k^2\). Canceling \(k^2\) gives a bubble.
With its loop momentum shifted to \(l=k+p\), its derivative weight is

\[
\prod_{u=1}^{r}i(l+q)_{+\dot a_u}
\prod_{v=1}^{s}i(p-l)_{+\dot b_v}.
\tag{2}
\]

The classical completed-source partner contains

\[
-\frac{i\sqrt2}{2}\bar y^{imn}
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\bar\phi_i\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}\right)
(\bar\phi_m\bar\phi_n).
\tag{3}
\]

Its six literal scalar contractions with the original
\(y_{Dmn}F^D\phi^m\phi^n/2\) vertex split as follows:

| External antiscalar comes from | Contractions | Exact source weight | Coefficient before the recovery subtraction |
| --- | ---: | --- | ---: |
| The first factor of (3) | 2 | \(\prod(ip)_{+\dot a_u}\prod(iq)_{+\dot b_v}\) | \(-i\sqrt2/2\) |
| Either factor inside its differentiated product | 4 | Equation (2) | \(-i\sqrt2\) |

The first row cancels the original effective-action antibracket bubble.
The second cancels the bubble obtained from (1). These equalities retain
the complete meromorphic bubble, its finite nonlocal part and all
positive powers of \(\epsilon\). They follow from the two literal
source-momentum assignments, so hold for every ordered derivative word.
The recovery subtraction changes the sign of the displayed partner
coefficients.

The remaining complete integral is

\[
\begin{aligned}
&i\sqrt2\sum_{m,n}\bar y^{Cmn}y_{Dmn}
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k^2}{k^2(k+p)^2(k+p+q)^2}
\\
&\qquad\times
\prod_{u=1}^{r}i(k+p+q)_{+\dot a_u}
\prod_{v=1}^{s}(-ik)_{+\dot b_v}
\;\bar\phi_C(p)F^D(q).
\end{aligned}
\tag{4}
\]

Now its numerator has only hatted loop indices. The exact null-pairing
proof of the pure-Yukawa derivative calculation applies. Its finite
nonlocal external-hatted contribution remains in the full parameter
kernel of (4), and must remain when the graph is subsequently sewn.

## 2. Mixed Yukawa: fully evaluated local coefficient

Let \(S\subseteq\{1,\ldots,r\}\) and
\(T\subseteq\{1,\ldots,s\}\) select the positions whose derivatives
act on the first output. The local coefficient with no external hatted
momenta is

\[
\begin{aligned}
&-\frac{i\sqrt2\sum_{m,n}\bar y^{Cmn}y_{Dmn}}
 {16\pi^2(r+s+2)!}
\sum_{S\subseteq\{1,\ldots,r\}}
\sum_{T\subseteq\{1,\ldots,s\}}
\sum_{k=0}^{r-|S|}\sum_{l=0}^{|T|}
\binom{r-|S|}{k}\binom{|T|}{l}
(|S|+k)!(r-|S|-k+l)!(s-l)!
\\
&\quad\times
\left[
 \left(\prod_{u\in S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\in T}\partial_{+\dot b_v}\right)\bar\phi_C
\right]
\left[
 \left(\prod_{u\notin S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\notin T}\partial_{+\dot b_v}\right)F^D
\right].
\end{aligned}
\tag{5}
\]

The exact triangle moments and their independent iterated integrals are
proved in [chiral_derivative_yukawa.py](chiral_derivative_yukawa.py).
At zero derivative, (5) gives

\[
-\frac{i\sqrt2}{32\pi^2}
\sum_{m,n}\bar y^{Cmn}y_{Dmn}\bar\phi_C F^D.
\tag{6}
\]

At one derivative on the original antiscalar it gives

\[
-\frac{i\sqrt2}{96\pi^2}
\sum_{m,n}\bar y^{Cmn}y_{Dmn}
\left[(\partial_{+\dot a}\bar\phi_C)F^D
      +2\bar\phi_C\partial_{+\dot a}F^D\right].
\tag{7}
\]

No field equation is used in (1)–(7).

## 3. One mass insertion: original propagators and partner

Use the original bilinear Majorana mass insertion in the massless
continued propagators, as calculated in
[the mass-source note](q3_massive_source.md). For total source momentum
\(p\), the denominators and two source momenta are

\[
(k^2)^2(k-p)^2,\qquad p-k,\quad k.
\tag{8}
\]

The full numerator on the original chiral row is

\[
\sum_{m,n}y_{Dmn}
\left[-\bar m^{mn}k^2
 +(m_{mn}+\bar m^{mn})\hat k^2\right].
\tag{9}
\]

Its \(-\bar m^{mn}k^2\) term gives a weighted scalar bubble.
The two original scalar partner contractions have the same complete
bubble: their exchanged derivative assignments are related by
\(k\mapsto p-k\). Thus the entire \(\bar m\) bubble cancels before
Laurent expansion, for every word.

In the remaining term of (9), give \((k-p)^2\) Feynman weight \(x\).
The shift is \(k=l+xp\), with exact measure \(2(1-x)\).
The barred derivative factors reduce to
\((1-x)^r x^s\) times all external derivative momenta, since every
nonconstant derivative pair vanishes. The complete hatted remainder
is consequently

\[
\begin{aligned}
&\frac{i\sqrt2\,e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}}
 {16\pi^2}
\sum_{m,n}y_{Dmn}(m_{mn}+\bar m^{mn})
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)F^D(p)
\\
&\quad\times\int_0^1 dx\,(1-x)^{r+1}x^s
\left[
-\epsilon\Gamma(\epsilon)
 \{x(1-x)p^2\}^{-\epsilon}
+x^2\hat p^2\Gamma(1+\epsilon)
 \{x(1-x)p^2\}^{-1-\epsilon}
\right].
\end{aligned}
\tag{10}
\]

This integral has the following exact meromorphic value:

\[
\begin{aligned}
&\frac{i\sqrt2\,e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)}
 {\Gamma(r+s+3-2\epsilon)}
\sum_{m,n}y_{Dmn}(m_{mn}+\bar m^{mn})
\\
&\quad\times
\left[
-\Gamma(s+1-\epsilon)\Gamma(r+2-\epsilon)
+\frac{\hat p^2}{p^2}
 \Gamma(s+2-\epsilon)\Gamma(r+1-\epsilon)
\right]
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)F^D(p).
\end{aligned}
\tag{11}
\]

All positive powers of \(\epsilon\) are available in (11) for later
proper-forest insertions. Its exact finite coefficient is

\[
\begin{aligned}
&\frac{i\sqrt2}{16\pi^2}
\sum_{m,n}y_{Dmn}(m_{mn}+\bar m^{mn})
\frac{-(r+1)!s!+r!(s+1)!\hat p^2/p^2}
 {(r+s+2)!}
\\
&\qquad\times
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)F^D(p).
\end{aligned}
\tag{12}
\]

The second numerator term in (12) is the retained nonlocal hatted
remainder. The first gives the local density

\[
\boxed{
-\frac{i\sqrt2(r+1)!s!}{16\pi^2(r+s+2)!}
\sum_{m,n}y_{Dmn}(m_{mn}+\bar m^{mn})
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}\right)F^D.}
\tag{13}
\]

For \(r=s=0\), (13) agrees with the independently calculated
mass-linear coefficient \(-i\sqrt2/(32\pi^2)\).

## 4. Verification and scope

The exact executable checks all six labelled scalar partner
contractions, the full source-momentum cancellation, every dotted
assignment of the explicit partner Leibniz expansion through degree
five, independent beta integrals and cross-source total-derivative
identities through degree eight. The all-word proof is the exact
momentum routing, partner pairing and null Gaussian argument.

The mixed result is at mass degree zero. Equation (13) is exactly
linear in the original mass insertions. Additional mass powers,
additional field outputs allowed by added derivatives, gauge connection
terms, other local sources and physical-current normalization require
their own calculated amplitudes. The complete open hatted kernels
above are not dropped on the way to those further calculations.
