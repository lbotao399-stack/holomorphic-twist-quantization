# Every ordered derivative in the pure-Yukawa source coefficient

Keep the original completed matter source and the source normalization
of [the undifferentiated calculation](chiral_source_yukawa.md). This
calculation evaluates its complete two-field coefficient at \(g^0y^2\)
and mass degree zero for every finite pair of ordered \(D_{+\dot a}\)
words. At this coupling
coefficient the covariant derivatives contribute their ordinary
derivative terms. Their connection terms have positive gauge coupling
degree and belong to other coefficients.

The source is

\[
\left(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_i\right)
\left[D_{+\dot b_1}\cdots D_{+\dot b_s}
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right].
\tag{1}
\]

All derivative positions and all dotted indices remain distinct. No
field equation, auxiliary elimination, or reduced-field propagator is
used.

The integral in this note is the original massless triangle: its
coefficient is independent of \(m,\bar m,w,\bar w\). At added
derivative degree, further graphs with mass insertions can contribute
different local momentum polynomials. They are not included by calling
this three-propagator calculation a pure-\(y^2\) coefficient.

## 1. Original triangle and the proof for every word

In the original eight labelled Majorana contractions, the two fermion
momenta are \(k,k+p\) and the scalar momentum is \(k+p+q\), where
\(p\) is the output scalar momentum and \(q\) the output fermion
momentum. The two source momenta are consequently \(k+p+q\) and
\(-k\), whose sum is the external momentum \(p+q\).

Use Feynman parameters \(x_0,x_1,x_2\geq0\) with
\(x_0+x_1+x_2=1\). After shifting the loop momentum, the two constant
parts of those source momenta are

\[
x_0p+(x_0+x_1)q,
\qquad
(x_1+x_2)p+x_2q.
\tag{2}
\]

The original numerator is the open hatted word displayed in equation
(6) of `chiral_source_yukawa.md`. It has no barred loop index. Every
barred loop factor introduced by a source derivative must therefore
pair with another source derivative. Every such pairing vanishes:

\[
\sum_{\mu=0}^{3}
\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0.
\tag{3}
\]

Mixed barred/hatted Gaussian contractions are also zero. Thus the
complete continued triangle, including its finite nonlocal open
hatted term, is obtained by multiplying equation (7) of the cited
calculation by

\[
\prod_{u=1}^{r}i[x_0p+(x_0+x_1)q]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)p+x_2q]_{+\dot b_v}.
\tag{4}
\]

This is a proof at every word length: no bound on \(r+s\) is
used. The open hatted part is retained before any further insertion
or forest contraction. Its finite nonlocal kernel is not identified
with a local Ward operation.

The part with no external hatted momenta has the exact local limit

\[
\begin{aligned}
&-\frac{\sum_{m,n}y_{Cmn}y_{Dmn}}{16\pi^2}
\int_{\substack{x_i\geq0\\x_0+x_1+x_2=1}}dx_1dx_2\;
\prod_{u=1}^{r}i[x_0p+(x_0+x_1)q]_{+\dot a_u}
\prod_{v=1}^{s}i[(x_1+x_2)p+x_2q]_{+\dot b_v}
\;\phi^C(p)\psi_+^D(q).
\end{aligned}
\tag{5}
\]

The coefficient follows from
\(-\epsilon\Gamma(\epsilon)\longrightarrow-1\), with the full
simplex measure kept. In particular its area is \(1/2\), so (5)
recovers the exact undifferentiated coefficient \(-1/(32\pi^2)\).

## 2. Completely evaluated local density

In the following finite sum, \(S\subseteq\{1,\ldots,r\}\) selects
the antiscalar-word derivative positions acting on the first output,
and \(T\subseteq\{1,\ldots,s\}\) selects the matter-word derivative
positions acting on that output. Empty products are identities. The
ordinary local source coefficient is

\[
\begin{aligned}
&-\frac{\sum_{m,n}y_{Cmn}y_{Dmn}}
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
 \left(\prod_{v\in T}\partial_{+\dot b_v}\right)\phi^C
\right]
\left[
 \left(\prod_{u\notin S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\notin T}\partial_{+\dot b_v}\right)\psi_+^D
\right].
\end{aligned}
\tag{6}
\]

No simplex integral remains in (6). It follows by expanding the actual
monomial

\[
x_0^{|S|}(x_0+x_1)^{r-|S|}
(x_1+x_2)^{|T|}x_2^{s-|T|}
\]

and integrating each term:

\[
\int x_0^a x_1^b x_2^c\,dx_1dx_2
=\frac{a!b!c!}{(a+b+c+2)!}.
\tag{7}
\]

The completed source's classical partner is proportional to the
antiholomorphic superpotential. It has no \(y^2\) insertion in this
sector. The bulk antibracket has no relevant auxiliary or antifield
output in this coefficient. The original one-particle-irreducible
source census has only the two holomorphic Yukawa vertices; derivative
placements do not change that census. Therefore the local source Ward
operation is the classical variation of (6).

To state it without leaving an unevaluated variation, keep the entire
prefactor and all four sums of (6), multiply them by \(i\sqrt2\), and
replace its final two field factors by

\[
\begin{aligned}
&\left[
 \left(\prod_{u\in S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\in T}\partial_{+\dot b_v}\right)\phi^C
\right]
\left[
 \left(\prod_{u\notin S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\notin T}\partial_{+\dot b_v}\right)F^D
\right]
\\
&\quad-
\left[
 \left(\prod_{u\in S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\in T}\partial_{+\dot b_v}\right)\psi_-^C
\right]
\left[
 \left(\prod_{u\notin S}\partial_{+\dot a_u}\right)
 \left(\prod_{v\notin T}\partial_{+\dot b_v}\right)\psi_+^D
\right].
\end{aligned}
\tag{8}
\]

The original transformations are \(Q_0\phi=-i\sqrt2\psi_-\),
\(Q_0\psi_+=i\sqrt2F\), and \(Q_0\psi_-=Q_0F=0\).
They make the variation of (8) zero separately for every derivative
subset. The auxiliary term is necessary for this equality.

At \(r=s=0\), symmetry of the displayed Yukawa contraction and the
original spinor-index convention give

\[
-\frac{i\sqrt2}{32\pi^2}\sum_{m,n}y_{Cmn}y_{Dmn}
\left(\phi^CF^D+\frac12\psi_a^C\psi^{aD}\right).
\tag{9}
\]

For one derivative on the antiscalar, the calculated ordinary source
is

\[
-\frac{\sum_{m,n}y_{Cmn}y_{Dmn}}{96\pi^2}
\left[(\partial_{+\dot a}\phi^C)\psi_+^D
      +2\phi^C\partial_{+\dot a}\psi_+^D\right],
\tag{10}
\]

and its complete local Ward coefficient is

\[
-\frac{i\sqrt2\sum_{m,n}y_{Cmn}y_{Dmn}}{96\pi^2}
\left[
(\partial_{+\dot a}\phi^C)F^D
+2\phi^C\partial_{+\dot a}F^D
-(\partial_{+\dot a}\psi_-^C)\psi_+^D
-2\psi_-^C\partial_{+\dot a}\psi_+^D
\right].
\tag{11}
\]

The coefficient for one derivative on the matter word interchanges
the two numerical weights in (10) and (11). Adding both placements
is exactly the total derivative of (9).

## 3. Verification and boundary

`chiral_derivative_yukawa.py` independently integrates the polynomial
moments in two simplex coordinates through total derivative degree
four. It also checks the total-derivative identity between different
source words through degree eight, the original spinor null pairings,
and the retained-auxiliary nilpotence identity. The all-word conclusion
uses the numerator and Gaussian proof (2)–(4), not extrapolation from
these finite checks.

```bash
python stage30/chiral_derivative_yukawa.py --check
```

This result is the specified pure-\(y^2\), two-field source coefficient
and its Ward operation. It does not assign a value to the independent
mixed-\(y\bar y\) derivative terms, the higher-field outputs possible
at added derivative degree, the positive-gauge-coupling connection
terms, or the jointly normalized full physical \(Q_1,Q_2,Q_3\).
