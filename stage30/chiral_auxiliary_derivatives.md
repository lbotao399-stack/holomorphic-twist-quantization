# Every ordered derivative on the original auxiliary source edge

This calculation evaluates arbitrary ordered \(D_{+\dot a}\) words
at zero gauge coupling, where each such derivative is
\(\partial_{+\dot a}\).  It extends the actual original
\(F\)--\(\bar F\) propagator calculation to the already
calculated two-Yukawa and one-Yukawa/one-mass source kernels.
The derivative on \(F\) also differentiates the actual external
antiscalar at its adjacent auxiliary vertex.  All of those terms are
included below.

The source convention is strict original source and classical-partner
poles, the calculated finite bulk restoration, and zero independent
homogeneous finite source or partner changes.  The original auxiliary
fields and Majorana spinors are retained.  The formulas state specified
coupling and mass coefficients; additional mass insertions and
higher-field source kernels allowed at added derivative degree are
not assigned values by this calculation.

## 1. The original edge, with its derivative momentum

The relevant original terms and propagator are

\[
\begin{aligned}
&\bar F_iF^i+\sum_m\bar m^{im}\bar F_i\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{imn}\bar F_i\bar\phi_m\bar\phi_n,
\\
&\langle F^j(x)\bar F_i(z)\rangle_0
 =-\delta_i{}^j\delta^{4-2\epsilon}(x-z).
\end{aligned}
\tag{1}
\]

In a one-particle-irreducible source loop, the adjacent vertex has one
further internal antiscalar leg.  Its mass coefficient is
\(-\bar m^{jm}\).  At the cubic vertex its original half and
the two choices of internal antiscalar give
\(-\bar y^{Ejm}\bar\phi_E\).

For the differentiated propagator, the exact distribution identity is

\[
\begin{aligned}
&\int dz\,
\left(\prod_{u=1}^r\partial_{x,+\dot a_u}\right)
[-\delta^{4-2\epsilon}(x-z)]
\bar\phi_E(z)\bar\phi_m(z)\\
&\quad=-\sum_{U\subseteq\{1,\ldots,r\}}
\left(\prod_{u\in U}\partial_{+\dot a_u}\bar\phi_E(x)\right)
\left(\prod_{u\notin U}\partial_{+\dot a_u}\bar\phi_m(x)\right).
\end{aligned}
\tag{2}
\]

The subset \(U\) specifies exactly which original derivative
positions act on the actual external antiscalar.  Every product
retains its inherited order.  Empty products mean no derivative.
Equation (2) contracts only an internal original propagator.  It does
not replace an external \(F\) or impose an auxiliary equation.

For a base triangle with output momenta \(p,q\), the source
momenta are \(k+p+q,-k\).  If the actual auxiliary-vertex spectator
has momentum \(t\), the original differentiated \(F\) momentum
is \(k+p+q+t\).  Feynman parameters
\(x_0+x_1+x_2=1\) give the exact derivative weight

\[
\prod_{u=1}^r i[t+x_0p+(x_0+x_1)q]_{+\dot a_u}
\prod_{v=1}^s i[(x_1+x_2)p+x_2q]_{+\dot b_v}.
\tag{3}
\]

For an auxiliary mass vertex, \(t=0\).  Before the shift, all
ordinary source, partner, and auxiliary companion kernels carry the
same polynomial.  Their full original Clifford cancellations can
therefore be performed before multiplying out (3).  Once the
numerator is entirely hatted, every remaining barred Gaussian pair
of loop derivatives is zero by
\(\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0\).
There is no mixed barred/hatted metric.

## 2. Fully evaluated two-Yukawa coefficients

In addition to \(U\), use
\(S\subseteq\{1,\ldots,r\}\setminus U\) and
\(T\subseteq\{1,\ldots,s\}\) for the positions acting on
the first base output.  The complementary positions act on the
second base output.  The two integer sums below evaluate the original
simplex integral completely; no integral or unspecified source
operation remains in these local formulas.

For the completed-fermion source the result in the indicated
two-Yukawa base sectors is

\[
\boxed{\begin{aligned}
&s_1\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right)
\right]_{\text{two-Yukawa base}}
\\
&=\frac{i\sqrt2}{16\pi^2}
\sum_{m,n,C,D}y_{Dmn}
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{\displaystyle
 \left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)}
 {(r-|U|+s+2)!}
\\
&\quad\times
\sum_{S\subseteq\{1,\ldots,r\}\setminus U}
\sum_{T\subseteq\{1,\ldots,s\}}
\sum_{h=0}^{r-|U|-|S|}\sum_{l=0}^{|T|}
\binom{r-|U|-|S|}{h}\binom{|T|}{l}
(|S|+h)!(r-|U|-|S|-h+l)!(s-l)!
\\
&\quad\times\Bigg\{
y_{Cin}\Bigg[
 \left(\prod_{u\in S}\partial_{+\dot a_u}
       \prod_{v\in T}\partial_{+\dot b_v}\phi^C\right)
 \left(\prod_{u\notin U\cup S}\partial_{+\dot a_u}
       \prod_{v\notin T}\partial_{+\dot b_v}F^D\right)
\\
&\hspace{2.5cm}+
 \left(\prod_{u\notin U\cup S}\partial_{+\dot a_u}
       \prod_{v\notin T}\partial_{+\dot b_v}\psi_+^D\right)
 \left(\prod_{u\in S}\partial_{+\dot a_u}
       \prod_{v\in T}\partial_{+\dot b_v}\psi_-^C\right)
\Bigg]
\\
&\hspace{1.5cm}+
\bar y^{Cin}
 \left(\prod_{u\in S}\partial_{+\dot a_u}
       \prod_{v\in T}\partial_{+\dot b_v}\bar\phi_C\right)
 \left(\prod_{u\notin U\cup S}\partial_{+\dot a_u}
       \prod_{v\notin T}\partial_{+\dot b_v}F^D\right)
\Bigg\}.
\end{aligned}}
\tag{4}
\]

For the original chiral scalar in the second source slot,

\[
\boxed{\begin{aligned}
&s_1\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}\phi^i\right)
\right]_{\text{two-Yukawa base}}
\\
&=\frac{i\sqrt2}{16\pi^2}
\sum_{m,n,C,D}y_{Dmn}
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{\displaystyle
 \left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)}
 {(r-|U|+s+2)!}
\\
&\quad\times
\sum_{S\subseteq\{1,\ldots,r\}\setminus U}
\sum_{T\subseteq\{1,\ldots,s\}}
\sum_{h=0}^{r-|U|-|S|}\sum_{l=0}^{|T|}
\binom{r-|U|-|S|}{h}\binom{|T|}{l}
(|S|+h)!(r-|U|-|S|-h+l)!(s-l)!
\\
&\quad\times\Bigg[
y_{Cin}\left(\prod_{u\in S}\partial_{+\dot a_u}
             \prod_{v\in T}\partial_{+\dot b_v}\phi^C\right)
+\bar y^{Cin}\left(\prod_{u\in S}\partial_{+\dot a_u}
             \prod_{v\in T}\partial_{+\dot b_v}\bar\phi_C\right)
\Bigg]
\left(\prod_{u\notin U\cup S}\partial_{+\dot a_u}
       \prod_{v\notin T}\partial_{+\dot b_v}\psi_-^D\right).
\end{aligned}}
\tag{5}
\]

For the second original undotted fermion component,

\[
\boxed{\begin{aligned}
&s_1\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}\psi_-^i\right)
\right]_{\text{two-Yukawa base}}
\\
&=-\frac{i\sqrt2}{16\pi^2}
\sum_{m,n,C,D}y_{Dmn}y_{Cin}
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{\displaystyle
 \left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)}
 {(r-|U|+s+2)!}
\\
&\quad\times
\sum_{S\subseteq\{1,\ldots,r\}\setminus U}
\sum_{T\subseteq\{1,\ldots,s\}}
\sum_{h=0}^{r-|U|-|S|}\sum_{l=0}^{|T|}
\binom{r-|U|-|S|}{h}\binom{|T|}{l}
(|S|+h)!(r-|U|-|S|-h+l)!(s-l)!
\\
&\quad\times
 \left(\prod_{u\in S}\partial_{+\dot a_u}
       \prod_{v\in T}\partial_{+\dot b_v}\psi_-^C\right)
 \left(\prod_{u\notin U\cup S}\partial_{+\dot a_u}
       \prod_{v\notin T}\partial_{+\dot b_v}\psi_-^D\right).
\end{aligned}}
\tag{6}
\]

The mixed-Yukawa local term in (6) is zero.  The original pointwise
ordinary/companion identity leaves the identity matrix acting on the
minus source row and the original plus ghost column, which is zero.
It is not a flavour-trace cancellation.

The differentiated actual auxiliary-vertex factor appearing in these
formulas is explicitly

\[
\left(\prod_{u\in U}\partial_{+\dot a_u}\right)
\left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)
=\begin{cases}
\displaystyle\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E,
 &U=\varnothing,\\[2pt]
\displaystyle\sum_E\bar y^{Ejm}
 \prod_{u\in U}\partial_{+\dot a_u}\bar\phi_E,
 &U\ne\varnothing.
\end{cases}
\tag{7}
\]

Thus (4)--(6) explicitly evaluate the auxiliary-mass and actual
auxiliary-cubic sectors separately, including all distributions of
derivatives on the external antiscalar.  The output fermions in (4)
are not completed by adding an antifield.

The factorial coefficient follows by expanding and integrating the
actual surviving monomial

\[
x_0^{|S|}(x_0+x_1)^{r-|U|-|S|}
(x_1+x_2)^{|T|}x_2^{s-|T|},
\qquad
\int x_0^a x_1^b x_2^c\,dx_1dx_2
=\frac{a!b!c!}{(a+b+c+2)!}.
\tag{8}
\]

The open flavour tensors are respectively
\(y_{Dmn}y_{Cin}\) and \(y_{Dmn}\bar y^{Cin}\).
No trace of the original source flavours is taken.

## 3. Fully evaluated one-Yukawa/one-mass base coefficients

These sectors give an additional original mass factor inside the
source loop, besides the mass or scalar spectator at its auxiliary
edge.  Their exact local coefficients are

\[
\boxed{\begin{aligned}
&s_1\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}\phi^i\right)
\right]_{\text{one-Yukawa/one-mass base}}
\\
&=\frac{i\sqrt2}{16\pi^2}
\sum_{m,n,D}y_{Dmn}(m_{in}+\bar m^{in})
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{(r-|U|+1)!s!}{(r-|U|+s+2)!}
\\
&\quad\times
\left[\left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)\right]
\left(\prod_{u\notin U}\partial_{+\dot a_u}
       \prod_{v=1}^s\partial_{+\dot b_v}\psi_-^D\right),
\\[4pt]
&s_1\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right)
\right]_{\text{one-Yukawa/one-mass base}}
\\
&=\frac{i\sqrt2}{16\pi^2}
\sum_{m,n,D}y_{Dmn}(m_{in}+\bar m^{in})
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{(r-|U|+1)!s!}{(r-|U|+s+2)!}
\\
&\quad\times
\left[\left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)\right]
\left(\prod_{u\notin U}\partial_{+\dot a_u}
       \prod_{v=1}^s\partial_{+\dot b_v}F^D\right).
\end{aligned}}
\tag{9}
\]

The corresponding local coefficient for the second source
\(\psi_-^i\) is zero.  Equation (9) includes all four actual
mass/coupling choices
\(y\bar m m\), \(y\bar m\bar m\),
\(y\bar y m\), and \(y\bar y\bar m\), with the
different original flavour contractions retained.  The last two
contain the external antiscalar in (7).

For example, with one derivative on the actual \(F\) source,
the auxiliary-cubic part of the completed-source result is

\[
\frac{i\sqrt2}{96\pi^2}\sum_{m,n,D,E}
\bar y^{Ejm}y_{Dmn}(m_{in}+\bar m^{in})
\left[
3(\partial_{+\dot a}\bar\phi_E)F^D
+2\bar\phi_E\partial_{+\dot a}F^D
\right].
\tag{10}
\]

Putting the derivative on the original completed-fermion source
instead gives

\[
\frac{i\sqrt2}{96\pi^2}\sum_{m,n,D,E}
\bar y^{Ejm}y_{Dmn}(m_{in}+\bar m^{in})
\bar\phi_E\partial_{+\dot a}F^D.
\tag{11}
\]

Their sum is precisely the total derivative of the undifferentiated
coefficient.  The factor three in the first term of (10) is lost if
the original auxiliary-vertex spectator is incorrectly held constant.

For the two-Yukawa triangle, a first derivative on \(F\) has
weights \(1/2,1/6,1/3\) on, respectively, its external
antiscalar spectator, the first base output, and the second base
output, in units of the overall \(i\sqrt2/(16\pi^2)\).
A derivative on the second source factor has weights
\(0,1/3,1/6\).  Both placements again sum to the full derivative
of the coefficient with simplex area \(1/2\).

## 4. Ordinary poles on the two locally vanishing auxiliary families

For the original one-Yukawa scalar-bubble families, the complete pole
densities are

\[
\boxed{\begin{aligned}
&R^{(1)}\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}\bar\phi_i\right)
\right]_{1/\epsilon}
\\
&=-\frac1{16\pi^2\epsilon}\sum_{m,D}y_{Dmi}
\sum_{U\subseteq\{1,\ldots,r\}}
\frac{(r-|U|)!s!}{(r-|U|+s+1)!}
\\
&\quad\times
\left[\left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)\right]
\left(\prod_{u\notin U}\partial_{+\dot a_u}
       \prod_{v=1}^s\partial_{+\dot b_v}F^D\right),
\\[4pt]
&R^{(1)}\!\left[
 \left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
 \left(\prod_{v=1}^s\partial_{+\dot b_v}F^i\right)
\right]_{1/\epsilon}
\\
&=\frac1{16\pi^2\epsilon}\sum_{m,n,D}y_{Dmn}
\sum_{U\subseteq\{1,\ldots,r\}}
\sum_{V\subseteq\{1,\ldots,s\}}
\frac{(r-|U|)!(s-|V|)!}{(r-|U|+s-|V|+1)!}
\\
&\quad\times
\left[\left(\prod_{u\in U}\partial_{+\dot a_u}\right)
 \left(\bar m^{jm}+\sum_E\bar y^{Ejm}\bar\phi_E\right)\right]
\left[\left(\prod_{v\in V}\partial_{+\dot b_v}\right)
 \left(\bar m^{in}+\sum_C\bar y^{Cin}\bar\phi_C\right)\right]
\\
&\quad\times
\left(\prod_{u\notin U}\partial_{+\dot a_u}
       \prod_{v\notin V}\partial_{+\dot b_v}F^D\right).
\end{aligned}}
\tag{12}
\]

Their local source Ward coefficients in these sectors are zero:
every output \(F\), every external antiscalar, and every physical
coupling in (12) is \(Q_0\)-closed.  The ordinary insertions and
their strict counterterms are not zero.  The two original auxiliary
propagators in the second formula go to distinct vertices, since an
antiholomorphic auxiliary vertex has only one \(\bar F\) leg.

The full ordinary scalar bubble for each term of (12) replaces its
factorial divided by \(\epsilon\) by

\[
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)
 \Gamma(r-|U|+1-\epsilon)\Gamma(s-|V|+1-\epsilon)}
 {\Gamma(r-|U|+s-|V|+2-2\epsilon)}.
\tag{13}
\]

For the first formula, \(V\) is empty.  Here \(p\) is the
output auxiliary momentum; derivatives on the actual spectators have
already been separated by the displayed subsets.  Equation (13)
retains the whole finite logarithm and every positive power of
\(\epsilon\).

## 5. Full continued hatted kernels

The complete mass kernel in (9), for an auxiliary mass vertex, is

\[
\begin{aligned}
&\frac{i\sqrt2e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(1+\epsilon)}{\Gamma(r+s+3-2\epsilon)}
\sum_{m,n,D}\bar m^{jm}y_{Dmn}(m_{in}+\bar m^{in})
\\
&\quad\times\left[
\Gamma(s+1-\epsilon)\Gamma(r+2-\epsilon)
-\frac{\hat p^2}{p^2}\Gamma(s+2-\epsilon)\Gamma(r+1-\epsilon)
\right]
\left(\prod_{u=1}^rip_{+\dot a_u}\right)
\left(\prod_{v=1}^sip_{+\dot b_v}\right)F^D(p).
\end{aligned}
\tag{14}
\]

For the actual auxiliary-cubic vertex the full expression is

\[
\begin{aligned}
&\frac{i\sqrt2e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon\Gamma(1+\epsilon)
\sum_{m,n,D,E}\bar y^{Ejm}y_{Dmn}(m_{in}+\bar m^{in})
\sum_{U\subseteq\{1,\ldots,r\}}
\\
&\quad\times\frac{
\Gamma(s+1-\epsilon)\Gamma(r-|U|+2-\epsilon)
-\dfrac{\hat p^2}{p^2}
 \Gamma(s+2-\epsilon)\Gamma(r-|U|+1-\epsilon)}
 {\Gamma(r-|U|+s+3-2\epsilon)}
\\
&\quad\times
\left(\prod_{u\in U}it_{+\dot a_u}\right)\bar\phi_E(t)
\left(\prod_{u\notin U}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^sip_{+\dot b_v}\right)F^D(p).
\end{aligned}
\tag{15}
\]

For the scalar second source in (9), the same complete coefficients
multiply the original open \(\psi_-^D(p)\) row instead of
\(F^D(p)\).  No spinor or hatted momentum is removed.  The finite
nonlocal term has the explicit subset coefficient

\[
-\frac{i\sqrt2}{16\pi^2}
\frac{(r-|U|)!(s+1)!}{(r-|U|+s+2)!}\,
\frac{\hat p^2}{p^2},
\tag{16}
\]

with the same actual coupling, field and derivative factors of (15).
The entire antiholomorphic-mass bubble from the ordinary scalar source
and its true fermion partner cancels before (14)--(16) are obtained.
Their source derivative assignments are related by the actual exchange
of the two scalar lines, including every spectator derivative.

For completeness, the pure-holomorphic ordinary triangle carries its
full original open hatted row.  After the shift, its two hatted
numerators and their common denominator are exactly

\[
\begin{aligned}
&\frac{-\epsilon\Gamma(\epsilon)\,s_0^TC_{\widehat{\ }}}
 {[x_0x_1p^2+x_0x_2(p+q)^2+x_1x_2q^2]^\epsilon}
\\
&\quad+
\frac{\Gamma(1+\epsilon)\,s_0^TC_{\widehat{\ }}
 [(x_1\hat p+x_2(\hat p+\hat q))_M\Gamma^M]
 [((1-x_1)\hat p-x_2(\hat p+\hat q))_N\Gamma^N]}
 {[x_0x_1p^2+x_0x_2(p+q)^2+x_1x_2q^2]^{1+\epsilon}}.
\end{aligned}
\tag{17}
\]

Multiply (17) by the complete derivative weight (3), the original
\(-\bar m^{jm}y_{Cin}y_{Dmn}\) or
\(-\bar y^{Ejm}\bar\phi_E(t)y_{Cin}y_{Dmn}\),
the original normalization
\(e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}/(16\pi^2)\),
and integrate the original simplex.  Its row acts on every output
hatted index of \(\phi^C(p)\psi_a^D(q)\).  This states the
full ordinary continued kernel; its local Ward variation is already
evaluated explicitly in (4) and (6).

For the mixed completed-source Ward kernel, the second numerator in
(17) is replaced by the scalar

\[
\Gamma(1+\epsilon)[x_1\hat p+x_2(\hat p+\hat q)]^2,
\tag{18}
\]

and the coupling and field factors are
\(-i\sqrt2\bar m^{jm}\bar y^{Cin}y_{Dmn}\bar\phi_C(p)F^D(q)\)
or the corresponding actual auxiliary-cubic factor
\(-i\sqrt2\bar y^{Ejm}\bar\phi_E(t)\bar y^{Cin}y_{Dmn}
\bar\phi_C(p)F^D(q)\).
The first numerator remains \(-\epsilon\Gamma(\epsilon)\).
For the mixed scalar-source Ward kernel in (5), the second numerator
is instead

\[
\Gamma(1+\epsilon)[(1-x_1)\hat p-x_2(\hat p+\hat q)]^2,
\tag{19}
\]

and the output is the original
\(\bar\phi_C(p)\psi_-^D(q)\).  The two distinct hatted
remainders in (18),(19) must not be interchanged when sewing a
subgraph.  Their local radial residue is the same; that equality
accounts for the identical factorials in (4),(5).

There is a further ordinary one-Yukawa open-row kernel.  For each
spectator subset, its exact coefficient is

\[
\frac{i e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)
 \Gamma(r-|U|+1-\epsilon)\Gamma(s+2-\epsilon)}
 {\Gamma(r-|U|+s+3-2\epsilon)}
\,s_a\hat{\slashed p}\frac{1+\gamma_5}{2}\Psi^D(p).
\tag{20}
\]

Its actual coefficient is \(y_{Dmi}\bar m^{jm}\) for
\(U=\varnothing\) at the auxiliary mass vertex, or
\(y_{Dmi}\bar y^{Ejm}\bar\phi_E(t)\) at the cubic vertex.
Multiply by \(\prod_{u\in U}it_{+\dot a_u}\),
\(\prod_{u\notin U}ip_{+\dot a_u}\), and
\(\prod_vip_{+\dot b_v}\) in the latter case.  The pole
coefficient of the Gamma ratio in (20) is
\((r-|U|)!(s+1)!/[(r-|U|+s+2)!\epsilon]\).
The full row is nonzero.  It is retained for both original undotted
source components.

For \(F\phi\), the true ordinary classical-partner subtraction
turns the overall \(i\) in (20) into \(-\sqrt2\) and
uses the original minus row.  For the completed plus source, its
scalar variation turns the row into
\(-\sqrt2\hat p^2\bar\phi_D\), giving the overall
\(-i\sqrt2\) coefficient.  These continued Ward poles and
finite logarithms have no local coefficient without external hatted
tensors.  They are not discarded in stating (4)--(9).

## 6. The full external-auxiliary cancellation

The completed source has the actual differentiated partner

\[
-i\sqrt2
\left(\prod_{u=1}^r\partial_{+\dot a_u}F^j\right)
\left(\prod_{v=1}^s\partial_{+\dot b_v}\right)
\left[\bar\ell^i+\sum_m\bar m^{im}\bar\phi_m
 +\frac12\sum_{m,n}\bar y^{imn}\bar\phi_m\bar\phi_n\right].
\tag{21}
\]

Its cycles which consume the original \(F\) leg obey (2).
Its cycles leaving \(F^j\) external cancel the bulk
antibracket.  For the primitive auxiliary bubble, both complete
terms before the recovery subtraction are

\[
\begin{aligned}
-\frac{i\sqrt2}{2}\sum_{m,n,D}\bar y^{imn}y_{Dmn}
&\left(\prod_{u=1}^rip_{+\dot a_u}\right)F^j(p)
\left(\prod_{v=1}^siq_{+\dot b_v}\right)F^D(q)
\\
&\times\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{q^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{22}
\]

The original two scalar pairings give
\((1/2)(1/2)\,2=1/2\).  The derivative on the completed
source acts on the whole differentiated auxiliary vertex, so it
carries the same total momentum \(q\) in both terms.  Their
poles, finite logarithms, and all positive powers of \(\epsilon\)
cancel together.  This is also a graph-by-graph identity with
additional original masses or external fields on the same diagrams.
The external \(F^j\) remains present on both sides.

An explicit \(F^j\bar F^{\ddagger i}\) source term has one
dynamical leg and cannot support an ordinary one-particle-irreducible
loop.  Original gaugeless supersymmetry-antifield vertices have the
same obstruction.  The finite bulk scalar restoring action has no
\(\bar F\) derivative.  These statements leave no extra
uncomputed auxiliary-antifield term in the displayed families.

## 7. Original graph replay and boundary

The [executable](chiral_auxiliary_derivatives.py) performs 32 direct
first-derivative replays, using both original source types
\(F\phi\) and \(F\psi_+\), both mass chiralities, both
source derivative placements, both dotted indices, and the original
auxiliary mass or cubic vertex.  All 192 oriented original graphs
retain the \(F\)--\(\bar F\) propagator.  Every original
output spinor and barred momentum entry is compared.  Each angular
rank has zero ordinary pole before finite coefficients are combined.
For the cubic vertex this independently verifies the two distinct
spectator/output weights \(1/2\) and \(1/3\) in (10).

The 271 exact checks additionally include independent integration of
every evaluated subset coefficient, distinct derivative labels,
the pointwise full Clifford cancellations before weighting,
exact meromorphic translation identities, every mass and ordinary
pole beta coefficient, and the actual external-auxiliary cancellation.

```
python stage30/chiral_auxiliary_derivatives.py --check
```

At \(r=s=0\), (4)--(9) reproduce every nonzero term of
[the undifferentiated auxiliary-pair calculation](chiral_auxiliary_pairs.md),
and (12) reproduces its two nonzero ordinary scalar-source poles.
The all-word proof uses the original delta propagator, unchanged
full source Ward numerators, null Gaussian pairings, and evaluated
simplex/beta integrals.  The finite replays are independent checks
of that proof, not an extrapolation in derivative length.

The completed sectors are the two-Yukawa, zero-mass base kernels and
the one-Yukawa, one-mass base kernels, each attached to an actual
auxiliary mass or cubic vertex, together with the displayed
one-Yukawa ordinary source-pole families.  Further mass insertions,
higher-field base kernels permitted by added derivative dimension,
positive gauge degree, other original BV generators, and the jointly
normalized full physical \(Q_1,Q_2,Q_3\) remain separate calculations.
