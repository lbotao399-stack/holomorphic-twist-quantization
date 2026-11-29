# Independent identities for every mass-quadratic derivative word

The [original all-word calculation](chiral_completed_pair_derivatives.md)
derives its coefficient from the full continued source kernel and
checks the first derivatives directly against the original breaking
graphs. This review checks the exact exchange, translation and
off-shell nilpotence consequences of the result.

The two source factors have lengths \(r,s\) and flavours \(i,j\).
Their exact local flavour coefficient, including its normalization, is

\[
-\frac{i\sqrt2\,r!s!}{16\pi^2(r+s+2)!}
\sum_{m,n,k}y_{kmn}
\left[
(r+1)\bar m^{im}m_{jn}
-(s+1)\bar m^{jm}m_{in}
+(r-s)\bar m^{im}\bar m^{jn}
\right]\psi_+^k .
\tag{1}
\]

All ordered derivatives displayed in the original result act on
the final \(\psi_+^k\) in (1).

## 1. Original source exchange

Exchanging both source factors sends \((i,r)\) to \((j,s)\)
and conversely. The common factorial is unchanged.
The first two terms in brackets change sign. The last does too:
\(r-s\) changes sign, while
\(\sum_{mn}y_{kmn}\bar m^{im}\bar m^{jn}\) is symmetric in
\(i,j\) by \(m\leftrightarrow n\).
Thus the complete coefficient has exactly the original odd-source
exchange sign. No flavour symmetrization of the first two terms
has been assumed.

## 2. Exact translation identity

Differentiating the product adds a derivative to either source
factor. For the first mass ordering the required identity is

\[
\frac{(r+2)!s!}{(r+s+3)!}
+\frac{(r+1)!(s+1)!}{(r+s+3)!}
=\frac{(r+1)!s!}{(r+s+2)!}.
\tag{2}
\]

The second mass ordering obeys its \(r\leftrightarrow s\)
version. For the two antiholomorphic masses it is

\[
\begin{aligned}
&\frac{(r+1-s)(r+1)!s!}{(r+s+3)!}
+\frac{(r-s-1)r!(s+1)!}{(r+s+3)!}\\
&=\frac{(r-s)r!s!}{(r+s+2)!}.
\end{aligned}
\tag{3}
\]

These are exact factorial identities for arbitrary nonnegative
integers \(r,s\). Since all zero-gauge-coupling derivatives commute
on the one output field, they also preserve every original ordered
dotted index.

For example the two one-derivative coefficients are

\[
\begin{aligned}
&-\frac{i\sqrt2}{96\pi^2}\sum_{m,n,k}y_{kmn}
\left[
2\bar m^{im}m_{jn}
-\bar m^{jm}m_{in}
+\bar m^{im}\bar m^{jn}
\right]\partial_{+\dot a}\psi_+^k,\\
&-\frac{i\sqrt2}{96\pi^2}\sum_{m,n,k}y_{kmn}
\left[
\bar m^{im}m_{jn}
-2\bar m^{jm}m_{in}
-\bar m^{im}\bar m^{jn}
\right]\partial_{+\dot a}\psi_+^k.
\end{aligned}
\tag{4}
\]

Their sum is the derivative of the zero-derivative result.
In particular a formula that omits the two-antiholomorphic-mass
term fails the individual original derivative calculation even
though that term cancels in the total derivative.

## 3. Independent off-shell nilpotence check

The exact classical mass partner has coefficient
\[
\begin{aligned}
-i\sqrt2\bar m^{im}
(\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}\bar\phi_m)
\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}
(\psi_+^j+i\sqrt2\bar F^{\ddagger j})
\\
+i\sqrt2\bar m^{jm}
(\partial_{+\dot b_1}\cdots\partial_{+\dot b_s}\bar\phi_m)
\partial_{+\dot a_1}\cdots\partial_{+\dot a_r}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i}).
\end{aligned}
\tag{5}
\]
The independently calculated one-mass open source map contributes
the factorial \((r+1)!s!/(r+s+2)!\) to the first term and
\((s+1)!r!/(r+s+2)!\) to the exchanged term.
Its auxiliary coefficient is therefore minus

\[
\frac{r!s!}{8\pi^2(r+s+2)!}\sum_{m,n,k}y_{kmn}
\left[
(r+1)\bar m^{im}m_{jn}
-(s+1)\bar m^{jm}m_{in}
+(r-s)\bar m^{im}\bar m^{jn}
\right]F^k,
\tag{6}
\]

with every original derivative retained. Equation (6) is exactly
the variation of (1) under \(Q_0\psi_+^k=i\sqrt2F^k\).
Thus the mass-quadratic coefficient satisfies
\(Q_0s_1+s_1Q_0=0\) off shell for every word length.
Adding an auxiliary-antifield completion to the output would remove
this required \(F^k\) contribution.

The exact retained hatted remainder is separately specified by
the meromorphic kernel in the original note. The tests above concern
the local coefficient and do not erase that remainder in a further
source insertion.
