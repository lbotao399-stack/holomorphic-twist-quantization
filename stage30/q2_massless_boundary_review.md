# Independent massless divergence and boundary calculation

The bare breaking and ordinary-source densities are compared directly,
before proper-subgraph counterterms. The original summed graph calculation
supplies their common colour, dotted and open hatted tensor. This review
checks the scalar integral independently; it imports no graph-summing module.

Use the original parameters (0<b,t<1), (y,z>0), (y+z<1). After
removing their common (i\Gamma(2\epsilon)) and the original measure,
the bare breaking minus (-i) times the ordinary source is the integral of

\[
\begin{aligned}
&z^\epsilon[b(1-b)]^{-\epsilon}
\left[y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
 +\frac{zt(1-t)p^2}{b}\right]^{-2\epsilon}\frac{1-b}{2}
\\[-2pt]
&\quad\times\Bigg\{
 \frac{t-t^2(1-b+bz)^2}{b}p^2
 +2t(1-b+bz)y\,p\cdot r-by^2r^2
\\
&\qquad+
 \frac{(\epsilon-1)+(3-\epsilon)b(1-z)}{z(2\epsilon-1)}
 \left[y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
 +\frac{zt(1-t)p^2}{b}\right]
\\
&\qquad-2t\left[\left(\frac{1-t}{b}+t(1-z)\right)p^2
 +y\,p\cdot r\right]\Bigg\}.
\end{aligned}
\]

Exact differentiation, independently in the three external invariants,
gives this density as

\[
\boxed{
\frac1{2(1-2\epsilon)}
\begin{pmatrix}\partial_b&\partial_y&\partial_z\end{pmatrix}
\left\{
 b^{-\epsilon}(1-b)^{1-\epsilon}z^\epsilon
 \left[y(1-y)r^2+z(1-z)t^2p^2+2yzt\,p\cdot r
 +\frac{zt(1-t)p^2}{b}\right]^{1-2\epsilon}
 \begin{pmatrix}b(1-b)/z\\by\\-b(1-z)\end{pmatrix}
\right\}.}
\]

Changing the original source sign fails this polynomial identity. This
check is made for arbitrary external invariants; no special momentum
assignment is used in the algebra.

## Boundary calculation with overlapping corners

For the evaluated massless amplitude, the external momenta are barred
and (p^2=r^2=(p+r)^2>0). The two hatted output indices remain open.
The denominator then has the exact positive decomposition

\[
\begin{aligned}
&y(1-y)p^2+z(1-z)t^2p^2-yztp^2+\frac{zt(1-t)p^2}{b}
\\
&=p^2\left[y(1-y-z)+z(1-y-z)t^2+yz(1-t+t^2)
 +\frac{zt(1-t)}b\right]
\\
&\geq \frac34p^2y(1-y),
\qquad
\geq \frac{p^2zt(1-t)}b.
\end{aligned}
\]

For the first inequality, subtracting its right side leaves precisely

\[
p^2\left[\frac14y(1-y-z)+yz\left(t-\frac12\right)^2
 +z(1-y-z)t^2+\frac{zt(1-t)}b\right]\geq0.
\]

Take real (1/2<\epsilon<1). The integrals of the absolute normal fluxes,
including the factor (1/[2(1-2\epsilon)]), obey the following bounds.
Each right side already includes integration over the other three
parameters, so it also bounds every overlapping boundary corner.

For a fixed (b) approaching zero,

\[
\frac{(p^2)^{1-2\epsilon}b^\epsilon(1-b)^{2-\epsilon}
 \Gamma(2-2\epsilon)^2}
 {2(2\epsilon-1)(1-\epsilon)(2-\epsilon)\Gamma(4-4\epsilon)}
\longrightarrow0.
\]

For a fixed (b) approaching one,

\[
\frac{(3p^2/4)^{1-2\epsilon}b^{1-\epsilon}(1-b)^{2-\epsilon}
 \Gamma(2-2\epsilon)\Gamma(2-\epsilon)}
 {2\epsilon(2\epsilon-1)\Gamma(4-3\epsilon)}
\longrightarrow0.
\]

For a fixed (z) approaching zero,

\[
\frac{(3p^2/4)^{1-2\epsilon}z^\epsilon(1-z)}{2(2\epsilon-1)}
\frac{\Gamma(2-\epsilon)^2}{\Gamma(4-2\epsilon)}
\frac{\Gamma(2-2\epsilon)^2}{\Gamma(4-4\epsilon)}
\longrightarrow0.
\]

For a fixed (y) approaching zero,

\[
\frac{(3p^2/4)^{1-2\epsilon}y^{2-2\epsilon}(1-y)^{2-\epsilon}
 \Gamma(2-\epsilon)^2}
 {2(2\epsilon-1)(\epsilon+1)\Gamma(4-2\epsilon)}
\longrightarrow0.
\]

On (y+z=1), the normal numerator is exactly

\[
by-b(1-z)=b(y+z-1)=0.
\]

There is no (t)-component of the divergence. Integrability at its two
endpoints is included in the first bound through
\(\Gamma(2-2\epsilon)^2/\Gamma(4-4\epsilon)\).

## Absolute convergence before analytic continuation

The preceding face limits can be used inside the integral. To verify
this, regard each absolute flux as a positive function of its own
normal coordinate. After multiplication by positive denominators, its
stationary equation has degree two in (b), two in (y), and three
in (z). It therefore has at most three, three and four monotone
intervals, respectively. Its total variation is bounded by that number
times its supremum.

The same positive denominator bounds give the following finite upper
bounds on the integrals of the absolute three derivatives:

\[
\begin{aligned}
\int|\partial_b(\text{normal flux})|
&\leq
\frac{3(p^2)^{1-2\epsilon}\Gamma(2-2\epsilon)^2}
 {2(2\epsilon-1)(1-\epsilon)(2-\epsilon)\Gamma(4-4\epsilon)},\\
\int|\partial_y(\text{normal flux})|
&\leq
\frac{3(3p^2/4)^{1-2\epsilon}\Gamma(2-\epsilon)^2}
 {2(2\epsilon-1)(2-\epsilon)\Gamma(4-2\epsilon)},\\
\int|\partial_z(\text{normal flux})|
&\leq
\frac{4(3p^2/4)^{1-2\epsilon}}{2(2\epsilon-1)}
 \frac{\Gamma(2-\epsilon)^2}{\Gamma(4-2\epsilon)}
 \frac{\Gamma(2-2\epsilon)^2}{\Gamma(4-4\epsilon)}.
\end{aligned}
\]

For the second bound, (1-y\geq z) and (1-2\epsilon<0) bound
the supremum by a constant times (z^{1-\epsilon}). For the first
bound the remaining endpoint powers are (z^{-\epsilon}) and
\([t(1-t)]^{1-2\epsilon}\). For the third they are
\([y(1-y)]^{1-2\epsilon}\). Every listed power is integrable in
the stated interval.

The divergence integral is consequently zero there. Its meromorphic
continuation, which is the original dimensional integral, is also zero.
Thus the supplied bare graph densities satisfy the exact identity at
the stated nonexceptional momenta. The original graph census, each
proper-subgraph residue and its outer massless integral require their
own calculation. This review does not substitute an identity for those
counterterm graphs and does not identify an ordinary amplitude with
the complete (Q_2).

## Extension to arbitrary nonexceptional barred momenta

The symmetric assignment is unnecessary for the vanishing divergence.
For arbitrary barred Euclidean momenta with
\(p^2>0\), \(r^2>0\) and \((p+r)^2>0\), the same denominator is
exactly

\[
\begin{aligned}
&y(1-y-zt)r^2+zt(1-y-zt)p^2+yzt(p+r)^2
+\frac{zt(1-t)p^2(1-b)}b\\
&\qquad\geq \min\{r^2,(p+r)^2\}\,y(1-y).
\end{aligned}
\]

To verify the inequality, subtract its right side. The exact remainder is

\[
\begin{aligned}
&y(1-y-zt)\big[r^2-\min\{r^2,(p+r)^2\}\big]
+yzt\big[(p+r)^2-\min\{r^2,(p+r)^2\}\big]\\
&\qquad+zt(1-y-zt)p^2+\frac{zt(1-t)p^2(1-b)}b\geq0.
\end{aligned}
\]

The second bound, by \(p^2zt(1-t)/b\), also remains valid: its
remainder is

\[
y(1-y-z)r^2+z(1-y-z)t^2p^2+yz(r+tp)^2\geq0.
\]

Thus every displayed face and absolute-derivative bound remains valid
after the exact replacement

\[
\frac{3p^2}{4}\quad\longmapsto\quad\min\{r^2,(p+r)^2\}>0.
\]

The bound involving only \(p^2\) is unchanged. The stationary
polynomials retain degrees two, two and three. These bounds also cover
collinear nonexceptional momenta; no positive lower bound on
\((r+tp)^2\) is assumed.

The supplied bare density identity therefore integrates to zero for
every such pair of barred external momenta, and at every
\(\epsilon\) by meromorphic continuation. This strengthens the
domain of the Ward comparison. It does not evaluate the two individual
general-momentum finite form factors or extend the numerator identity
to nonzero external hatted momenta.

## Reproduction

```bash
python stage30/q2_massless_boundary_review.py --check
```

The certificate records the unrestricted-invariant density identity,
its wrong-sign negative control, the positive decomposition, all five
integrated face bounds, and the three absolute-convergence bounds.
