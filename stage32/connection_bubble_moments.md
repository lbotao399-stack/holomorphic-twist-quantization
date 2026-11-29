# Exact connection-source bubble moments for every ordered derivative suffix

The connection of an original ordered covariant derivative can leave
ordinary derivatives on either the internal fermion or the complete
connection/fermion factor. These are different momentum assignments.
The tensor integral below evaluates every internal-fermion word
without identifying those assignments. Source attachment signs and
colour factors are supplied by the separate
[original connection-source calculation](covariant_derivative_connection.md).

Keep the original Euclidean momentum \(p\), with full continued
\(p^2>0\), and all barred and hatted components of
\(\slashed p\). The original ordered derivative suffix has length
\(r\), with indices \(+\dot a_1,\ldots,+\dot a_r\).
An empty product is one, and a sum over an empty index set is zero.

## 1. Complete meromorphic tensor

\[
\boxed{
\begin{aligned}
&\left(\frac{e^{\gamma_E}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_{+\dot a_1}\cdots k_{+\dot a_r}\slashed k}
{k^2(k-p)^2}\\
&=\frac{e^{\gamma_E\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(r+1-\epsilon)\Gamma(1-\epsilon)}
{\Gamma(r+3-2\epsilon)}\\
&\quad\times\left[
(r+1-\epsilon)\slashed p
\prod_{j=1}^{r}p_{+\dot a_j}
-\frac{p^2}{2}\sum_{j=1}^{r}
\gamma_{+\dot a_j}\prod_{\substack{\ell=1\\\ell\ne j}}^r
p_{+\dot a_\ell}
\right].
\end{aligned}}
\tag{1}
\]

Here \(\gamma_{+\dot a}\) is the original gamma matrix contracted
with the same barred sigma vector that defines
\(k_{+\dot a}\). It is an open matrix, not an evaluated spinor
bilinear. The matrix \(\slashed p\) in (1) includes the full
hatted slash. Equation (1) is an identity of meromorphic
dimensionally regulated tensors; for high tensor rank the original
ultraviolet integral is not asserted to converge at
\(\epsilon=0\).

## 2. Gaussian derivation, including the metric term

Combine the denominators, with the parameter placed so that the
shift is \(k\mapsto k+xp\). The shifted denominator is
\((k^2+x(1-x)p^2)^2\). The exact rotational integrals are

\[
\begin{aligned}
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{(k^2+x(1-x)p^2)^2}
&=\frac{\Gamma(\epsilon)}{(4\pi)^{2-\epsilon}}
 [x(1-x)p^2]^{-\epsilon},\\
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_Mk_N}{(k^2+x(1-x)p^2)^2}
&=\frac{g_{MN}\Gamma(\epsilon-1)}
 {2(4\pi)^{2-\epsilon}}
 [x(1-x)p^2]^{1-\epsilon}.
\end{aligned}
\tag{2}
\]

Any two original holomorphic derivative directions have zero metric
pairing. Consequently a nonzero Gaussian term contains either no
covariance, or exactly one covariance pairing one derivative
momentum with the single open slash. A derivative can pair with
that slash; the zero metric between two derivative directions
does not remove this term.

The shifted-mean term has coefficient

\[
\Gamma(\epsilon)
\int_0^1 dx\,x^{r+1-\epsilon}(1-x)^{-\epsilon}
=\frac{\Gamma(\epsilon)\Gamma(r+2-\epsilon)
\Gamma(1-\epsilon)}{\Gamma(r+3-2\epsilon)}.
\tag{3}
\]

For each of the \(r\) possible covariances the coefficient is

\[
\begin{aligned}
&\frac{p^2\Gamma(\epsilon-1)}2
\int_0^1 dx\,x^{r-\epsilon}(1-x)^{1-\epsilon}\\
&=\frac{p^2\Gamma(\epsilon-1)\Gamma(r+1-\epsilon)
\Gamma(2-\epsilon)}{2\Gamma(r+3-2\epsilon)}\\
&=-\frac{p^2\Gamma(\epsilon)\Gamma(r+1-\epsilon)
\Gamma(1-\epsilon)}{2\Gamma(r+3-2\epsilon)}.
\end{aligned}
\tag{4}
\]

The last minus sign uses
\(\Gamma(\epsilon-1)=\Gamma(\epsilon)/(\epsilon-1)\)
and \(\Gamma(2-\epsilon)=(1-\epsilon)\Gamma(1-\epsilon)\).
Equations (3) and (4) prove (1) for every finite word. No fitting
of a finite list of derivative orders is involved.

## 3. Full strict pole and finite coefficient

The complete pole of (1) is

\[
\boxed{
\frac1{16\pi^2\epsilon}
\left[
\frac{\slashed p}{r+2}\prod_{j=1}^r p_{+\dot a_j}
-\frac{p^2}{2(r+1)(r+2)}
\sum_{j=1}^r\gamma_{+\dot a_j}
\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot a_\ell}
\right].}
\tag{5}
\]

After subtracting precisely (5), the finite coefficient at
\(\epsilon=0\) is exactly

\[
\boxed{
\begin{aligned}
\frac1{16\pi^2}\Bigg\{&
\left[
\frac{2\displaystyle\sum_{j=1}^{r+2}\frac1j
-\displaystyle\sum_{j=1}^{r}\frac1j
-\log\frac{p^2}{\mu^2}}{r+2}
-\frac1{(r+1)(r+2)}
\right]\slashed p\prod_{j=1}^r p_{+\dot a_j}\\
&-\frac{p^2}{2(r+1)(r+2)}
\left[
2\sum_{j=1}^{r+2}\frac1j-\sum_{j=1}^r\frac1j
-\log\frac{p^2}{\mu^2}
\right]
\sum_{j=1}^r\gamma_{+\dot a_j}
\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot a_\ell}
\Bigg\}.
\end{aligned}}
\tag{6}
\]

The extra rational term in the first line of (6) comes from the
factor \(-\epsilon\) in \(r+1-\epsilon\) multiplying the
pole. Omitting it would already give an incorrect first-connection
finite coefficient.

For the empty suffix, (1), (5) and (6) give respectively

\[
\begin{aligned}
&\frac{\slashed p}{2}
\frac{e^{\gamma_E\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)},\\
&\frac{\slashed p}{32\pi^2\epsilon},
\qquad
\frac{\slashed p}{32\pi^2}
\left(2-\log\frac{p^2}{\mu^2}\right).
\end{aligned}
\tag{7}
\]

For one derivative, the exact tensor before contraction with the
derivative's sigma vector is the rank-two bubble. In units of the
scalar bubble its two coefficients are

\[
-\frac{p^2g_{MN}}{4(3-2\epsilon)}
+\frac{(2-\epsilon)p_Mp_N}{2(3-2\epsilon)}.
\tag{8}
\]

Subtracting \(p_N\) times the vector bubble changes the second
coefficient to \(-(1-\epsilon)/[2(3-2\epsilon)]\), exactly
the independently derived \(k_M(k-p)_N\) tensor in
[the original quadratic packet](../stage30/chiral_quadratic.md).

## 4. Verification and use in the original source

```bash
python stage32/connection_bubble_moments.py --check
```

The certificate checks both all-length Gamma recurrences in
(3)–(4), all four original holomorphic metric pairings, thirteen
exact-rank Laurent controls, and both tensor coefficients of
\(k\mapsto p-k\) at each of those thirteen ranks. The latter
test keeps the scalar-moment term produced by
\(\slashed{(p-k)}=\slashed p-\slashed k\). It therefore
checks an endpoint exchange, not just the same parameter integral
written twice. It also verifies (7) and (8) independently of the
source graph program.

The two kinds of source attachment require different subsets of
derivative indices in (1). If the connection-bearing fermion is
internal, the derivatives preceding the connection act on its
combined vector/fermion momentum, and the derivatives following it
act on the internal fermion. If that fermion is the source's
external endpoint, the prefix instead carries the combined vector
and external-fermion momentum, while the other source factor can
carry internal derivatives. Their actual momentum signs are fixed
in the connection-source packet before (1) is used.

At coupling degree two, terms with two gauge connections at the
same local source produce polynomial massless one-propagator
tadpoles. Their dimensional integrals are zero for every finite
derivative word. This statement concerns those actual tadpoles;
it does not set the nonzero bubble pole (5) to zero. Higher-loop
self-energies, source partners and source-containing proper
counterterms require their own original graphs.
