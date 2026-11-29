# Every ordered derivative word in the one-Yukawa scalar Laplacian output

This calculation is in the original gaugeless BMHV theory. It fixes the
coefficient with one holomorphic or antiholomorphic Yukawa coupling,
zero mass degree, and one scalar output. The two original source factors
carry arbitrary ordered derivative words of lengths \(r,s\).
Since \(g=0\), the original \(D_{+\dot a}\) equals
\(\partial_{+\dot a}\) in this coefficient. No auxiliary field is
eliminated, and no external hatted momentum or spinor index is deleted.

Use the original strict source and classical-partner poles, with zero
independent homogeneous finite source and partner changes, as in the
[independent undifferentiated calculation](q3_chiral_pair_derivative.md).
The coefficient of the output with the four-dimensional barred
Laplacian is

\[
\boxed{
\begin{aligned}
&s_1\!\left[
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\phi^i\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})\right)
\right]_{\text{one Yukawa, zero mass degree}}
\\
&\quad=-\frac{i\sqrt2(r+1)!(s+1)!}
 {16\pi^2(r+s+3)!}
\left(\prod_{u=1}^{r}\partial_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}\partial_{+\dot b_v}\right)
\left[
y_{ijk}\bar\partial^2\phi^k
+\bar y^{ijk}\bar\partial^2\bar\phi_k
\right].
\end{aligned}}
\tag{1}
\]

The indices \(i,j\) are not summed; \(k\) is summed. The
Laplacian \(\bar\partial^2\) contracts the original four barred
derivative directions. Equation (1) is the finite local coefficient
with that barred tensor. The full continued hatted kernels, their
ordinary poles, and their finite momentum-dependent terms are given
below and are retained for further sewing. Other field outputs,
higher coupling degree, and other mass degrees are not assigned by
(1).

## 1. Original numerator before attaching derivative words

Let the output scalar carry momentum \(p\). The original source
scalar carries \(p-k\), and the original completed source fermion
carries \(k\). Their denominator is
\(k^2(k-p)^2\). The original Majorana contraction calculation gives
the action-breaking numerators

\[
\begin{aligned}
y_{ijk}\phi^k:\quad&
i\sqrt2\,y_{ijk}\phi^k\,
\hat k\cdot(\hat k-\hat p),\\
\bar y^{ijk}\bar\phi_k:\quad&
i\sqrt2\,\bar y^{ijk}\bar\phi_k\,
\left[\hat k\cdot(\hat k-\hat p)
      +\hat k\cdot\hat p\right]
=i\sqrt2\,\bar y^{ijk}\bar\phi_k\,\hat k^2.
\end{aligned}
\tag{2}
\]

Both antiholomorphic scalar attachments in the second line are
required. The derivative on the contracted scalar and the derivative
on the external scalar have different original momentum factors.
The companion calculation enumerates all original species pools and
the nine nonzero ordinary/partner/breaking contractions.

For arbitrary derivative words, it is not legitimate to drop an
antisymmetric barred numerator merely because its undifferentiated
bubble integral vanishes. Here the original ordinary source and its
two-fermion partner are combined first. Their complete
\(k_Mp_N\) tensors cancel pointwise, leaving
\(-\bar k^2\) in the antiholomorphic channel. The difference from
the second numerator of (2) is \(-k^2\). After the propagator
cancels, its integral is a polynomial massless tadpole for every
finite derivative word and is zero in dimensional regularization.
The holomorphic partner equals the first numerator of (2) directly.

This pointwise statement is checked independently in all original
barred/hatted momentum-index pairs, in four complete original
Clifford/state realizations. The hatted source state remains the
original one; no condition is imposed on an external field spinor.

## 2. Exact angular integration for arbitrary words

Feynman parametrization and the shift \(k=\ell+xp\) give

\[
k^2(k-p)^2
\quad\longrightarrow\quad
\left[\ell^2+x(1-x)p^2\right]^2,
\qquad 0\leq x\leq1.
\tag{3}
\]

The source word is

\[
\prod_{u=1}^{r}
 i\bigl((1-x)p-\ell\bigr)_{+\dot a_u}
\prod_{v=1}^{s}
 i\bigl(xp+\ell\bigr)_{+\dot b_v}.
\tag{4}
\]

Every nonconstant barred-loop term in (4) has zero Gaussian average:
an odd number of loop factors has odd parity, and every even pairing
contains the exact original identity

\[
\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0.
\tag{5}
\]

There is no mixed barred/hatted metric. The hatted numerator in (2)
therefore leaves the same conclusion intact. The surviving word is

\[
(1-x)^r x^s
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right).
\tag{6}
\]

The original hatted metric has trace \(-2\epsilon\), so its
radial Gaussian coefficient is exactly

\[
-\epsilon\,\Gamma(\epsilon-1)
\left[x(1-x)p^2\right]^{1-\epsilon}
=\frac{\epsilon\Gamma(\epsilon)}{1-\epsilon}
\left[x(1-x)p^2\right]^{1-\epsilon}.
\tag{7}
\]

The remaining two parameter moments are

\[
\begin{aligned}
\int_0^1 x^{s+1-\epsilon}(1-x)^{r+1-\epsilon}\,dx
&=\frac{\Gamma(s+2-\epsilon)\Gamma(r+2-\epsilon)}
        {\Gamma(r+s+4-2\epsilon)},\\
\int_0^1 x^{s+2-\epsilon}(1-x)^{r-\epsilon}\,dx
&=\frac{\Gamma(s+3-\epsilon)\Gamma(r+1-\epsilon)}
        {\Gamma(r+s+4-2\epsilon)}.
\end{aligned}
\tag{8}
\]

These equations prove the result for every finite ordered word.
Finite-word checks support the algebra; they are not extrapolated
to obtain the all-word result.

## 3. Complete continued Ward kernel

With the original dimensional integration normalization, the full
one-Yukawa scalar Ward kernel before its explicit hatted pole
subtraction is

\[
\boxed{
\begin{aligned}
&\frac{i\sqrt2e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(r+2-\epsilon)
      \Gamma(s+2-\epsilon)}
     {\Gamma(r+s+4-2\epsilon)}
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)
\\
&\quad\times\left\{
y_{ijk}\left[\frac{\epsilon p^2}{1-\epsilon}
                   -\hat p^2\right]\phi^k
+\bar y^{ijk}\left[\frac{\epsilon p^2}{1-\epsilon}
 +\frac{s+2-\epsilon}{r+1-\epsilon}\hat p^2\right]\bar\phi_k
\right\}.
\end{aligned}}
\tag{9}
\]

Here \(p^2=\bar p^2+\hat p^2\). Formula (9) keeps every positive
power of \(\epsilon\), not only its pole and finite terms. At
\(r=s=0\), it reproduces both different continued kernels of the
independent literal calculation.

The hatted pole of (9) is exactly

\[
\begin{aligned}
&\frac{i\sqrt2\hat p^2}{16\pi^2\epsilon}
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)
\\
&\quad\times\left[
-\frac{(r+1)!(s+1)!}{(r+s+3)!}y_{ijk}\phi^k
+\frac{r!(s+2)!}{(r+s+3)!}\bar y^{ijk}\bar\phi_k
\right].
\end{aligned}
\tag{10}
\]

After strict subtraction, the finite hatted term is

\[
\begin{aligned}
&\frac{i\sqrt2\hat p^2}{16\pi^2}
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)
\\
&\times\Bigg\{
\frac{(r+1)!(s+1)!}{(r+s+3)!}
\left[
1+\log\frac{p^2}{\mu^2}
-2\sum_{u=1}^{r+s+3}\frac1u
+\sum_{u=1}^{r+1}\frac1u
+\sum_{u=1}^{s+1}\frac1u
\right]y_{ijk}\phi^k
\\
&\qquad+
\left[
\frac{(r+1)!(s+1)!}{(r+s+3)!}
+\frac{r!(s+2)!}{(r+s+3)!}
\left(
-\log\frac{p^2}{\mu^2}
+2\sum_{u=1}^{r+s+3}\frac1u
-\sum_{u=1}^{r}\frac1u
-\sum_{u=1}^{s+2}\frac1u
\right)\right]\bar y^{ijk}\bar\phi_k
\Bigg\}.
\end{aligned}
\tag{11}
\]

An empty sum is zero. The finite barred term is

\[
\frac{i\sqrt2(r+1)!(s+1)!\bar p^2}
 {16\pi^2(r+s+3)!}
\left(\prod_{u=1}^{r}ip_{+\dot a_u}\right)
\left(\prod_{v=1}^{s}ip_{+\dot b_v}\right)
\left[y_{ijk}\phi^k+\bar y^{ijk}\bar\phi_k\right].
\tag{12}
\]

The original Fourier convention sends \(\bar p^2\) to
\(-\bar\partial^2\), giving (1). Equations (10)–(11) are not
discarded when (12) is stated.

## 4. Translation and independent checks

The derivative of the entire source is the sum of derivatives on
its two factors. This holds at every \(\epsilon\), because the
two parameter weights multiply (6) by \((1-x)+x=1\). For the
finite coefficient it reads

\[
\frac{(r+2)!(s+1)!}{(r+s+4)!}
+\frac{(r+1)!(s+2)!}{(r+s+4)!}
=\frac{(r+1)!(s+1)!}{(r+s+3)!}.
\tag{13}
\]

The hatted antiholomorphic coefficient obeys its own corresponding
identity with factorial numerators \((r+1)!(s+2)!\) and
\(r!(s+3)!\). Neither kernel is replaced by the other.

[The executable](chiral_derivative_laplacian.py) checks the
pointwise original ordinary Ward cancellation before derivative
integration, exact barred Gaussian words, both meromorphic
translation identities, and 91 independent pairs of ordinary and
logarithmic parameter moments through \(r+s=12\).
The original undifferentiated graph certificate is recorded by
its content hash.

```
python stage30/chiral_derivative_laplacian.py --check
```
