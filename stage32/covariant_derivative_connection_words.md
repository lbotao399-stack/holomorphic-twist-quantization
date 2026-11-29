# Complete connection contribution for arbitrary ordered covariant words

Consider the original ordered source with finite word lengths \(r,s\),
whose derivative indices, in their original order, are
\(+\dot u_1,\ldots,+\dot u_r\) and
\(+\dot v_1,\ldots,+\dot v_s\):

\[
(D_{+\dot u_1}\cdots D_{+\dot u_r}\bar\lambda^A_{\dot a})
(D_{+\dot v_1}\cdots D_{+\dot v_s}\bar\lambda^B_{\dot b}).
\tag{1}
\]

An empty word is the identity; an empty product is one; an empty sum
is zero. The ordered output fields are
\(\Lambda_c^C(p),\Lambda_d^D(-p)\). The total source momentum is zero,
\(p^2\ne0\), and both barred and hatted components of \(p\) are retained.
The source embedding rows and original \(\exp(S/\hbar)\) convention
are those in [the first connection bubble](covariant_derivative_connection.md).

The formulas below give the complete one-loop order-\(g^2\)
**connection contribution** to this output block. They are obtained by
expanding the original source vertices before doing the loop integrals.
The separate ordinary derivative triangle must still be added to obtain
the whole ordinary source block. A complete physical charge also needs
the other output blocks and source Ward identities.

## 1. Exact original source-row identity

For the already fixed original sigma matrices,
\(\gamma_{b\dot u}=\sigma^R_{b\dot u}\bar\gamma_R\).
The tensors \(\epsilon^{bc}\) and \(\epsilon^{\dot a\dot u}\)
have the original Stage 25 convention \(\epsilon^{+-}=1\).
The two original sigma contractions in a barred source row give

\[
e_{\bar\lambda_{\dot a}}^T\gamma_{b\dot u}\gamma_{c\dot v}
=-4\epsilon^{\dot a\dot u}\epsilon^{bc}
e_{\bar\lambda_{\dot v}}^T,
\qquad
e_{\bar\lambda_{\dot a}}^T\gamma_{+\dot u}\gamma_{+\dot v}=0.
\tag{2}
\]

To obtain the first equality, the two sigma contractions use the original
kinetic identity \(C_d\gamma_R=(C_d\gamma_R)^T\). Their coefficients
are \(2i\epsilon^{\dot a\dot u}\) on the first undotted endpoint
and \(2i\epsilon^{bc}\) on the second; multiplication gives the
displayed \(-4\). The second equality uses \(\epsilon^{++}=0\).
This is an identity of the actual source row. Neither output spinor
is contracted with a chosen state.

The full Gaussian moment in
[the independent integral calculation](connection_bubble_moments.md)
contains a shifted-mean term and a covariance between one derivative
momentum and the open slash. The covariance ends on
\(e_{\bar\lambda_{\dot a}}^T\gamma_{+\dot u}\gamma_{+\dot v}\)
and therefore vanishes by (2), after the exact integration. The mean
contains \(\slashed p=\bar\gamma^N\bar p_N+\hat\gamma^N\hat p_N\);
its hatted part is nonzero and remains in every result below.

## 2. All source endpoints and momentum signs

The position \(j\) below is counted from the left of the relevant
ordered word. Exactly one covariant derivative is replaced by its
original connection vertex. All derivatives preceding it act on the
entire connection/fermion product; all derivatives following it act
on that fermion. In the direct output assignment, route the internal
fermion momentum as \(k\), the vector as \(p-k\), and the untouched
source fermion as \(-p\).

| Connection word | Internal source fermion | Derivatives acting on internal \(k\) | Derivatives acting on external \(p\), after signs | Derivative sign |
|---|---|---|---|---|
| First, position \(j\) | First | \(\dot u_{j+1},\ldots,\dot u_r\) | \(\dot u_1,\ldots,\dot u_{j-1};\dot v_1,\ldots,\dot v_s\) | \((-1)^s\) |
| First, position \(j\) | Second | \(\dot u_1,\ldots,\dot u_{j-1};\dot v_1,\ldots,\dot v_s\) | \(\dot u_{j+1},\ldots,\dot u_r\) | \((-1)^{r-1}\) |
| Second, position \(j\) | First | \(\dot u_1,\ldots,\dot u_r;\dot v_1,\ldots,\dot v_{j-1}\) | \(\dot v_{j+1},\ldots,\dot v_s\) | \((-1)^{s-1}\) |
| Second, position \(j\) | Second | \(\dot v_{j+1},\ldots,\dot v_s\) | \(\dot u_1,\ldots,\dot u_r;\dot v_1,\ldots,\dot v_{j-1}\) | \((-1)^r\) |

For the first and fourth rows, the combined connection/fermion momentum
is \((p-k)+k=p\). For the second and third it is
\((p-k)-p=-k\). This difference accounts for the different Gamma
arguments below. In particular, the derivatives preceding a connection
cannot always be assigned the external momentum.

There are \(r+s-1\) ordinary source derivatives in each row. Their
Fourier factors multiply the independently checked original Wick phase
to \(+i^{r+s}\) for the first connection word and
\(-i^{r+s}\) for the second. Full output exchange contributes
\((-1)^{r+s+1}\): one minus sign is fermionic, and
\((-1)^{r+s}\) comes from changing the signs of all external momentum
factors, including the open slash. Every exchanged colour and spinor
term is displayed separately below.

For arbitrary word length, the loop tensors are defined by first giving
the two denominators independent complex powers in a convergence
domain, performing the Gaussian and beta integrals, and meromorphically
continuing those powers to one. This avoids assuming a common absolute
convergence strip for the original ultraviolet integrals at large rank.
No auxiliary mass or momentum rearrangement changes their finite part.

## 3. Complete meromorphic connection contribution

The connection in the first ordered word contributes

\[
\begin{aligned}
&\frac{i^{r+s}g^2}{16\pi^2}e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon\Gamma(\epsilon)\Gamma(1-\epsilon)\\
&\quad\times\sum_{j=1}^r
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot u_\ell}\right)
\left(\prod_{\ell=1}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^s \frac{\Gamma(r-j+2-\epsilon)}{\Gamma(r-j+3-2\epsilon)}\Bigl[\\
&\qquad\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{BC}\sum_{x,y}F_{Axy}F_{Dxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^{r-1}\frac{\Gamma(j+s+1-\epsilon)}{\Gamma(j+s+2-2\epsilon)}\Bigl[\\
&\qquad\sum_xF_{AxD}F_{BxC}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{AxC}F_{BxD}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{3}
\]

The connection in the second ordered word contributes

\[
\begin{aligned}
&-\frac{i^{r+s}g^2}{16\pi^2}e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon\Gamma(\epsilon)\Gamma(1-\epsilon)\\
&\quad\times\sum_{j=1}^s
\left(\prod_{\ell=1}^r p_{+\dot u_\ell}\right)
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^{s-1}\frac{\Gamma(j+r+1-\epsilon)}{\Gamma(j+r+2-2\epsilon)}\Bigl[\\
&\qquad\sum_xF_{BxD}F_{AxC}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{BxC}F_{AxD}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^r\frac{\Gamma(s-j+2-\epsilon)}{\Gamma(s-j+3-2\epsilon)}\Bigl[\\
&\qquad\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{AC}\sum_{x,y}F_{Bxy}F_{Dxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{4}
\]

Equations (3) and (4) are to be added. All their spinor rows, colour
tensors, derivative positions and continued external momenta are kept.
There is no replacement of a partial derivative in an older loop result.

## 4. Complete strict pole

The pole from the connection in the first word is

\[
\begin{aligned}
&\frac{i^{r+s}g^2}{16\pi^2\epsilon}\\
&\quad\times\sum_{j=1}^r
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot u_\ell}\right)
\left(\prod_{\ell=1}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^s \frac{1}{r-j+2}\Bigl[\\
&\qquad\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{BC}\sum_{x,y}F_{Axy}F_{Dxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^{r-1}\frac{1}{j+s+1}\Bigl[\\
&\qquad\sum_xF_{AxD}F_{BxC}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{AxC}F_{BxD}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{5}
\]

The pole from the connection in the second word is

\[
\begin{aligned}
&-\frac{i^{r+s}g^2}{16\pi^2\epsilon}\\
&\quad\times\sum_{j=1}^s
\left(\prod_{\ell=1}^r p_{+\dot u_\ell}\right)
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^{s-1}\frac{1}{j+r+1}\Bigl[\\
&\qquad\sum_xF_{BxD}F_{AxC}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{BxC}F_{AxD}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^r\frac{1}{s-j+2}\Bigl[\\
&\qquad\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{AC}\sum_{x,y}F_{Bxy}F_{Dxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{6}
\]

Their sum is a polynomial of degree \(r+s\) in the full external
momentum. The strict source counterterm is the negative of that sum.
The original bubble has no proper ultraviolet subgraph for any finite
word, so no lower forest is omitted.

## 5. Complete finite part after strict subtraction

After subtracting (5), the finite contribution from the first word is

\[
\begin{aligned}
&\frac{i^{r+s}g^2}{16\pi^2}\\
&\quad\times\sum_{j=1}^r
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot u_\ell}\right)
\left(\prod_{\ell=1}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^s \frac{2\displaystyle\sum_{t=1}^{r-j+2}\frac1t-\displaystyle\sum_{t=1}^{r-j+1}\frac1t-\log\frac{p^2}{\mu^2}}{r-j+2}\Bigl[\\
&\qquad\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{BC}\sum_{x,y}F_{Axy}F_{Dxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^{r-1}\frac{2\displaystyle\sum_{t=1}^{j+s+1}\frac1t-\displaystyle\sum_{t=1}^{j+s}\frac1t-\log\frac{p^2}{\mu^2}}{j+s+1}\Bigl[\\
&\qquad\sum_xF_{AxD}F_{BxC}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{AxC}F_{BxD}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{7}
\]

After subtracting (6), the finite contribution from the second word is

\[
\begin{aligned}
&-\frac{i^{r+s}g^2}{16\pi^2}\\
&\quad\times\sum_{j=1}^s
\left(\prod_{\ell=1}^r p_{+\dot u_\ell}\right)
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^{s-1}\frac{2\displaystyle\sum_{t=1}^{j+r+1}\frac1t-\displaystyle\sum_{t=1}^{j+r}\frac1t-\log\frac{p^2}{\mu^2}}{j+r+1}\Bigl[\\
&\qquad\sum_xF_{BxD}F_{AxC}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{BxC}F_{AxD}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^r\frac{2\displaystyle\sum_{t=1}^{s-j+2}\frac1t-\displaystyle\sum_{t=1}^{s-j+1}\frac1t-\log\frac{p^2}{\mu^2}}{s-j+2}\Bigl[\\
&\qquad\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{AC}\sum_{x,y}F_{Bxy}F_{Dxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{8}
\]

The finite sums in (7) and (8) include the finite contribution obtained
when the \(-\epsilon\) in the Gaussian shifted mean multiplies its
pole. This term is already present in the upper limit of the second
finite sum; no additional rational term is left implicit.

## 6. Terms with two connections and verification

At the same order \(g^2\), two connections in the original source and
no action vertex leave one vector tadpole when the two gauginos are the
specified external fields. These source terms are retained. Their exact
Feynman-gauge vector numerator is

\[
\sum_R\sigma^R_{+\dot u}\sigma_{R,+\dot v}=0.
\tag{9}
\]

Derivatives on either connection add momentum polynomials and do not
alter this zero. Independently, the associated polynomial-weighted
massless one-propagator tadpoles vanish in dimensional regularization.
Thus (3) and (4) exhaust the connection contribution to this output
block at the stated loop and coupling order.

For \(r=s=0\), both sums are empty. For \((r,s)=(1,0)\) and
\((0,1)\), their Gamma coefficients reduce exactly to the first
connection bubble, their pole is its coefficient
\(1/(2\epsilon)\), and their finite coefficient is
\(1-\tfrac12\log(p^2/\mu^2)\), in units of \(1/(16\pi^2)\).
The two-derivative commutator independently tests the vector momentum
\(p-k\): the exact ratio of its mean to the scalar bubble is
\((1-\epsilon)/[2(3-2\epsilon)]\), with pole residue \(1/6\)
and finite coefficient \(5/18-\log(p^2/\mu^2)/6\).

The certificate integrates every term of the original ordered Leibniz
expansion separately before comparing with (3) and (4). For all word
pairs with each length from zero through four this gives 200 endpoint
integrations, 800 original action-orientation/output-exchange phase
checks, and 996 retained two-connection source terms. The general
dotted identity (2) is checked in 128 full row arrays with one and three
hatted directions and two original source states. The hatted mean rows
are independently verified to be nonzero.

The thirteen exact-rank Gamma controls agree with the independent
full-tensor integral packet. For nine total derivative lengths, the
connection terms also cancel separately for each open source row when
the original Leibniz sum forms a total derivative of the invariant
adjoint pair. That cancellation is a check, not a replacement of the
uncontracted colour result.

```bash
python stage32/covariant_derivative_connection_words.py --check
```

The proof is the original ordered Leibniz identity, the all-length
Gaussian/beta calculation, and the exact dotted source identity (2).
The finite-length controls verify the implementation; they are not an
extrapolation to all words. Higher-loop connection graphs, their
selfenergy/vertex/source forests, the other output fields, and the
physical quantum-charge Ward assembly remain separate calculations.
