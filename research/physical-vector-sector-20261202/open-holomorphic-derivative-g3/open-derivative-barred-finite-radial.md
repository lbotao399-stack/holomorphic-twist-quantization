# Barred radial finite terms in the same BMHV exterior space

This note fixes a separation of the ordinary barred finite contribution,
not a Ward test. It is for the primitive one-loop integrals of the
first relative holomorphic covariant derivative and applies equally
to the incoming and outgoing integrands.

Use Euclidean \(d=4-2\epsilon\), with the loop measure
\((e^{\gamma_{\mathrm E}}\mu^2/4\pi)^\epsilon
 d^d\ell/(2\pi)^d\). Combine the \(m\) massless propagators with
parameters \(x_i\) on the standard simplex \(\sum_i x_i=1\), and use
one independent transfer for each local source. If \(P_i\) are the
barred propagator routings, shift by \(\sum_i x_iP_i\) and define
\[
 \Delta(x)=\sum_i x_iP_i^2-\left(\sum_i x_iP_i\right)^2.
\]
For a monomial in \(2j\) barred loop components, Schwinger integration
gives \(2^{-j}\) times the sum of all barred delta pairings, multiplied
by
\[
 \frac{e^{\gamma_{\mathrm E}\epsilon}}{(4\pi)^2}
 \frac{\Gamma(m-j-2+\epsilon)}{\Gamma(m)}
 (\mu^2)^\epsilon\Delta(x)^{2+j-m-\epsilon}.
\]
There is no separate derivative of a \(d\)-dimensional angular
denominator in this expression. Computing radial and angular parts
with unit-sphere averages instead gives an angular denominator
\(d(d+2)\cdots(d+2j-2)\); the radial factor
\(\Gamma(d/2+j)/\Gamma(d/2)\) cancels it, yielding the same \(2^{-j}\).
For an explicitly hatted trace the factor linear in \(d-4\) remains
and multiplies the pole, as in the independently computed incoming
terms. It should not be generated a second time by expanding just
the angular normalization.

Put \(r=2+j-m\). For \(r=0,1,\ldots\), the remaining barred Laurent
expansion, with the powers of \(2\) and \(\Gamma(m)\) omitted, is
\[
 \frac{(-1)^r\Delta(x)^r}{r!(4\pi)^2}
 \left[\frac1\epsilon+H_r+\log\!\left(\frac{\mu^2}{\Delta(x)}\right)\right]
 +O(\epsilon),
 \qquad H_r=\sum_{k=1}^r \frac1k .
\]
Here \(H_0=0\). In particular the \(r=1\) integrand has a local
finite \(-\Delta(x)\) contribution, not \(+\Delta(x)\). For \(r<0\)
there is also a finite barred term even though there is no pole.
The simplex measure for \(m\) unit denominators supplies \(\Gamma(m)\)
before loop integration. The variance \(\Delta(x)\) depends on the
routings; equality of integrated ordinary UV poles does not imply
cancellation of the logarithms at general source transfer. Nor does
it test the \(r<0\) integrals. Any finite matching must account for
these terms or show their cancellation before interpreting the local
explicit hatted source residual.
