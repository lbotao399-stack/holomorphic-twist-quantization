# The missing incoming fermion source and the generic four-dimensional Ward check

The [previous three-propagator test](curvature-squared-bmhv-antifield-source.md)
failed because the incoming curvature-squared source map was incomplete.
Besides its \(\bar\phi\phi\) and \(\xi\bar\phi\,\bar\Psi^\ddagger\)
components it has an **ordinary \(\bar\Psi\Psi\) component**. For the
chosen chiral rigid generator it contributes through
\(s_\xi\bar\Psi\), not through \(s_\xi\Psi_L\). This contribution has
no integrated logarithmic local jet at finite heat scale, so that check
did not detect its omission. It is nonzero at generic momenta.

Use physical exterior momenta \(p,q\), \(a=k+p,\ b=q-k\) at the mark,
\(u=k^2,\ x=k\cdot p,\ y=k\cdot q,\ z=p\cdot q,\ c=a\cdot b\).
In strict four-dimensional formulas put
\(P=\not p,\ Q=\not q,\ K=\not k,\ A=K+P,\ B=Q-K\).
Keep the same off-shell auxiliaries and no background-field split.
Strip \(\hbar g^2 C_R b_0\bar\xi(\cdots)\Psi_L\) after the rigid
variation, \(b_0=i\sqrt2\).

## Signed original \(\bar\Psi\Psi\) triangle

Both legs of the marked \(O_F=F^a_{\mu\nu}F_a^{\mu\nu}/4\) are
vectors, so at this field and coupling degree the two ordinary
fermion currents are connected by a fermion spectator. There is
no fermion seagull. A loop with a mixed longitudinal marked leg
is killed by the separate transversality of the mark. A cubic
curvature mark with one ordinary cubic vertex would need an
exterior matter field at the mark in a bridge-free loop.

In position order take the left exterior \(\bar\Psi(p)\) at the
first terminal and right exterior \(\Psi(q)\) at the second.
The two currents have factors \(ig\) multiplying the indicated gamma
matrix. Their interior ordered pair is
\(\Psi(k),\bar\Psi(-k)\), with covariance \(-iK/k^2\).
Thus the current-current-covariance phase is \(+i g^2\);
there is no closed fermion trace, and the Majorana half disappears
on differentiating to the open physical current.
For the action source with positive sign, splitting the vector
covariance once across the Hessian cancels the ordinary negative
two-vertex cumulant sign. The kinetic variation in the
[physical Majorana convention](rigid-field-only-vector-restoration.md)
gives the Fourier substitution
\(s_\xi\bar\Psi(p)=-ib_0\bar\phi(p)\bar\xi P\) in this ordered kinetic
row. Consequently the signed normalized numerator is
\[
 N_{\Psi}=P K_{\mu\nu}(a,b)\gamma^\mu K\gamma^\nu
          =P(2cK+BKA).
\]
The second equality uses the four physical current indices and
\(\sum_\mu\gamma^\mu K\gamma^\mu=-2K\).
The denominator is \(k^2a^2b^2\). In BMHV the identical derivation
uses **full** \(c=a\cdot b\), but \(A,B,K\) in the spin word are
barred, since both physical currents and the interacting sterile
partner's physical propagator are barred in the chosen continuation.

At the previous analytic three-propagator test
\(p^2=q^2=1,\ z=0\), the transverse average gives
\[
 \langle N_\Psi\rangle
 =P\langle 2K+QKP\rangle
 =(-1+PQ)/2 .
\]
It cancels the earlier diagnostic exactly without changing the signs of
any of the other numerators.

## Generic transfer: cancellation before reduction to special kinematics

Use \(N_S,N_F\) of the [outgoing diagrams](curvature-squared-outgoing-matter-source.md)
with their common overall minus held outside. Give the seagull the
common denominator by multiplying its numerator by \(u\).
The signed incoming-minus-outgoing numerator in four dimensions is
\[
 {\cal N}=
  4[c z-(z-x)(z+y)]
  +2[-cPQ+(z-x)AQ]+N_S+N_F+N_\Psi+3uc.
\]
Here the first two terms are the incoming scalar exchange and the free
variation of the incoming antifield term. To reduce, group the
antifield and \(N_S\), giving \(-2c PK+2(z-x)AK\).
Use \(AK=PK+u\), \(BAKA=2(u+x)BA-a^2 BK\),
and \(P Q K P=2xPQ-(2zP-p^2Q)K\) in \(N_\Psi\).
Collecting in \(1,PK,QK,PQ\) yields the polynomial identity
\[
  {\cal N}=u\,[z-x-y+(P+Q)K-PQ].
\]
Thus the three-propagator denominator cancels at **generic** \(p,q,k\),
not just on the stated complex cut. On the remaining two-edge
denominator \(a^2 b^2\), the reflection \(k\mapsto q-p-k\)
exchanges \(a,b\). Substituting the reflection mean gives
\[
 z-\tfrac12(q^2-p^2)+(P+Q)(Q-P)/2-PQ=0 .
\]
Equivalently the residual integrand is exactly reflection-odd. This
proves the nonlocal four-dimensional primitive Ward cancellation
when the two-edge expression is integrated in a shift/reflection
compatible prescription. It does not equate the separate three-edge
and two-edge regulator profiles in an original-edge cutoff: they
differ by contact terms. Likewise the hats and the factor \(d-1\)
in the literal BMHV seagull must still be carried through the regulated
integration before making a finite cross-scheme statement.

## Check of the zero local finite-scale contribution

This additional graph starts at first exterior degree.
Write \(m=(-t_1p+t_2q)/U\), \(U=t_0+t_1+t_2\) on the scalar
proper-time denominators with slots \(k,a,b\). In the numerator,
the terms through degree two are
\(-3u P K+2(y-x)PK+u(PQ-p^2)\).
The exact centered Gaussian covariance is \(\delta_{\mu\nu}/(2U)\);
through degree two the mean of the cubic vector \(k^2 k\) is \(3m/U\).
The resulting degree-two integrand including the Gaussian measure is
\[
 [ -9P\not m+3(PQ-p^2)]/U^3 .
\]
One cannot set the unintegrated expression to zero.
On a common finite proper-time cube \([\epsilon,L]^3\), permutation
symmetry gives \(\int m/U^3=(q-p)\int U^{-3}/3\).
The degree-two jet therefore integrates to zero for every
\(0<\epsilon<L\); there is no degree-zero jet. This explains why the
earlier local finite-scale to direct heat conversion passed even
though its incoming primitive list was incomplete at generic momenta.

[Replay](replay-curvature-squared-incoming-fermion.js) uses exact signed
Clifford products to check both the previous failing kinematics and
2,772 generic polynomial pinching cases. The regulated literal BMHV
finite terms and the full one-loop supercharge are not claimed here.
