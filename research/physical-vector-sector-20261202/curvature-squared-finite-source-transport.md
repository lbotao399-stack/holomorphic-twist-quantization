# Finite-scale source transport in the curvature-to-matter Ward row

Use the same off-shell fields, chiral rigid ghost, and finite-transfer
\(O_F=F^a_{\mu\nu}F_a^{\mu\nu}/4\) as in the
[canonical heat cut](curvature-squared-canonical-heat-cut.md).
Every ordinary edge has time in \([\epsilon,L]\).
Let \(z=p\cdot q,\ \rho=p+q,\ P=\not p,\ Q=\not q\).
The results below concern the degree-zero and degree-two exterior jets of
the **ordinary primitive** source maps. Strip \(\hbar g^2 C_R/(4\pi)^2\)
in the scalar row and additionally the tree \(b_0=i\sqrt2\) and the exterior
\(\bar\xi,\Psi_L\) in its rigid descendant. No exterior equation of motion
is imposed and no finite local source counterterm is included in this table.

## 1. Incoming scalar exchange and seagull

The incoming [exchange numerator](curvature-squared-local-scalar-source.md)
is \(-4p_\mu K_{\mu\nu}(a,b)q_\nu\).
At degree two its centered Gaussian expectation is \(-6z/U\),
where \(U=t_0+t_1+t_2\) is the sum of the three times. The measure contributes
another \(U^{-2}\). Write \(I=\int_{[\epsilon,L]^3} U^{-3} \,d^3t\).
The exchange coefficient is \(-6Iz\).
For the seagull set \(U=t_1+t_2\) and center the vector momenta
to \(t_2\rho/U,\ t_1\rho/U\). Its Gaussian \(3a\cdot b\) is
\(3(-2/U+t_1t_2\rho^2/U^2)\) multiplied by
\(\exp[-(t_1t_2/U)\rho^2]\).
The resulting degree-zero term is \(-6\int U^{-3}\,d^2t\), and the
degree-two term is \(9M\rho^2\) for
\(M=\int_{[\epsilon,L]^2}t_1t_2 U^{-4}\,d^2t\).
The terms \(3M\) from the mean and \(6M\) from the exponential must both be kept.

With \(r=\epsilon/L\) and
\(D=\log(1/r)+3\log[(1+2r)/(2+r)]\), the exact results are
\[
  I=D/2,\qquad
  M=\tfrac16\left[\log\frac{(1+r)^2}{4r}+\tfrac12-\frac{2r}{(1+r)^2}\right],
  \qquad
  -6\int U^{-3}\,d^2t=-\tfrac3{2\epsilon}+\tfrac6{\epsilon+L}-\tfrac3{2L}.
\]
The first identity follows by the mixed third derivative of \(\log U\).
For the second use \(U^{-4}=\int_0^\infty u^3e^{-uU}du/6\)
after scaling all times by \(L\), doing the two \(t_i\) integrals first.

## 2. Outgoing physical triangles

Use the independently signed [outgoing triangles](curvature-squared-outgoing-matter-source.md),
so the total numerator in that notation is \(-N\).
Set \(U=t_0+t_1+t_2,\ m=(-t_1p+t_2q)/U,\ S=\not m\), and
\(\Delta=(t_0t_1p^2+t_0t_2q^2+t_1t_2\rho^2)/U^2\).
The centered covariance is \(\delta_{\mu\nu}/(2U)\).
The degree-zero Gaussian expectation of \(N\) is \(18/U^2\).
Before the overall sign and measure, the degree-two expectation
including the Taylor term from the exponential is
\[
 \frac1U\big[
  18m^2+3(6m\cdot p-4m\cdot q-2SP+2PS+QS)
  +3p^2+2z-8PQ-18\Delta\big].
\]
In particular the \(18m^2\) follows from
\(\langle(k^2)^2\rangle=6/U^2+6m^2/U+O(m^4)\);
the free spinor equation is not used to remove \(PQ\).
Set \(T=\int_{[\epsilon,L]^3}t_1t_2 U^{-5}\,d^3t\).
By permutation of the time variables,
\(\int t_i^2/U^5=(I-6T)/3\) and \(\int t_i/U^4=I/3\).
With the sign restored, the total degree-two coefficient is
\[
 (72T-3I)(p^2+q^2)+(72T-6I)z+3I\,PQ.
\]
For clarity the scalar derivative and spinor structures here arise in the
original triangles, not in a source convention chosen to enforce a Ward identity.

To evaluate \(T\), the Laplace representation of \(U^{-5}\) yields
\[
 24T=\int_0^\infty\frac{du}{u}
     \big[(1+ru)e^{-ru}-(1+u)e^{-u}\big]^2(e^{-ru}-e^{-u})
     =D+\frac{1+2r}{(2+r)^2}-\frac{r^2+2r}{(1+2r)^2}.
\]
The linear-in-\(u\) terms cancel exactly; the two pure-boundary quadratic
terms cancel one another, leaving the two terms displayed. Integrating
the degree-zero term gives
\(-18\int U^{-4}\,d^3t=
 -3[1/(3\epsilon)-3/(L+2\epsilon)+3/(2L+\epsilon)-1/(3L)]\).
There is no additional mixed-edge profile on these triangles.

## 3. The antifield component of the incoming source

Applying \(s\) only after projecting onto ordinary incoming scalar
fields misses a term. Let \(\chi\) be the barred physical fermion
component and \(\theta\) its even BV antifield. The incoming primitive
with exterior \(\bar\phi(p),\theta(q)\) and \(\xi\) uses the same two
ordinary vector and one scalar propagator as the incoming exchange.
The first vertex is the ordinary scalar current with exterior
\(\bar\phi\), the second is the rigid \(\theta\,s_\xi\chi\) connection
with exterior \(\theta\). The scalar variation in the chiral sector is
free-linear and cannot supply another such vertex. The mixed vector
propagators are longitudinal and killed at the mark.

For the ordered kinetic term \(\chi \gamma^\nu\partial_\nu\Psi_L\),
the flipped bracket gives \(s_0\theta=+\gamma^\nu\partial_\nu\Psi_L\);
indeed \(\{\chi,\theta\}=-1\) and the odd coefficient to the right of
\(\chi\) contributes the second minus in the product rule. The same
Majorana kinetic variation used in the [cut sign](curvature-squared-canonical-heat-cut.md)
gives \(s_\xi\chi=-b_0(\nabla_\mu\bar\phi)\bar\xi\gamma^\mu\)
on the gradient component. Its connection supplies \(+i b_0 g\);
\(s_0\theta(q)\) supplies \(+i Q\).
The scalar current, transverse to its mark momentum, supplies
\(-2g p_\mu\). Thus after the antifield variation the numerator in
the common units is \(+2p_\mu K_{\mu\nu}\gamma^\nu Q\). The Hessian
already includes both assignments of its vector slots. This sign
uses the ordinary connected three-vertex graph, with two bulk signs
multiplying to plus, not the canonical-cut BV sign.
Since \(\langle K_{\mu\nu}\rangle=(3/2U)\delta_{\mu\nu}+O((p,q)^2)\),
the resulting degree-two contribution is **\(+3I\,PQ\)**. This is an
explicit BV output before any on-shell restriction. It cancels the
outgoing ordinary \(+3I\,PQ\) in the commutator.

## 4. Conversion check and scope

The sign of the primitive source commutator is
\(s\zeta_L O_F-\zeta_L(sO_F)\). The diagram in section 3 belongs on its
first side, not to the bulk contact derivation.
After \(\epsilon/L\to0\), the incoming seagull and outgoing triangles have
degree-zero terms \(-3/(2\epsilon)+9/(2L)\) and
\(-1/\epsilon+11/(2L)\), respectively, up to \(O(\epsilon/L^2)\).
Their difference is \(-1/(2\epsilon)-1/L\).
At degree two, \(D=\log(L/\epsilon)-3\log2+o(1)\) and
\(24T=D+1/4+o(1)\). The incoming minus outgoing difference in
the basis \(\rho^2,p^2-q^2,z,PQ\), **including** the antifield term, is
\[
 \tfrac32\log2\,\rho^2+\tfrac34 z .
\]
It precisely converts the [finite-scale canonical cut](curvature-squared-canonical-heat-cut.md)
to the direct \(K_\epsilon-K_0\) jet, including the degree-zero power
coefficient before subtraction. This checks the heat prescription in
this channel. Keeping only ordinary field transport would instead
leave a spurious \(-3I\,PQ\) off shell.

This check compares the primitive graphs and the signed antifield
variation in one fixed heat prescription. It does not assert equality
of independently normalized heat and BMHV source differentials.
For that comparison the literal evanescent marking, bulk evanescent
sewing, and source counterterms (including antifield-source mixing)
must be assigned once and compared in the same prescription.
This calculation is restricted to the stated field and coupling
projection; it is not the complete untwisted one-loop supercharge.

[Replay](replay-curvature-squared-finite-source.js) independently
integrates the regulated two- and three-edge time moments at three
finite cutoff ratios.
