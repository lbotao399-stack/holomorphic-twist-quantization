# Independent abelian gauge check of the interacting matter counterterms

## Result and scope

For one original abelian gauge factor with
\(\rho^T=\rho\), the complete one-loop order \(g^3\) gauge Ward
channel with external \(c,\Psi,\Psi\) has finite remainder

\[
\boxed{-\frac{2ig^3}{16\pi^2}
C_d\bar{\slashed q}\gamma_5\rho^3.}
\]

Here \(q\) is the incoming ghost momentum and the two original fermion
momenta are \(p\) and \(-p-q\). The matrix has both original Majorana
spinor indices open. This finite expression is valid for arbitrary
nonexceptional barred external momenta. The exact original remainder
for unrestricted hatted external momenta is retained below.

The independently calculated finite counterterms in
`q1_gauge_matter_bulk_normalization.md` and
`q1_gauge_matter_interacting_ward.md` contribute respectively

\[
-\frac{ig^3}{16\pi^2}C_d\bar{\slashed q}\gamma_5\rho^3,
\qquad
+\frac{3ig^3}{16\pi^2}C_d\bar{\slashed q}\gamma_5\rho^3.
\]

Their complete sum is

\[
\boxed{(-2-1+3)\frac{ig^3}{16\pi^2}
C_d\bar{\slashed q}\gamma_5\rho^3=0.}
\]

This checks the abelian interacting gauge condition directly. It does
not use the supersymmetry Ward cancellation to choose either sign or
factor. Nonabelian ghost and vector-antifield terms are absent only
because their original abelian structure constants vanish. They remain
necessary in the general nonabelian calculation.

## Original amplitudes and graph completeness

In this original representation \(\rho^V=0\),
\(\rho^A=\rho\), and the original gauge matter vertex is

\[
\frac g2\Psi^TC_d\bar\gamma^\alpha\gamma_5\rho\Psi
V_{\bar\alpha}.
\]

The hatted kinetic term remains in every original propagator,
\(-i\slashed kC_d^{-1}/k^2\). It has not been replaced by a
four-dimensional propagator. The original gauge transformation is
\(Q\Psi=-gc\gamma_5\rho\Psi\).

The original graph census has the three-matter-vector family with 24
labelled triangles and the scalar-vector/holomorphic-Yukawa/
antiholomorphic-Yukawa family with one triangle. The matter-vector and
gauge-Yukawa self-energies both contribute. The three-vector,
gaugino-vector and ghost-vector vertices vanish by their actual
couplings. The corresponding matter gauge-antifield and
vector-antifield/ghost loop graphs also vanish by these couplings; no
finite coefficient is inferred from an absent graph.

The exact original matter-vector self-energy is

\[
-ig^2C_d\bigl[\bar{\slashed p}-2\hat{\slashed p}\bigr]
\rho^2B(p),
\]

where

\[
B(p)=\frac{e^{\gamma_E\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}.
\]

It follows from the full continued numerator

\[
\sum_{\bar m}\bar\gamma_m\gamma_5\slashed p
\bar\gamma_m\gamma_5
=2\bar{\slashed p}-4\hat{\slashed p}.
\]

## Exact gauge-Yukawa cancellation

The original holomorphic and antiholomorphic vertices, including their
dual representation placements, and the full gaugino propagator give
the two amputated self-energy numerators

\[
-2iC_d\frac{1+\gamma_5}{2}\slashed k
\frac{1-\gamma_5}{2}\rho^2,
\qquad
-2iC_d\frac{1-\gamma_5}{2}\slashed k
\frac{1+\gamma_5}{2}\rho^2.
\]

These are the chiral matrices already present in the original action.
Their sum is \(-2iC_d\bar{\slashed k}\rho^2\), even though the
original propagator supplied the full \(\slashed k\). Integrating
the original bubble gives \(-iC_d\bar{\slashed p}\rho^2B(p)\).

The scalar-vector vertex between these original Yukawa vertices is
\(i(2k-2p-q)_\alpha\rho\). Its contracted numerator satisfies the
full continued identity

\[
q\cdot(2k-2p-q)=(k-p)^2-(k-p-q)^2.
\]

The two original external Majorana amputations consequently give

\[
q_\alpha\Gamma_{\mathrm{Yukawa}}^\alpha
=g^3C_d\left[
\bar{\slashed p}B(p)
-\bar{\slashed{(p+q)}}B(p+q)\right]\gamma_5\rho^3.
\]

This cancels the complete gauge variation of the preceding Yukawa
self-energy. All hatted external components remain in its scalar
denominators. No local remainder is hidden in this cancellation.

## Full original matter-vector Ward remainder

The two original internal fermion momenta are
\(K_0=k+p\) and \(K_1=k+p+q\). The exact tree matrix identity is

\[
\bar{\slashed q}\gamma_5
=\slashed K_1\gamma_5+\gamma_5\slashed K_0
-(\hat{\slashed K}_1+\hat{\slashed K}_0)\gamma_5.
\]

Multiplying by the two original propagator numerators telescopes the
first two terms against the exact two self-energy contributions. The
remaining original matrix integral is

\[
\boxed{
ig^3C_d\sum_{\bar m}\int_k
\frac{\bar\gamma_m\gamma_5\slashed K_1
(\hat{\slashed K}_1+\hat{\slashed K}_0)\gamma_5
\slashed K_0\bar\gamma_m\gamma_5\rho^3}
{k^2K_1^2K_0^2}.}
\]

This is the unrestricted continued remainder. In particular, the
ordinary finite gauge-antifield normalization has not been used to
assert that it vanishes.

For barred external momenta, the complete numerator is exactly

\[
ig^3C_d\left[
4\hat k^2\bar{\slashed q}
-8(K_1\cdot K_0)\hat{\slashed k}\right]\gamma_5\rho^3.
\]

The second term is odd in the original hatted loop momentum and
integrates to zero at the stated external kinematics. This is an
integration parity identity; all external spinor indices remain open.

Combine the original denominators with
\(0\leq y\leq x\leq1\). Their scalar denominator is

\[
\Delta=x(1-x)p^2+y(1-y)q^2+2y(1-x)p\cdot q.
\]

For \(n=-2\epsilon\), the exact meromorphic barred-momentum result is

\[
\frac{2ig^3n}{16\pi^2}
e^{\gamma_E\epsilon}\mu^{2\epsilon}\Gamma(\epsilon)
C_d\bar{\slashed q}\gamma_5\rho^3
\int_0^1dx\int_0^xdy\,\Delta^{-\epsilon}.
\]

Since the original simplex area is \(1/2\), its complete finite
coefficient is the first boxed \(-2\) result. The original nonlocal
meromorphic dependence remains explicitly in this expression.

## Full hatted-momentum continuation

After shifting the loop momentum, use the original displacement vectors

\[
u=(1-x)p-yq,\qquad v=(1-x)p+(1-y)q.
\]

The complete continued Gaussian integral is

\[
\begin{aligned}
\frac{ig^3}{16\pi^2}e^{\gamma_E\epsilon}\mu^{2\epsilon}C_d
\int_0^1dx\int_0^xdy\sum_{\bar m}
\bar\gamma_m\gamma_5\Bigg\{&
\frac{\Gamma(\epsilon)}2\Delta^{-\epsilon}
\Big[-2n\slashed v\gamma_5
+(n-6)\hat{\slashed{(u+v)}}\gamma_5
-2n\gamma_5\slashed u\Big]\\
&+\Gamma(1+\epsilon)\Delta^{-1-\epsilon}
\slashed v\hat{\slashed{(u+v)}}\gamma_5\slashed u
\Bigg\}\bar\gamma_m\gamma_5\rho^3.
\end{aligned}
\]

In particular, its full local ultraviolet tensor is

\[
\frac{ig^3\Gamma(\epsilon)}{16\pi^2}C_d
\left[
n\bar{\slashed q}
-\frac{n+6}{3}(2\hat{\slashed p}+\hat{\slashed q})
\right]\gamma_5\rho^3.
\]

The hatted output has pole
\(-2ig^3C_d(2\hat{\slashed p}+\hat{\slashed q})
\gamma_5\rho^3/(16\pi^2\epsilon)\). The explicit linear-in-
\(n\) part contributes an additional finite coefficient
\(+2ig^3C_d(2\hat{\slashed p}+\hat{\slashed q})
\gamma_5\rho^3/[3(16\pi^2)]\). The full finite hatted amplitude
also contains the parameter integrals above; it is not identified with
this local coefficient alone.

## Original counterterm insertion check

The previously calculated two-point restoring kernel becomes

\[
\delta\Gamma_{\Psi\Psi}(p)
=\frac{ig^2}{16\pi^2}C_d\bar{\slashed p}\rho^2.
\]

The separate original three-point calculation gives

\[
\delta\Gamma_{\Psi\Psi V}^\alpha
=\frac{3g^3}{16\pi^2}C_d\bar\gamma^\alpha\gamma_5\rho^3.
\]

For example, its original ordinary angular coefficient is
\(-4+2n\), whereas the explicitly prescribed local normalization is
\(-(n+2)^2\). Their linear-in-\(n\) difference is six, giving
the displayed amputated coefficient three after the original radial
factor and Majorana action half. This coefficient was calculated before
the present gauge identity.

For an original two-fermion kernel, the gauge Ward variation in this
ordering is

\[
i q_\alpha\delta\Gamma_{\Psi\Psi V}^\alpha
-g\left[(\gamma_5\rho)^T\delta\Gamma_{\Psi\Psi}(p)
+\delta\Gamma_{\Psi\Psi}(p+q)\gamma_5\rho\right].
\]

The vertex term is \(+3ig^3C_d\bar{\slashed q}\gamma_5\rho^3/(16\pi^2)\);
the kinetic term is its \(-1\) counterpart. Together with the
separately computed raw \(-2\), this proves the local cancellation
without changing either finite normalization.

## Reproduction

```bash
python stage30/q1_gauge_matter_interacting_brst.py --check
```

The executable checks the original tree identity in every continued
momentum direction, the exact full self-energy numerator, the two
original Yukawa amputations and scalar inverse difference, the full
routed Ward cancellation with nonzero hatted external momenta, the
retained odd hatted numerator, every displacement direction in the
full Gaussian numerator, the integrated hatted ultraviolet tensor,
and the original counterterm variation. It uses one- and three-hat
Clifford realizations with every external Majorana matrix entry retained.
