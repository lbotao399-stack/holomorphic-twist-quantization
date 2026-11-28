# Review of the new gauge-matter auxiliary source coefficient

The ordinary source and source-generated antifield calculation in
[q1_gauge_matter_source.md](q1_gauge_matter_source.md) is consistent
with the explicitly stated original covariant-derivative continuation.
This review concerns that calculated loop contribution, not its still
required finite gauge and bulk normalization.

The distinction between the physical Majorana action and the
continued auxiliary transformation matters. In a hatted direction
the Grassmann quadratic form keeps only
\((\rho_A-\rho_A^T)/2\). The original covariant derivative of the
left-chiral matter component in the auxiliary transformation keeps
\(\rho_A\). Their difference is exactly

\[
\rho_A-\frac{\rho_A-\rho_A^T}{2}
=\frac{\rho_A+\rho_A^T}{2}.
\]

Varying the antisymmetric Majorana quadratic form gives two equal
labelled contributions and cancels its original factor \(1/2\).
The resulting hatted \(FV\Psi\) breaking consequently has the
coefficient \(+i\sqrt2g\) and the matrix displayed above. The
barred directions cancel before integration.

For the source loop, the scalar line fixes the order of the flavour
matrices. Its vertex supplies \(\rho_A\), while the breaking supplies
the symmetric matrix \((\rho_A+\rho_A^T)/2\). The product is
\(\rho_A(\rho_A+\rho_A^T)/2\), with no Hermitian conjugation and
no interchange of the two factors. The minus source-first Ward
sign gives the integrand in the author's equation (7).

The same result follows by varying the ordinary field triangle and
the source-generated \(\bar F^\ddagger\) triangle. The latter has
two dynamical endpoints at its action vertex, and is a genuine
one-particle-irreducible loop. Excluding it by the one-endpoint
argument for the explicit source antifield would be incorrect.

The remaining scalar numerator is
\(\hat k\cdot(\hat k+2\hat p+\hat q)\). Its Gaussian contraction
has \(-\epsilon\Gamma(\epsilon)\) times the simplex measure. The
simplex area \(1/2\) gives the exact local factor
\(-1/(32\pi^2)\). Combining the sign and the actual matrix order
therefore gives

\[
\frac{i\sqrt2g^2}{64\pi^2}
\sum_A\bar\phi_j
(\rho_A\rho_A+\rho_A\rho_A^T)^j{}_lF^l.
\]

The finite nonlocal external-hatted terms in the author's equation
(8) are also required. Neither that kernel nor the displayed
local coefficient vanishes for a general complex representation.
The expression vanishes identically when every \(\rho_A\) is
antisymmetric, which is a check rather than an assumption of the
calculation.

The ordinary loop absence of \(\bar FF\) and \(\psi^\ddagger F\)
does not fix their finite restoring counterterms. Such terms and
the matter source's ordinary gauge restoration alter this local
representative through their direct antibrackets. Consequently the
note correctly refrains from identifying the displayed value with
the restored general-theory \(Q_1\). The separate \(g^3\) gauge
source identity and the bulk supersymmetry identity must be solved
before that identification.
