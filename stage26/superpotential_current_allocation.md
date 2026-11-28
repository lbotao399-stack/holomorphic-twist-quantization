# Finite matching of the chiral flavour current

This calculation resolves one prerequisite identified in the internal
review of `dr_matter_current.py`: a vectorlike half-axial triangle is not
the bare BMHV triangle with two chiral gauge vertices.  A finite local
counterterm transfers the mixed anomaly to the flavour current while
preserving the dynamical gauge Ward identity.  It does **not** supply the
supersymmetric composite-source descent, and no score increase is
requested for this prerequisite.

## 1. Why the finite matching is necessary

Use the current packet's positive-chirality convention.  In the raw
chiral theory the two gauge vertices contain \((1+\gamma_5)/2\).
For denominators \(k^2,(k+p)^2,(k+p+q)^2\), its parity-odd hatted-square
numerator, at gauge indices \(0,1\), is

\[
-2\epsilon_{01\rho\sigma}k_\rho(p+q)_\sigma
-2\epsilon_{01\rho\sigma}p_\rho q_\sigma.
\]

The shift \(k\mapsto k-(x+y)p-yq\), with
\(x,y\ge0\) and \(x+y\le1\), gives

\[
-2(1-x)\epsilon_{01\rho\sigma}p_\rho q_\sigma,
\qquad
2\int_0^1dx\int_0^{1-x}dy\,[-2(1-x)]
=-\frac43.
\]

The corresponding vectorlike half-axial numerator is
\(-4\epsilon_{01\rho\sigma}p_\rho q_\sigma\).  The ratio is
exactly \(1/3\).  The raw chiral expression also has parity-even terms;
this note computes the mixed anomalous current allocation, not their
complete BMHV restoration.

## 2. Exact non-Abelian descent

Here \(A=-igV\) is the matrix-valued dynamical gauge connection one-form
with the representation matrices kept inside \(\operatorname{tr}_R\).
The scalar one-form \(B\) is the flavour-current source.  Products below
are wedge products with their displayed matrix ordering.  The exterior
derivative is denoted by \(d\), and
\(F_A=dA+A^2\).  The dynamical and flavour gauge variations are
\(\delta A=d\lambda+[A,\lambda]\) and \(\delta B=d\alpha\),
respectively.  The scalar parameter \(\alpha\) commutes with the matrices.

The exact fifth-degree transgression is

\[
d\operatorname{tr}_R
 \left(A(dA)^2+\frac32A^3dA+\frac35A^5\right)
=\operatorname{tr}_R F_A^3.
\]

Its gauge variation equals the exterior derivative of

\[
\operatorname{tr}_R\lambda\,d\left(A\,dA+\frac12A^3\right).
\]

Both identities are verified by the companion program in the free
matrix-valued exterior algebra, using only the graded cyclic trace.
For the full connection \(A+B\), the term linear in the flavour source
in this consistent gauge anomaly is therefore

\[
\frac1{24\pi^2}\int
 \operatorname{tr}_R\lambda
 \left(
  2dB\,dA+\frac12dB\,A^2
  -\frac12 B(dA\,A-A\,dA)
 \right).
\]

At \(B=0\), its flavour counterpart is

\[
\frac1{24\pi^2}\int\alpha\,
 \operatorname{tr}_R\left((dA)^2+\frac32dA\,A^2\right).
\]

The common normalization here is the positive-chirality triangle
normalization of `dr_matter_current.py`.  Reversing the current or
chirality convention reverses the common sign; it does not change the
relative coefficient or the counterterm calculation.

## 3. Finite counterterm and both variations

Add the following finite, local source term:

\[
\boxed{
-\frac1{24\pi^2}\int B\,
 \operatorname{tr}_R\left(2A\,dA+\frac32A^3\right).
}
\]

Its gauge variation, before integration by parts, is

\[
-\frac1{24\pi^2}\int B\,
 \operatorname{tr}_R
 \left(2d\lambda\,dA+\frac12d\lambda\,A^2\right).
\]

The sum with the mixed consistent gauge variation is precisely

\[
\frac1{24\pi^2}\int
d\left[
 B\operatorname{tr}_R
 \left(2\lambda\,dA+\frac12\lambda A^2\right)
\right],
\]

which vanishes for the compactly supported local variations used in the
source construction.  Thus this term removes the mixed anomaly from the
dynamical gauge Ward identity.  Pure dynamical gauge anomalies are
subject to the repository's separate anomaly-cancellation hypothesis.

Under the flavour variation, the finite term contributes

\[
-\frac1{24\pi^2}\int d\alpha\,
 \operatorname{tr}_R\left(2A\,dA+\frac32A^3\right)
=\frac1{24\pi^2}\int\alpha\,
 \operatorname{tr}_R\left(2(dA)^2+\frac92dA\,A^2\right).
\]

Adding the original consistent flavour anomaly gives

\[
\frac1{24\pi^2}\int\alpha\,
 \operatorname{tr}_R\left(3(dA)^2+6dA\,A^2\right)
=\boxed{\frac1{8\pi^2}\int\alpha\,\operatorname{tr}_R F_A^2}.
\]

The equality uses \(\operatorname{tr}_R A^4=0\), which follows from
graded cyclicity of four copies of a one-form.  In the current packet's
physical gauge-field convention this is the local density

\[
-\frac{g^2}{32\pi^2}
\operatorname{tr}_R
 \left(\epsilon^{\mu\nu\rho\sigma}
       F_{\mu\nu}F_{\rho\sigma}\right).
\]

At quadratic gauge-field order the consistent coefficient \(1\) receives
the finite shift \(2\), so the restored coefficient is \(3\).  This
accounts for the factor between the two triangle prescriptions in
Section 1.

The cubic coefficient in the counterterm matters.  Replacing
\(2A\,dA+\tfrac32A^3\) by twice the ordinary Chern–Simons three-form
\(2A\,dA+\tfrac43A^3\) leaves the nonzero flavour residual

\[
-\frac1{48\pi^2}\int\alpha\,
\operatorname{tr}_R(A^2dA).
\]

Thus a quadratic abelian computation alone does not fix the full
non-Abelian source matching; the cubic term above is necessary.

## 4. Verification and scope

Run

```bash
python stage26/superpotential_current_allocation.py
```

The output records ten passing exact algebraic checks, both explicit
total derivatives, the complete ordered trace words, and the nonzero
wrong-cubic-coefficient control.  No colour component is sampled and no
field component is discarded.  The physical normalization is inherited
from the independently evaluated current triangle; the calculation here
fixes its finite mixed-anomaly allocation.

This establishes a gauge-preserving flavour-current prescription through
its full non-Abelian anomalous terms.  The full chiral BMHV action,
parity-even restoring terms, the supersymmetric current multiplet, and
the \(\bar\phi\widehat\psi_+\) composite-source matching remain
separate tasks.  In particular this result does not certify E2 or E3.
