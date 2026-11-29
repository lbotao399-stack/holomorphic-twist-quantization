# Independent action and representation review of the nonabelian Ward result

This review checks the action-breaking vertices, momentum-order signs
of the finite counterterms, and the universal representation identity
in [the nonabelian calculation](nonabelian_gauge_ward.md). Its loop
input is the recorded original four-family angular calculation. It
does not independently integrate those graphs or replace the joint
physical-current calculation.

The coefficient considered is the one-loop local barred-momentum
\(c\Psi\Psi\) gauge Ward channel at order \(g^3\), with
\(p\) the momentum of the **first** original external fermion,
the second momentum \(-p-q\), and ghost momentum \(q\).
All original Majorana and flavour indices remain open. The original
matrices are those of Stage 30:

\[
\rho_A^{\mathrm V}=\frac{\rho_A-\rho_A^T}{2},\qquad
\rho_A^{\mathrm A}=\frac{\rho_A+\rho_A^T}{2},\qquad
G_A=\rho_A^{\mathrm V}+\gamma_5\rho_A^{\mathrm A}.
\]

## 1. Independent derivation of the original breaking vertices

The original gauge transformation is
\(s\Psi=-gc^AG_A\Psi\). The kinetic action and gauge vertex are

\[
\frac12\Psi^TC_d\gamma^M\partial_M\Psi,
\qquad
\frac g2\Psi^TC_d\gamma^M G_{B,M}\Psi V_M^B,
\]

where \(G_{B,\bar M}=G_B\) and
\(G_{B,\hat M}=\rho_B^{\mathrm V}\). The latter is required
by the original Majorana antisymmetry.

Move the odd ghost to the left before combining the two fermion
variations. The kinetic variation is

\[
-\frac g2c^A\Psi^T
\left(G_A^TC_d\gamma^M+C_d\gamma^MG_A\right)\partial_M\Psi
-\frac g2(\partial_Mc^A)\Psi^TC_d\gamma^MG_A\Psi.
\tag{1}
\]

The derivative-of-ghost variation of the gauge vertex adds
\(g(\partial_Mc^A)\Psi^TC_d\gamma^MG_{A,M}\Psi/2\).
The barred parts cancel. On a hatted direction,

\[
G_A^TC_d\hat\gamma^m+C_d\hat\gamma^mG_A
=2C_d\hat\gamma^m\gamma_5\rho_A^{\mathrm A}.
\]

The remaining derivative-of-ghost quadratic form has matrix
\(C_d\hat\gamma^m\gamma_5\rho_A^{\mathrm A}\), symmetric
under the complete spinor/flavour transpose. Its Grassmann quadratic
is zero. The original linear breaking is therefore exactly

\[
\boxed{-gc^A\Psi^TC_d\hat\gamma^m\gamma_5
\rho_A^{\mathrm A}\partial_m\Psi.}
\tag{2}
\]

With Fourier convention \(\exp(ikx)\), the derivative on the
second original fermion gives
\(-ig\hat{\slashed k}_{\mathrm{second}}\gamma_5
\rho_A^{\mathrm A}\). No additional action half belongs in (2).

For the interaction variation, the hat-index matrix after the vector
and both fermion transformations is

\[
\frac{g^2}{2}c^AV_{\hat m}^B\Psi^TC_d\hat\gamma^m
\left[F_{CBA}\rho_C^{\mathrm V}
-[\rho_B^{\mathrm V},\rho_A^{\mathrm V}]
-\gamma_5\{\rho_A^{\mathrm A},\rho_B^{\mathrm V}\}\right]\Psi.
\]

The original representation relation gives

\[
[\rho_B^{\mathrm V},\rho_A^{\mathrm V}]
+[\rho_B^{\mathrm A},\rho_A^{\mathrm A}]
=F_{CBA}\rho_C^{\mathrm V}.
\]

Thus the nonlinear breaking is

\[
\boxed{
\frac{g^2}{2}c^AV_{\hat m}^B\Psi^TC_d\hat\gamma^m
\left[[\rho_B^{\mathrm A},\rho_A^{\mathrm A}]
-\gamma_5\{\rho_A^{\mathrm A},\rho_B^{\mathrm V}\}\right]\Psi.}
\tag{3}
\]

Both matrices in (3) are antisymmetric under the full
Majorana/flavour transpose. The action half and its two original
fermion attachments are retained. The barred interaction variation
vanishes by \([G_B,G_A]=F_{CBA}G_C\). This independently
reproduces the two breaking vertices and their relative signs.

## 2. Two-fermion amputation fixes the momentum convention

For a word multiplying \(C_d\bar\gamma^\mu\gamma_5^k\),
complete transposition reverses its flavour order and contributes

\[
(-1)^{k+\text{number of factors }\rho^{\mathrm V}}.
\tag{4}
\]

Antisymmetrize the original two-fermion kernel by subtracting its
transpose after exchanging the external fermions. This sends \(p\)
to \(-p-q\) and keeps \(q\) unchanged. Consequently a term
linear in \(p\) adds \((p+q)\) times the reversed word and
sign (4); a term linear in \(q\) subtracts \(q\) times that
reversed word and sign. The independent program applies this rule to
every original angular word without importing the author's amputation.

## 3. Finite kinetic and gauge-generator counterterm signs

The earlier kinetic counterterm has amputated kernel

\[
\frac{ig^2}{16\pi^2}C_d\bar{\slashed p}
\sum_B[G_B^2-(\rho_B^{\mathrm V})^2].
\]

Vary its original Majorana action and use the first-fermion momentum
convention. In units \(g^3/(16\pi^2)\), its contribution is

\[
\boxed{
\begin{aligned}
iC_d\sum_B\Bigg\{\bar{\slashed p}
\Big(&[G_B^2-(\rho_B^{\mathrm V})^2]G_A
-G_A[G_B^2-(\rho_B^{\mathrm V})^2]\Big)\\
&-\bar{\slashed q}\,G_A[G_B^2-(\rho_B^{\mathrm V})^2]
\Bigg\}.
\end{aligned}}
\tag{5}
\]

The \(q\) term has the generator on the left. Moving it to the
right without changing which fermion carries \(p\) is not an
allowed convention change for noncommuting matrices.

The separate gauge-antifield calculation fixed the action term

\[
\frac{g^3}{32\pi^2}c^AF_{CBA}
(G_C\gamma_5\rho_B^{\mathrm A}\Psi)^I\Psi_I^\ddagger.
\]

Its finite variation of \(\Psi\) has the same positive
coefficient. Acting on the tree kinetic action and performing both
fermion amputations gives, in the same units,

\[
\boxed{
\begin{aligned}
-\frac i2C_d\sum_{B,C}F_{CBA}\Big[&
\bar{\slashed p}
\left(G_C\gamma_5\rho_B^{\mathrm A}
      +\rho_B^{\mathrm A}G_C\gamma_5\right)\\
&+\bar{\slashed q}\rho_B^{\mathrm A}G_C\gamma_5
\Big].
\end{aligned}}
\tag{6}
\]

Here the original transpose identity is

\[
(G_C\gamma_5\rho_B^{\mathrm A})^TC_d\bar\gamma^\mu
=C_d\bar\gamma^\mu\rho_B^{\mathrm A}G_C\gamma_5.
\]

The negative sign in (6) follows from the original kinetic variation
with \(p\) on the first external fermion. It is not chosen from
the desired loop cancellation.

For the vector counterterm the review independently uses the seven
ordered matter words and three structure-constant words of the
[separately calculated original action](../stage30/q1_gauge_matter_interacting_ward.md).
Its action half and the \(\partial c\) Fourier factor give the
vertex Ward contribution. Those finite coefficients are not fitted to
the new result.

## 4. Universal representation identity

The review expands every split matrix into \(\rho,\rho^T\)
and eliminates the structure constants using

\[
[\rho_B,\rho_A]=F_{CBA}\rho_C,
\qquad
[\rho_B^T,\rho_A^T]=-F_{CBA}\rho_C^T.
\tag{7}
\]

This gives a reduction independent of the split-vector/axial route in
the primary calculation. The following four polynomials vanish:

\[
\begin{aligned}
&\sum_B(\rho_B\rho_A\rho_B^T-\rho_A\rho_B\rho_B^T
-\rho_B\rho_B^T\rho_A^T+\rho_B\rho_A^T\rho_B^T)=0,\\
&\sum_B(\rho_B^T\rho_A^T\rho_B-\rho_A^T\rho_B^T\rho_B
-\rho_B^T\rho_B\rho_A+\rho_B^T\rho_A\rho_B)=0,\\
&[\rho_A,\sum_B\rho_B\rho_B]=0,\\
&[\rho_A^T,\sum_B\rho_B^T\rho_B^T]=0.
\end{aligned}
\tag{8}
\]

For example, the first left side is

\[
\begin{aligned}
\sum_B([\rho_B,\rho_A]\rho_B^T
-\rho_B[\rho_B^T,\rho_A^T])
&=\sum_{B,C}F_{CBA}(\rho_C\rho_B^T+\rho_B\rho_C^T)\\
&=0.
\end{aligned}
\]

The second follows by the transpose relation, and the last two by
antisymmetry of the structure constants in the original invariant
gauge metric. No irreducibility, real representation basis, or
equality of the Casimir matrix to its transpose is assumed.

After adding the original raw finite breaking and the actual kinetic,
vertex and gauge-generator counterterms, every ordered flavour
coefficient is precisely the combination below of the four zero
polynomials in (8). The common \(iC_d\) and the named barred
momentum/gamma matrix are removed:

| Tensor | First polynomial | Second polynomial | Third polynomial | Fourth polynomial |
|---|---:|---:|---:|---:|
| \(\bar{\slashed p}\) | \(1/12\) | \(-1/12\) | \(-1/12\) | \(1/12\) |
| \(\bar{\slashed p}\gamma_5\) | 0 | 0 | \(-1/4\) | \(-1/4\) |
| \(\bar{\slashed q}\) | \(7/24\) | \(-7/24\) | \(-7/24\) | \(7/24\) |
| \(\bar{\slashed q}\gamma_5\) | 0 | 0 | \(-1/2\) | \(-1/2\) |

Thus the specified local \(c\Psi\Psi\) remainder vanishes for
arbitrary representations, including reducible complex representations
in arbitrary unitary matter bases.

## 5. Reproduction and scope

```bash
python stage31/nonabelian_gauge_ward_review.py --check
```

The review reconstructs the three counterterm variations from their
original actions, performs both fermion amputations, expands into
original matrices and their transposes, and checks every ordered
cubic flavour coefficient in all four rows of the table. The recorded
original angular graph data are its only loop input.

This confirms the specified nonabelian local gauge Ward channel.
The remaining matter interaction identities, external hatted-momentum
amplitudes, anomaly cancellation conditions, composite/current
matching, and complete physical \(Q_1\) are not inferred.
