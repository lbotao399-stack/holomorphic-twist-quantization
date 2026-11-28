# The three original gauge-breaking families for the matter source

At one loop and coupling degree \(g^3\), the complete ordinary
action-breaking insertion into
\(\bar\phi_i\psi_+^i\), with local output
\(c^A\bar\phi_j\psi_+^l\), is

\[
\boxed{
+\frac{g^3}{32\pi^2}\,
c^A\bar\phi_j
\sum_B\left[
\rho_B\left[\frac{\rho_B+\rho_B^T}{2},\rho_A\right]
\right]^j{}_l\psi_+^l.
}
\tag{1}
\]

The ghost is written first in (1).  The source remains the completed
original source of `q1_gauge_matter_source.md`; its explicit
auxiliary-antifield part does not enter this zero-rigid-ghost,
antifield-free coefficient.  Equation (1) is ordinary breaking data
before finite bulk gauge-BRST and source counterterms are added.
It is not yet the restored gauge variation of the source.

Three original graph families are necessary.  In particular the
ghost in the breaking insertion can be internal.  The box in which
the external ghost comes from the ordinary ghost/vector vertex must
be included.

## 1. Original vertices and the complete census

Use the original symmetric and antisymmetric matrix parts already
defined in Stage 28:

\[
\rho_A^{\rm A}=\frac{\rho_A+\rho_A^T}{2},
\qquad
\rho_A^{\rm V}=\frac{\rho_A-\rho_A^T}{2}.
\]

The two original gauge-breaking vertices are

\[
\begin{aligned}
&-g c^A\Psi^TC_d\hat\gamma^m\gamma_5
 \rho_A^{\rm A}\hat\partial_m\Psi,\\
&+\frac{g^2}{2}c^A V_m^B\Psi^TC_d\hat\gamma^m
 \left([\rho_B^{\rm A},\rho_A^{\rm A}]
       -\gamma_5\{\rho_A^{\rm A},\rho_B^{\rm V}\}\right)\Psi.
\end{aligned}
\tag{2}
\]

Their signs and order are the original ones in
`stage28/chiral_recovery.md`.  The ordinary ghost vertex is
\(-ig F_{CBA}(p_{\bar c})_M\bar c^C V_B^M c^A\), with the
unchanged original ghost propagator.  The convention for the structure
constants is
\([\rho_B,\rho_A]=F_{CBA}\rho_C\).

The certificate enumerates all sixty-four ordered pairs of ordinary
cubic vertices with the first line of (2), all eight ordinary cubic
vertices with the second line, and both ordinary quartic vertices
with the first line.  The surviving local left-chiral output has
the following original families:

| Breaking | Ordinary vertices | External ghost | Labelled matchings |
| --- | --- | --- | ---: |
| Cubic | Scalar/vector and matter/vector | Breaking insertion | 4 |
| Quartic | Scalar/vector | Breaking insertion | 2 |
| Cubic | Scalar/vector and ghost/vector | Ordinary ghost/vector vertex | 2 |

The gauge-Yukawa boxes in the species census have a right-chiral
external matter slot.  The original vertex therefore gives no
\(\psi_+\) output.  Both quartic ordinary-vertex pools have no
one-particle-irreducible cycle of the requested species.

In the ghost box, one of the two matter attachments puts the hatted
derivative on the external matter field.  Its zeroth local Taylor
coefficient is zero.  The other attachment has the internal hatted
derivative and gives the contribution below.  This statement does
not discard the first graph's unrestricted nonlocal hatted kernel.

## 2. Literal signs and the finite coefficients

The source is odd.  Each source-first breaking graph has the minus
Ward sign, independently of its Wick permutation.  The external
ghost is then put before the external matter fermion.  The certificate
stores these permutations separately, together with both original
Majorana attachments and each original factor \(1/2\).

The exact local coefficients of the three families, in units of
\(g^3c^A\bar\phi_j\psi_+^l/(16\pi^2)\), are

\[
\begin{array}{c|l}
\text{Matter/vector box}&
\displaystyle\sum_B[\rho_B\rho_A^{\rm A}\rho_B^{\rm V}]^j{}_l
\\[2mm]
\text{Nonlinear breaking triangle}&
\displaystyle\frac12\sum_B
\left[\rho_B\left(
[\rho_B^{\rm A},\rho_A^{\rm A}]
-\{\rho_A^{\rm A},\rho_B^{\rm V}\}\right)\right]^j{}_l
\\[2mm]
\text{Ghost/vector box}&
\displaystyle\frac12\sum_{B,C}
F_{CBA}[\rho_B\rho_C^{\rm A}]^j{}_l.
\end{array}
\tag{3}
\]

The first box has a rank-four numerator.  Summing its three original
Gaussian metric pairings leaves

\[
(4-2\epsilon-4)(4-2\epsilon+2)\gamma_5
\]

on the vector matrix \(\rho_B^{\rm V}\), and zero on
\(\rho_B^{\rm A}\).  The original Wick coefficient is \(-2\).
The rank-four radial factor is
\(\Gamma(\epsilon)/(24\cdot16\pi^2)\), so its finite factor is

\[
\lim_{\epsilon\to0}
\frac{-2(-2\epsilon)(6-2\epsilon)\Gamma(\epsilon)}{24}=1.
\tag{4}
\]

The triangle has the rank-two factor \(-(-2\epsilon)\) and the
radial factor \(\Gamma(\epsilon)/(4\cdot16\pi^2)\), giving

\[
\lim_{\epsilon\to0}
\frac{-(-2\epsilon)\Gamma(\epsilon)}4=\frac12.
\tag{5}
\]

The ghost box has the complete rank-four numerator
\(-(4-2\epsilon-4)(4-2\epsilon+2)\gamma_5\), including the
antighost derivative and the original ghost propagator sign.  It gives

\[
\lim_{\epsilon\to0}
\frac{-(-2\epsilon)(6-2\epsilon)\Gamma(\epsilon)}{24}
=\frac12.
\tag{6}
\]

All matrices are evaluated before any external spinor contraction.
The integrated right-chiral output entries vanish; the remaining row
is precisely the original source's undotted \(+\) row, with the
entire hatted output row retained.

### Independent sign calibration

The same literal odd-slot convention reproduces the previously
computed ghost/barred-gaugino channel.  Its numerator Taylor term
gives, in Fourier space,

\[
\frac{\sqrt2 g^2}{16\pi^2}
\operatorname{tr}(\rho_A^{\rm A}\rho_B)
p_{+\dot a}c^A\bar\lambda^{B\dot a}.
\]

Its two denominator Taylor contractions sum to zero before the
Laurent expansion.  Transforming the displayed momentum back to a
derivative gives exactly

\[
-\frac{i\sqrt2g^2}{32\pi^2}
\left[\operatorname{tr}(\rho_A\rho_B)
     +\operatorname{tr}(\rho_A^T\rho_B)\right]
(\partial_{+\dot a}c^A)\bar\lambda^{B\dot a},
\]

with the sign in `stage28/chiral_recovery.md`.

## 3. Full ordered colour sum

The first two lines of (3) sum to

\[
\frac12\sum_B\rho_B[\rho_B^T,\rho_A^{\rm A}].
\tag{7}
\]

The internal-ghost colour sum in the third line is

\[
\begin{aligned}
\sum_C F_{CBA}\rho_C^{\rm A}
&=\frac{[\rho_B,\rho_A]+[\rho_B,\rho_A]^T}{2}\\
&=[\rho_B^{\rm V},\rho_A^{\rm A}]
  +[\rho_B^{\rm A},\rho_A^{\rm V}].
\end{aligned}
\tag{8}
\]

Combining (7) and one half of (8), in its actual order after
\(\rho_B\), gives

\[
\frac12\sum_B\rho_B[\rho_B^{\rm A},\rho_A],
\tag{9}
\]

which proves (1).  No two representation matrices have been commuted
without an explicit commutator identity.

For comparison, omitting the ghost box would give only

\[
-\frac{g^3}{64\pi^2}
c^A\bar\phi_j
\left[\rho_A,\sum_B\rho_B\rho_B^T\right]^j{}_l\psi_+^l.
\tag{10}
\]

The source polynomial
\(+g^2\bar\phi\sum_B(\rho_B^2+\rho_B\rho_B^T)\psi_+/(64\pi^2)\)
would cancel (10); its supersymmetry variation has the same sign as
the ordinary \(\bar\phi F\) coefficient.  Equation (10) is not
the complete answer, and this polynomial is not assigned as the
restoring source by the present calculation.

The independent representation check starts from the original real
three-dimensional adjoint matrices and changes basis by
\(\operatorname{diag}(1,i,1)\).  It verifies every external-generator
entry of (7)–(9), with a nonzero result in the changed basis.  The
real antisymmetric basis makes every \(\rho_B^{\rm A}\) vanish
and provides an exact zero control.

## 4. The finite normalization condition that remains

To restore the ordinary gauge source in a specified bulk prescription,
the finite direct bulk/source brackets must cancel (1):

\[
\begin{aligned}
&\left(S_{\rm fin}^{(1)},\,
 \bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right)
 \big|_{c\bar\phi\psi_+}
+(S,\delta\mathcal O_{\rm fin}^{(1)})
 \big|_{c\bar\phi\psi_+}\\
&\qquad=
-\frac{g^3}{32\pi^2}
c^A\bar\phi_j
\sum_B[\rho_B[\rho_B^{\rm A},\rho_A]]^j{}_l\psi_+^l.
\end{aligned}
\tag{11}
\]

The relevant finite bulk coefficients include the matter gauge-BRST
antifield vertices.  Their absence cannot be inferred from the
absence of an ordinary \(F\) wavefunction graph.  Similarly the
supersymmetry \(\bar\phi F\) representative depends on the
difference between the finite \(\psi^\ddagger F\) transformation
coefficient and the finite \(\bar F F\) coefficient, together with
the two corresponding source coefficients.  The \(F\bar\psi\)
bulk Ward identity also involves the finite fermion kinetic and
\(\bar F^\ddagger\partial\bar\psi\) coefficients.

Equation (11) is the calculated condition to be imposed after those
bulk coefficients are evaluated or jointly normalized.  No value
for the full recovered \(Q_1\) follows from dropping them.

## 5. Reproduction

```bash
python stage30/q1_gauge_matter_brst.py --check
```

The script evaluates the original four matter-box, two triangle,
and two ghost-box matchings with symbolic noncommuting representation
entries.  It independently sums the full rank-four Clifford matrices,
checks the known ghost/gaugino sign in all four momentum directions,
and verifies the complete colour rewrite in a non-real adjoint basis.
The formal dimension in (4)–(6) is retained exactly.  The finite matrix
replays at one and three hatted directions check the original matrix
identities and are not a fit of the dimensional coefficient.
