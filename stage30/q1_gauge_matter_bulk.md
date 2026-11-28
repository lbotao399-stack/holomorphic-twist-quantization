# The complete ordinary bulk auxiliary/fermion Ward coefficient

The original one-loop gauge/matter graphs with external
\(F^i(-p)\) and the complete continued matter spinor \(\Psi_j(p)\)
give

\[
\begin{aligned}
\boxed{\;
\frac{\sqrt2 g^2}{2}
\sum_A F^i(-p)\Xi^TC_d
\left[-2\epsilon\,\bar{\slashed p}
      -(2+2\epsilon)\hat{\slashed p}\right]
(\rho_A^{\rm A}\rho_A^{\rm V})_i{}^j\Psi_j(p)
\;}
\end{aligned}
\tag{1}
\]

multiplied by the exact scalar bubble

\[
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}.
\tag{2}
\]

Here the already defined original matrices are
\(\rho_A^{\rm A}=(\rho_A+\rho_A^T)/2\) and
\(\rho_A^{\rm V}=(\rho_A-\rho_A^T)/2\).
The \(F\) index is first and the barred-fermion index is second
in the matrix product in (1).  This order matters when reading the
finite counterterm condition below.

The physical barred finite breaking is therefore exactly

\[
\boxed{
-\frac{\sqrt2 g^2}{16\pi^2}
\sum_A F^i(-p)\Xi^TC_d\bar{\slashed p}
(\rho_A^{\rm A}\rho_A^{\rm V})_i{}^j\Psi_j(p).
}
\tag{3}
\]

The full external-hatted pole is also retained:

\[
-\frac{\sqrt2 g^2}{16\pi^2\epsilon}
\sum_A F^i(-p)\Xi^TC_d\hat{\slashed p}
(\rho_A^{\rm A}\rho_A^{\rm V})_i{}^j\Psi_j(p).
\tag{4}
\]

No external hatted momentum is removed in (1), and neither auxiliary
field has been eliminated.  The finite identity (3) fixes a
four-coefficient bulk combination.  It does not by itself fix the
finite bulk combination entering the composite source.

## 1. All original bubbles

The ordinary graphs are precisely the following:

| Original vertices | Ordinary amplitude | Labelled matchings |
| --- | --- | ---: |
| Two matter/vector vertices | Matter self-energy | 4 |
| \(\bar F^\ddagger V\Psi\) and matter/vector | Auxiliary-antifield/matter | 2 |
| The two gauge-Yukawa vertices | Matter self-energy | 1 |
| \(\bar F^\ddagger\lambda\bar\phi\) and antichiral gauge Yukawa | Auxiliary-antifield/matter | 1 |

The four matter/vector matchings retain the original expansion factor
\(1/2!\) and both Majorana factors \(1/2\).  The two distinct
vertices in each of the other families have their two orders cancel
the expansion factorial.  The nonlinear auxiliary transformation is
the original one; in the general representation its relevant ordered
term is

\[
-2ig\,(\Xi^TC_d\Lambda^A)
 (\rho_A)^j{}_i\bar\phi_j\bar F^{\ddagger i}.
\tag{5}
\]

Its dual matrix order is not replaced by the adjoint formula after
the colour contraction.

The internal original fermion has momentum \(k\), and the internal
vector or scalar has momentum \(p-k\).  The exact symmetry
\(k\mapsto p-k\) gives

\[
\int\frac{k_M\,d^{4-2\epsilon}k}
 {k^2(p-k)^2}
=\frac{p_M}{2}
\int\frac{d^{4-2\epsilon}k}{k^2(p-k)^2}.
\tag{6}
\]

Thus every full kernel below, including every external hatted
component, is evaluated without a momentum expansion.  Each displayed
kernel multiplies (2).

## 2. Ordinary gauge self-energy and the derivative-antifield bubble

With \(p\) on the second original external fermion, the complete
gauge self-energy matrix is

\[
\begin{aligned}
-\frac{ig^2}{2}C_d\sum_A\Bigg[
&\sum_{\mu=0}^{3}
\bar\gamma^\mu(\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})
\slashed p\,
\bar\gamma_\mu(\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})\\
&+\sum_m\hat\gamma^m\rho_A^{\rm V}
\slashed p\,\hat\gamma_m\rho_A^{\rm V}
\Bigg].
\end{aligned}
\tag{7}
\]

The original \(\bar F^\ddagger V\Psi\) vertex instead gives

\[
\begin{aligned}
\frac{\sqrt2g^2}{2}\Xi^TC_d\sum_A\Bigg[
&\sum_{\mu=0}^{3}
\bar\gamma^\mu(\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})
\slashed p\,
\bar\gamma_\mu(\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})\\
&+\sum_m\hat\gamma^m
 (\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})
\slashed p\,\hat\gamma_m\rho_A^{\rm V}
\Bigg].
\end{aligned}
\tag{8}
\]

In (8), the first hatted vertex contains the complete original
covariant derivative in \(Q_d\bar F\).  In (7), its axial
hatted Grassmann quadratic is identically zero.  This is the only
difference of the two brackets.

Apply \(Q_0\Psi|_F=-i\sqrt2\Xi F\) to (7), and retain the
original graded variation of the auxiliary-antifield term in (8).
Their common barred and vector-hatted matrix words cancel before
the scalar bubble is expanded.  The remainder is

\[
\frac{\sqrt2g^2}{2}\sum_{A,m}
F^i\Xi^TC_d\hat\gamma^m\gamma_5
\slashed p\,\hat\gamma_m
(\rho_A^{\rm A}\rho_A^{\rm V})_i{}^j\Psi_j.
\tag{9}
\]

The full Clifford identities are

\[
\sum_m\hat\gamma^m\bar{\slashed p}\hat\gamma_m
=-2\epsilon\,\bar{\slashed p},
\qquad
\sum_m\hat\gamma^m\hat{\slashed p}\hat\gamma_m
=-(2+2\epsilon)\hat{\slashed p}.
\tag{10}
\]

Since the original row \(\Xi^TC_d\) is left-chiral, (9) and
(10) give precisely (1), with the matrix order
\(\rho_A^{\rm A}\rho_A^{\rm V}\) unchanged.

## 3. Exact gauge-Yukawa cancellation

The gauge-Yukawa self-energy contains the original two chiral
vertex matrices and has no hatted slash between opposite chiral
slots.  Written as a full Majorana matrix, its kernel is

\[
\begin{aligned}
-ig^2 C_d\sum_A\Bigg[
&\frac{1+\gamma_5}{2}\bar{\slashed p}
 \frac{1-\gamma_5}{2}(\rho_A\rho_A)^T\\
&+\frac{1-\gamma_5}{2}\bar{\slashed p}
 \frac{1+\gamma_5}{2}(\rho_A\rho_A)
\Bigg].
\end{aligned}
\tag{11}
\]

These are the original action's chiral matrices.  Every output
spinor component remains in (11) and in the literal calculation.

The ordinary bubble with (5) and the antichiral gauge-Yukawa vertex
has kernel

\[
+\sqrt2g^2\Xi^TC_d\bar{\slashed p}
\frac{1-\gamma_5}{2}
\sum_A(\rho_A\rho_A)^T.
\tag{12}
\]

Its Wick sign includes moving the external matter fermion before
the external auxiliary antifield, as required by the original
action order.  The \(F\)-variation of (11) is exactly minus (12).
Thus the two original families cancel before any pole or finite
coefficient is separated.  Their cancellation does not use a
superfield wavefunction or an auxiliary equation.

## 4. The finite combination fixed by the bulk Ward identity

Read a relative finite coefficient as the matrix multiplying one
specified original tree term.  Use the usual action order: barred
or antifield index first and unbarred index second.  The four terms
relevant here are the matter fermion kinetic term, the
\(\Psi^\ddagger F\) transformation, \(\bar F F\), and the
barred derivative in \(\bar F^\ddagger Q_d\bar F\).

The exact finite restoration condition is

\[
\begin{aligned}
\Big[&
\text{relative finite fermion kinetic coefficient}
+\text{relative finite }\Psi^\ddagger F\text{ coefficient}\\
&-\text{relative finite }\bar F F\text{ coefficient}
-\text{relative finite }\bar F^\ddagger\partial\bar\psi
  \text{ coefficient}
\Big]^T
=\frac{g^2}{16\pi^2}\sum_A\rho_A^{\rm A}\rho_A^{\rm V}.
\end{aligned}
\tag{13}
\]

Equivalently, without the transpose on the left, the right side is

\[
-\frac{g^2}{16\pi^2}\sum_A\rho_A^{\rm V}\rho_A^{\rm A}.
\tag{14}
\]

The transpose follows from the explicit external order
\(F^i(-p)\bar\psi_j(p)\) in (1).  It is not optional for a
general complex representation.

There are no ordinary gauge-loop \(\bar F F\) or
\(\Psi^\ddagger F\) amplitudes at \(W=0\).  This fact does
not set either of their finite restoring coefficients to zero.
Equation (13) fixes their difference only together with the finite
fermion kinetic and auxiliary-antifield derivative coefficients.

## 5. Exact finite canonical freedom and joint BRST compatibility

A concrete finite canonical change exhibits the remaining freedom.
To first order in \(\hbar\), take

\[
\begin{aligned}
\bar F_i&\longmapsto\bar F_i
+\frac{\hbar g^2}{16\pi^2}\bar F_j
 \sum_A(\rho_A\rho_A^T)^j{}_i,\\
\bar F^{\ddagger i}&\longmapsto\bar F^{\ddagger i}
-\frac{\hbar g^2}{16\pi^2}
 \sum_A(\rho_A\rho_A^T)^i{}_j\bar F^{\ddagger j}.
\end{aligned}
\tag{15}
\]

The field and antifield transformations are inverse matrices, so
(15) preserves the full Batalin–Vilkovisky antibracket.  Every
original field is retained.  Any constant multiple of this
infinitesimal change has the same property.

The \(\bar F F\) coefficient changes by the displayed positive
matrix; the auxiliary-antifield derivative coefficient changes by
its negative.  The fermion kinetic and \(\Psi^\ddagger F\)
coefficients do not change.  Their four-term combination in (13)
is therefore unchanged.

For a matrix that does not commute with the representation, the
original gauge-BRST auxiliary-antifield vertex also changes.  Its
matrix shift is

\[
\frac{\hbar g^2}{16\pi^2}
\left[\sum_B\rho_B\rho_B^T,\rho_A\right].
\tag{16}
\]

This term is part of the same canonical change and cannot be omitted
while asserting gauge compatibility.  Transforming the complete
action by (15), including (16), preserves every already restored
BRST and supersymmetry identity.  It is not a change of the kinetic
term alone.

The completed source transforms at the same time by

\[
-\frac{i\sqrt2\hbar g^2}{16\pi^2}\bar\phi_i
 \sum_A(\rho_A\rho_A^T)^i{}_j\bar F^{\ddagger j}.
\tag{17}
\]

The new direct bulk source bracket is

\[
-\frac{i\sqrt2 g^2}{16\pi^2}\bar\phi_i
 \sum_A(\rho_A\rho_A^T)^i{}_jF^j,
\]

whereas the classical variation of (17), with its loop coefficient
read separately, is its opposite.  Their sum is zero.  The complete
source Ward operation is thus invariant under the joint canonical
change, while either isolated bulk or source coefficient moves.

## 6. What remains to determine the restored source coefficient

Combining the ordinary source result with its finite terms, the
coefficient of \(i\sqrt2\bar\phi_iF^j\) is

\[
\begin{aligned}
&\frac{g^2}{64\pi^2}
 \sum_A(\rho_A\rho_A+\rho_A\rho_A^T)^i{}_j\\
&\quad+
\left(\text{relative finite }\Psi^\ddagger F
      -\text{relative finite }\bar F F\right)^i{}_j\\
&\quad+
\left(\text{finite coefficient of }\bar\phi\psi_+
      -\text{finite relative coefficient of }
        i\sqrt2\bar\phi\bar F^\ddagger\right)^i{}_j.
\end{aligned}
\tag{18}
\]

The first line is calculated in `q1_gauge_matter_source.md`.
Equation (13) supplies the additional evaluated bulk constraint.
The complete ordinary gauge-source constraint, including its
internal-ghost box, is calculated in
`q1_gauge_matter_brst.md`.  These constraints must be combined with
the joint finite matter/current normalization and the remaining bulk
BRST counterterms.  No definite value for (18) is assigned by
declaring an uncomputed finite coefficient zero.

## 7. Reproduction

```bash
python stage30/q1_gauge_matter_bulk.py --check
```

The independent literal contractions retain all eight original
labelled bubbles.  Four complete open-matrix replays use two
constant hatted spinors and one or three hatted directions.  They
check 55,552 matrix entries, every external momentum direction,
both ordinary gauge kernels, both gauge-Yukawa kernels, and their
complete Ward sum.  The continued dimension in (1) and (10) is
symbolic, independently of those matrix realizations.  The exact
canonical-normalization identities and the induced gauge matrix
commutator are also checked.
