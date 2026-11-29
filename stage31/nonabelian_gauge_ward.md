# Complete nonabelian gauge test of the original one-loop matter normalization

The finite counterterms already calculated in
[the two-point packet](../stage30/q1_gauge_matter_bulk_normalization.md),
[the interacting packet](../stage30/q1_gauge_matter_interacting_ward.md),
and [the gauge-generator packet](../stage30/q1_gauge_matter_generator.md)
cancel the complete order-\(g^3\), one-loop, antifield-free
\(c\Psi\Psi\) gauge breaking for arbitrary original representations.
This extends the earlier abelian test to nonabelian gauge groups. No
finite coefficient is adjusted in this comparison.

The calculation uses the original Feynman gauge at \(W=0\), with nonexceptional barred external
momenta. Both Majorana output indices remain open. The unexpanded
continued kernels, including external hatted momentum, are retained in
[the complete graph certificate](nonabelian_gauge_ward.json). Their full
finite external-hatted-momentum form factors are not evaluated here.
This closes one interacting gauge compatibility condition; it does not
complete all one-loop Ward identities or the physical \(Q_1\).

## 1. Original fields, momenta, and vertices

Keep the existing Majorana field \(\Psi\), charge-conjugation matrix
\(C_d\), and representation conventions

\[
\rho_A^{\rm V}=\frac{\rho_A-\rho_A^T}{2},\qquad
\rho_A^{\rm A}=\frac{\rho_A+\rho_A^T}{2},\qquad
G_A=\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A}.
\]

The external field order is
\(c^A(q)\Psi(p)^T\cdots\Psi(-p-q)\): \(p\) belongs to the
first displayed fermion. This fixes the signs of the counterterm
variations below. The original gauge-breaking vertices are

\[
\begin{aligned}
&-g c^A\Psi^TC_d\hat\gamma^m\gamma_5\rho_A^{\rm A}
                  \hat\partial_m\Psi,\\
&+\frac{g^2}{2}c^A V_m^B\Psi^TC_d\hat\gamma^m
 \left([\rho_B^{\rm A},\rho_A^{\rm A}]
 -\gamma_5\{\rho_A^{\rm A},\rho_B^{\rm V}\}\right)\Psi.
\end{aligned}
\tag{1}
\]

The ordinary vertices are

\[
\begin{aligned}
&\frac g2\Psi^TC_d
 (\bar\gamma^\mu G_B V_\mu^B+\hat\gamma^m\rho_B^{\rm V}V_m^B)\Psi,
\\
&-igF_{CBA}(p_{\bar c})_M\bar c^C V_B^M c^A.
\end{aligned}
\tag{2}
\]

The propagators are exactly

\[
-\frac{i\slashed kC_d^{-1}}{k^2},\qquad
\frac{\delta_{MN}}{k^2},\qquad
\langle c(k)\bar c(-k)\rangle=\frac1{k^2},\qquad
\langle\bar c(k)c(-k)\rangle=-\frac1{k^2}.
\tag{3}
\]

In particular the hatted-vector matter vertex in (2) has no axial
generator, including when its Majorana chain is traversed in reverse.

The species census checks all 64 ordered cubic pools, all eight
nonlinear-insertion pools, and both ordinary quartic pools. Its
nonzero original families are:

| Breaking insertion | Ordinary vertices | Original matchings |
|---|---|---:|
| First line of (1) | Two matter/vector vertices | 8 |
| First line of (1) | Matter/vector and ghost/vector | 4 |
| Second line of (1) | Matter/vector | 4 |
| Second line of (1) | Ghost/vector | 1 |

The identical matter/vector vertices retain their \(1/2!\) expansion
factor. Every Majorana vertex retains its original half; all Wick signs
are calculated before the two external fermions are differentiated.
Gauge-Yukawa, scalar, auxiliary, and pure-vector vertices have no cycle
of this breaking-insertion/output type. Self-contractions are scaleless
massless tadpoles. The complete full-momentum numerator, ordered flavour
word, denominator and routing of every one of these 17 graphs are in the
certificate. No numerator is reconstructed from a Ward-zero requirement.

## 2. Original local integral calculation

Each loop momentum and Lorentz index is continued. The formal hatted
dimension is the existing \(n=-2\epsilon\). For the logarithmic
ultraviolet coefficient, the rank-zero, rank-two and rank-four Gaussian
integrals have respectively the factors

\[
\frac{\Gamma(\epsilon)}{16\pi^2},\qquad
\frac{\Gamma(\epsilon)}{4(16\pi^2)}\delta_{MN},\qquad
\frac{\Gamma(\epsilon)}{24(16\pi^2)}
 (\delta_{MN}\delta_{RS}+\delta_{MR}\delta_{NS}+\delta_{MS}\delta_{NR}).
\tag{4}
\]

The common factor from the infrared Taylor mass and scale equals one
at \(\epsilon=0\). Every displayed breaking coefficient has a factor
\(n\), so that factor cannot contribute to the finite barred local
answer. It is not used as a physical massive amplitude. Both numerator
and denominator Taylor terms are included. For every routed denominator,

\[
\frac1{(k+p)^2}
=\frac1{k^2}-\frac{2k\cdot p}{(k^2)^2}
+\text{terms of external momentum degree at least two}.
\tag{5}
\]

Equation (5) states the Taylor coefficients used in (4), with all
denominators infrared regulated during this step. The local term has
external momentum degree one. The exact unexpanded denominators remain
in the graph certificate.

For example, the first family's four ordered flavour coefficients,
before the common \(\Gamma(\epsilon)\), are

\[
\begin{array}{c|c|c}
\text{flavour word}&\text{rightmost spinor factor}&\text{coefficient}\\\hline
\rho_B^{\rm A}\rho_A^{\rm A}\rho_B^{\rm A}&\gamma_5&in/2\\
\rho_B^{\rm A}\rho_A^{\rm A}\rho_B^{\rm V}&1&in/2\\
\rho_B^{\rm V}\rho_A^{\rm A}\rho_B^{\rm A}&1&in/2\\
\rho_B^{\rm V}\rho_A^{\rm A}\rho_B^{\rm V}&\gamma_5&i(n/2-n^2/4).
\end{array}
\tag{6}
\]

They multiply \(C_d\bar{\slashed q}\). Substituting
\(n=-2\epsilon\) and using
\(\lim_{\epsilon\to0}\epsilon\Gamma(\epsilon)=1\)
gives \(-i\) for each finite coefficient. The \(n^2\) contribution
remains in the continued coefficient and is not promoted to a finite
one-loop term.

## 3. All four finite action-insertion coefficients

The following coefficients multiply
\(g^3c^A(q)\Psi(p)^T\cdots\Psi(-p-q)/(16\pi^2)\).
They are action coefficients before the final differentiation of both
odd external fields. All sums over internal gauge indices are explicit.

The first family gives

\[
\begin{aligned}
-iC_d\bar{\slashed q}\sum_B\Big[&
\gamma_5(\rho_B^{\rm A}\rho_A^{\rm A}\rho_B^{\rm A}
         +\rho_B^{\rm V}\rho_A^{\rm A}\rho_B^{\rm V})\\
&+\rho_B^{\rm A}\rho_A^{\rm A}\rho_B^{\rm V}
 +\rho_B^{\rm V}\rho_A^{\rm A}\rho_B^{\rm A}\Big].
\end{aligned}
\tag{7}
\]

The second family, with its ghost on the ordinary vertex, gives

\[
iC_d\sum_{B,C}F_{CBA}\left[
 \frac{\bar{\slashed q}-\bar{\slashed p}}6
       \rho_C^{\rm A}\rho_B^{\rm A}
 -\frac{\bar{\slashed p}}2\gamma_5
       \rho_C^{\rm A}\rho_B^{\rm V}\right].
\tag{8}
\]

The third family gives

\[
\begin{aligned}
iC_d\bar{\slashed{(p+q)}}\sum_B\Big[&
 \rho_A^{\rm A}\rho_B^{\rm A}\rho_B^{\rm V}
 -\rho_B^{\rm A}\rho_A^{\rm A}\rho_B^{\rm V}\\
&-\gamma_5(\rho_A^{\rm A}\rho_B^{\rm V}\rho_B^{\rm V}
          +\rho_B^{\rm V}\rho_A^{\rm A}\rho_B^{\rm V})\Big].
\end{aligned}
\tag{9}
\]

The fourth family gives zero at barred external momenta: its sole
hatted loop vector is odd, and the external displacement has no hatted
component. Its full continued numerator is retained before this
integration statement.

The amputated kernel is obtained from each action coefficient by
subtracting its transpose with \(p\) replaced by \(-p-q\).
This is required by differentiation of the two original odd fields.
For the abelian specialization it doubles (7) to the previously
calculated \(-2ig^3C_d\bar{\slashed q}\gamma_5\rho^3/(16\pi^2)\).

## 4. Counterterms and universal cancellation

The ordinary kinetic counterterm is the negative of the calculated
axial finite remainder:

\[
\delta\Gamma_{\Psi\Psi}(p)
=\frac{ig^2}{16\pi^2}C_d\bar{\slashed p}
 \sum_B\left(G_B^2-(\rho_B^{\rm V})^2\right).
\tag{10}
\]

The ordinary three-point counterterm is the full open matrix in the
interacting Stage 30 packet, with its original Majorana half. The
gauge-generator counterterm remains

\[
\frac{g^3}{32\pi^2}c^A\sum_{B,C}F_{CBA}
 (G_C\gamma_5\rho_B^{\rm A}\Psi)^I\Psi_I^\ddagger.
\tag{11}
\]

With the external-momentum convention of this note, the two-point
counterterm contributes

\[
g\left[G_A^T\delta\Gamma_{\Psi\Psi}(p+q)
       +\delta\Gamma_{\Psi\Psi}(p)G_A\right].
\tag{12}
\]

The vertex contributes its contraction with \(iq_\alpha\).
The insertion (11) contributes minus one half of its two transposed
insertions into the original \(+iC_d\bar{\slashed p}\) kinetic
kernel. These signs follow directly from the graded variation of
\(\Psi^T\cdots\Psi\). The independently checked opposite convention
in the earlier abelian note attaches \(p\) to the other fermion;
mixing the two conventions would give an artificial residual.

Use only the original representation identities

\[
\begin{aligned}
\sum_C F_{CBA}\rho_C^{\rm V}
 &=[\rho_B^{\rm V},\rho_A^{\rm V}]
   +[\rho_B^{\rm A},\rho_A^{\rm A}],\\
\sum_C F_{CBA}\rho_C^{\rm A}
 &=[\rho_B^{\rm V},\rho_A^{\rm A}]
   +[\rho_B^{\rm A},\rho_A^{\rm V}].
\end{aligned}
\tag{13}
\]

After (7)–(12) and the existing vertex counterterm are added, the
remaining coefficient of \(C_d\bar{\slashed p}\) is exactly

\[
\begin{aligned}
i\sum_{B,C}F_{CBA}\Big[&\frac13(
 \rho_C^{\rm A}\rho_B^{\rm A}+\rho_B^{\rm A}\rho_C^{\rm A})\\
&+\frac{\gamma_5}{2}(
 \rho_C^{\rm A}\rho_B^{\rm V}+\rho_B^{\rm A}\rho_C^{\rm V}
 +\rho_C^{\rm V}\rho_B^{\rm A}+\rho_B^{\rm V}\rho_C^{\rm A})\Big]=0.
\end{aligned}
\tag{14}
\]

The coefficient of \(C_d\bar{\slashed q}\) is exactly

\[
\begin{aligned}
i\sum_{B,C}F_{CBA}\Big[&\frac76(
 \rho_C^{\rm A}\rho_B^{\rm A}+\rho_B^{\rm A}\rho_C^{\rm A})\\
&+\gamma_5(
 \rho_C^{\rm A}\rho_B^{\rm V}+\rho_B^{\rm A}\rho_C^{\rm V}
 +\rho_C^{\rm V}\rho_B^{\rm A}+\rho_B^{\rm V}\rho_C^{\rm A})\Big]=0.
\end{aligned}
\tag{15}
\]

Each zero follows by interchanging the dummy indices \(B,C\), using
\(F_{CBA}=-F_{BCA}\), with no commuting of representation matrices.
Neither an irreducibility assumption nor a symmetric-Casimir assumption
is used. Thus the complete calculated barred local Ward sum is zero for
every original representation.

## 5. Independent verification and scope

The independent replay uses literal 8-by-8 and 16-by-16 continued gamma
matrices on every open angular word. Its 286 distinct matrix checks
agree with the symbolic dimension calculation. It checks all 17 graphs
and 112 finite-coefficient identities after changing the loop routing
by \(k\mapsto k+2p-3q\). A separate
[analytic review](nonabelian_gauge_ward_review.md) re-expresses the
cancellation using \(\rho\) and \(\rho^T\), and independently derives
the graded momentum signs.

```bash
python stage31/nonabelian_gauge_ward.py --check
python stage31/nonabelian_gauge_ward_checks.py --check
```

The general need for source counterterms in nonabelian BMHV restoration
is documented in the primary calculation
[Bélusca-Maïto et al., JHEP 08 (2020) 024](https://arxiv.org/abs/2004.14398).
Its counterterms are not substituted for the original Majorana
amplitudes calculated here. The supersymmetry identities in other
channels, mixed gauge/superpotential sectors, arbitrary composite-source
contacts, and physical-current matching remain separate calculations.
