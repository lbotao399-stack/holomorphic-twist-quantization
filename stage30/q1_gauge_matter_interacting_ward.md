# Original interacting F–fermion–vector Ward channel

## Calculated coefficient and scope

For the original off-shell theory at \(W=0\), the one-loop order
\(g^3\) Ward channel with external
\(F(-p-q),\Psi(p),V_A^\alpha(q)\) has the finite barred-vector local
coefficient

\[
\boxed{
\frac{i\sqrt2g^3}{16\pi^2}
\Xi^TC_d\bar\gamma_\alpha
\left[
\sum_B\rho_B^A\rho_A\rho_B^V
+\frac12\sum_{B,C}F_{BCA}\rho_B^A
(\rho_C^A-3\rho_C^V)
\right].}
\]

The external fields and the original flavour-row contraction multiply
this displayed coefficient. The already fixed representation conventions
are
\(\rho_B^V=(\rho_B-\rho_B^T)/2\) and
\(\rho_B^A=(\rho_B+\rho_B^T)/2\). Superscript \(A\) on \(\rho_B^A\)
denotes its symmetric part; the subscript \(A\) on \(\rho_A\) labels
the external gauge generator. No representation matrices are commuted.

This coefficient is generally nonzero. In the original fundamental
\(SU(2)\) representation \(\rho_A=-i\sigma_A/2\), the matrix in
brackets equals

\[
-\frac34\rho_1,\qquad+\frac12\rho_2,\qquad-\frac34\rho_3
\]

for the three external generators. The two-point normalization alone
therefore does not specify or verify this interacting channel.

The calculation below supplies the complete original species census,
full continued momentum kernels, the retained hatted-vector pole, and
the two individual finite vertex remainders. It also specifies a local
extension of the earlier two-point normalization and checks that this
extension cancels the barred local Ward coefficient. The ordinary
gauge-BRST conditions on these new interacting counterterms remain to
be checked. This is not a global matter \(Q_1\) restoration.

## Original vertices and complete graph census

The ordinary Majorana matter-vector action has the original half:

\[
\frac g2\Psi^TC_d\gamma^M G_{B,M}\Psi V_M^B,
\quad
G_{B,\bar M}=\rho_B^V+\gamma_5\rho_B^A,
\quad G_{B,\hat M}=\rho_B^V.
\]

The original auxiliary-antifield vertex retains the complete covariant
derivative generator,

\[
i\sqrt2g\,
\Xi^TC_d\gamma^M(\rho_B^V+\gamma_5\rho_B^A)\Psi
V_M^B\bar F^\ddagger,
\]

with \(\Psi\) before \(\bar F^\ddagger\). The non-linear
auxiliary-antifield vertex is the original
\(-2ig\lambda\bar\phi\bar F^\ddagger\) term with its original
\(\Xi\), charge matrix and dual representation contractions.

The species enumeration includes all original matter/vector, scalar/vector,
gaugino/vector, gauge-Yukawa, scalar/auxiliary, ghost/vector, three-vector,
four-vector and scalar/two-vector vertices. The nonzero cubic pools are:

| Original field-vertex family | Labelled triangles | Original auxiliary-antifield partner | Labelled triangles |
|---|---:|---|---:|
| Three matter-vector vertices | 24 | Derivative auxiliary-antifield vertex and two matter-vector vertices | 8 |
| Two matter-vector vertices and one three-vector vertex | 24 | Derivative auxiliary-antifield vertex, matter-vector vertex and three-vector vertex | 12 |
| Gaugino-vector, holomorphic gauge-Yukawa, antiholomorphic gauge-Yukawa | 2 | Nonlinear auxiliary-antifield, gaugino-vector and antiholomorphic gauge-Yukawa | 2 |
| Scalar-vector, holomorphic gauge-Yukawa, antiholomorphic gauge-Yukawa | 1 | Nonlinear auxiliary-antifield, scalar-vector and antiholomorphic gauge-Yukawa | 1 |

All 120 unordered ordinary cubic pools, 108 auxiliary-antifield cubic
pools, 22 ordinary/antifield quartic pools, and 38 possible rigid-ghost
mixing pools are stored in the certificate. The quartic and mixing pools
are empty in this channel. In particular, the gauge transformation
vertex containing \(\bar F\) cannot acquire a one-loop 1PI graph at
\(W=0\): none of its possible partner vertices supplies its necessary
\(F\) endpoint. This is a graph statement and is not used to set a
finite auxiliary counterterm to zero.

## Original Ward cancellation before integration

The original transformations are
\(Q\Psi|_F=-i\sqrt2\Xi F\) and
\(Q\bar F^\ddagger|_F=-F\). The latter acts on the ordered odd
product \(\Psi\bar F^\ddagger\), so its contribution has a plus
sign after the graded Leibniz rule. Varying the original Majorana action
and adding the original auxiliary-antifield vertex gives

\[
\begin{aligned}
&-i\sqrt2g\,\Xi^TC_d\gamma^M G_{B,M}\Psi F V_M^B
+i\sqrt2g\,\Xi^TC_d\gamma^M
(\rho_B^V+\gamma_5\rho_B^A)\Psi F V_M^B\\
&\qquad=+i\sqrt2g\,F V_{\hat m}^B
\Xi^TC_d\hat\gamma^m\rho_B^A\Psi.
\end{aligned}
\]

This is a direct identity of original vertices. It uses both Majorana
attachments and does not replace their continued propagators.

The holomorphic gauge-Yukawa variation gives
\(+2ig\Xi^TC_d\lambda\bar\phi F\), with the original flavour
ordering. The nonlinear auxiliary-antifield vertex gives its negative.
The antiholomorphic gauge-Yukawa variation vanishes because its original
right-chiral matrix annihilates \(\Xi\). These cancellations hold on
every open spinor and flavour entry before any loop integration. The
graph certificate maps the two gaugino-vector triangles and the one
scalar-vector triangle bijectively to their nonlinear-antifield partners.

For the first two rows of the table, marking the original external
fermion varied into \(F\) maps all 48 marked ordinary graphs to the
eight or twelve action-breaking graphs, with multiplicities six and
four. Together with the original expansion factorials and Majorana
halves, this gives precisely the following two original families.

## Full continued kernels and literal signs

The surviving insertion is the original vertex

\[
+i\sqrt2g\,F V_{\hat m}^B
\Xi^TC_d\hat\gamma^m\rho_B^A\Psi.
\]

### Two matter-vector vertices

There are eight original contractions. Their ordered odd permutations,
the two Majorana halves, the expansion factor \(1/2!\), and the two
possible transposed action matrices sum to coefficient one. The two
original propagators \(-i\slashed k C_d^{-1}/k^2\) give
\(i\sqrt2(-i)^2=-i\sqrt2\). The full kernel is

\[
\begin{aligned}
-i\sqrt2g^3\sum_{B,\hat m}
\int_k\frac{
\Xi^TC_d\hat\gamma_m\rho_B^A
(\slashed k+\slashed p+\slashed q)
\gamma_\alpha G_{A,\alpha}
(\slashed k+\slashed p)
\hat\gamma_m\rho_B^V}
{k^2(k+p)^2(k+p+q)^2}.
\end{aligned}
\]

It multiplies \(F(-p-q)V_A^\alpha(q)\Psi(p)\) with the original
flavour indices. The vector line closing the insertion has the original
positive propagator \(+\delta_{MN}/k^2\).

### Matter-vector and three-vector vertices

There are twelve original contractions. The ordinary three-vector action
is literally

\[
-gF_{xyz}(\partial_MV_N^x)V_M^yV_N^z.
\]

Assign its three attached momenta as \(k-q\) on colour \(B\),
\(-k\) on colour \(C\), and \(q\) on external colour \(A\).
Summing its six original ordered terms gives

\[
-iF_{BCA}\left[
\delta_{m\alpha}(k-2q)_\beta
+\delta_{m\beta}(q-2k)_\alpha
+\delta_{\beta\alpha}(k+q)_m\right].
\]

For each ordering, the two Majorana attachments cancel the action half.
The phases are \(i\sqrt2(-i)(-i)=-i\sqrt2\). Thus the original
full kernel is

\[
\begin{aligned}
-i\sqrt2g^3\sum_{B,C,\hat m,\beta}F_{BCA}
\int_k&\frac{
\Xi^TC_d\hat\gamma_m\rho_B^A
(\slashed k+\slashed p)\gamma_\beta G_{C,\beta}}
{k^2(k-q)^2(k+p)^2}\\
&\times\left[
\delta_{m\alpha}(k-2q)_\beta
+\delta_{m\beta}(q-2k)_\alpha
+\delta_{\beta\alpha}(k+q)_m\right].
\end{aligned}
\]

Both expressions retain all hatted loop and external momentum components.
They are the exact original kernels after the preceding original Ward
cancellations.

## Continued angular algebra and local coefficients

Write the formal number of hatted directions as \(n=-2\epsilon\).
The logarithmic rank-two triangle moment supplies
\(\Gamma(\epsilon)/(4\,16\pi^2)\) in the ultraviolet coefficient;
the exact Feynman-parameter integrals retain the nonlocal momentum
dependence in the preceding kernels. The needed Clifford identities are

\[
\sum_\mu\gamma^\mu\gamma_\alpha\gamma_\mu
=(n+2)\gamma_\alpha,
\]

\[
\sum_{\hat m}\hat\gamma^m\gamma_\alpha\hat\gamma_m
=\begin{cases}
n\bar\gamma_\alpha,&\alpha\text{ barred},\\
(n-2)\hat\gamma_\alpha,&\alpha\text{ hatted}.
\end{cases}
\]

For a barred external index,
\(\sum_\mu\gamma^\mu\bar\gamma_\alpha\gamma_5\gamma_\mu
=(n-2)\bar\gamma_\alpha\gamma_5\).
The original row satisfies
\(\Xi^TC_d\bar\gamma_\alpha\gamma_5
=-\Xi^TC_d\bar\gamma_\alpha\).
The two complete angular sums therefore have the following independent
ordered flavour coefficients, before their common phase
\(-i\sqrt2\Gamma(\epsilon)/4\):

| Family and colour word | Barred external vector | Hatted external vector |
|---|---:|---:|
| \(\rho_B^A\rho_A^V\rho_B^V\) | \(n(n+2)\) | \(n^2-4\) |
| \(\rho_B^A\rho_A^A\rho_B^V\) | \(-n(n-2)\) | absent from the original hatted matter-vector vertex |
| \(F_{BCA}\rho_B^A\rho_C^V\) | \(-3n\) | \(-4n\) |
| \(F_{BCA}\rho_B^A\rho_C^A\) | \(n\) | \(-4\) |

Substituting \(n=-2\epsilon\) and taking the finite coefficient of
the original meromorphic integrals gives the first boxed result. It
also gives the retained hatted-vector pole

\[
\boxed{
\frac{i\sqrt2g^3}{16\pi^2\epsilon}
\Xi^TC_d\hat\gamma_\alpha
\left[
\sum_B\rho_B^A\rho_A^V\rho_B^V
+\sum_{B,C}F_{BCA}\rho_B^A\rho_C^A
\right].}
\]

The additional finite term originating from the explicit linear
\(n\) factor of that hatted kernel is

\[
-\frac{2i\sqrt2g^3}{16\pi^2}
\Xi^TC_d\hat\gamma_\alpha
\sum_{B,C}F_{BCA}\rho_B^A\rho_C^V.
\]

This is not the entire finite hatted amplitude: the pole-bearing
momentum kernels also have their full nonlocal continued remainders.
Those kernels have been retained and have not been identified with a
vanishing external hatted output.

## Separately calculated original vertex remainders

The ordinary fermion-vector vertex and the derivative
auxiliary-antifield/vector vertex can be calculated individually.
After the original \(F\) variation, their overall phases are opposite:
\(+i\sqrt2\Gamma(\epsilon)/4\) for the ordinary vertex and
\(-i\sqrt2\Gamma(\epsilon)/4\) for the auxiliary-antifield vertex.
For a barred external vector, their complete angular polynomials are:

| Ordered flavour word | Ordinary vertex | Auxiliary-antifield vertex |
|---|---:|---:|
| \(\rho_B^V\rho_A^V\rho_B^V\) | \(4+4n+n^2\) | \(4+4n+n^2\) |
| \(\rho_B^A\rho_A^V\rho_B^V\) | \(-4-2n\) | \(-4+n^2\) |
| \(\rho_B^V\rho_A^V\rho_B^A\) | \(-4-2n\) | \(-4-2n\) |
| \(\rho_B^A\rho_A^V\rho_B^A\) | \(4+2n\) | \(4+2n\) |
| \(\rho_B^V\rho_A^A\rho_B^V\) | \(-4+4n-n^2\) | \(-4+4n-n^2\) |
| \(\rho_B^A\rho_A^A\rho_B^V\) | \(4-2n\) | \(4-n^2\) |
| \(\rho_B^V\rho_A^A\rho_B^A\) | \(4-2n\) | \(4-2n\) |
| \(\rho_B^A\rho_A^A\rho_B^A\) | \(-4+2n\) | \(-4+2n\) |
| \(F_{BCA}\rho_B^V\rho_C^V\) | \(-12-4n\) | \(-12-4n\) |
| \(F_{BCA}\rho_B^A\rho_C^V\) | \(12+n\) | \(12-2n\) |
| \(F_{BCA}\rho_B^V\rho_C^A\) | \(12+n\) | \(12+n\) |
| \(F_{BCA}\rho_B^A\rho_C^A\) | \(-12\) | \(-12+n\) |

Every entry is obtained from the corresponding original continued
numerator. Both columns are replayed independently on full original
Clifford matrices. Their difference reproduces the preceding surviving
insertion calculation.

### An explicit local extension of the previous normalization

The previous two-point packet specified a common local angular
polynomial with factor \(n+2\). An explicit choice for the interaction
part of the same local normalization is to use the common polynomials

\[
(n+2)^2
(\rho_B^V-\rho_B^A)(\rho_A^V-\rho_A^A)(\rho_B^V-\rho_B^A)
\]

and

\[
-4(n+3)F_{BCA}
(\rho_B^V-\rho_B^A)(\rho_C^V-\rho_C^A)
\]

in the two columns. These are a specification of finite local
counterterms using the calculated original polynomials. No amplitude in
a second regulator is used. This choice leaves the previously fixed
two-point coefficients and \(\Psi^\ddagger F-\bar FF=0\) unchanged.

Subtract the linear-in-\(n\) difference between each actual column
and its prescribed common polynomial. The original full Majorana
fermion counterterm is

\[
\begin{aligned}
-\frac{g^3}{4(16\pi^2)}V_A^{\bar\alpha}\Psi^TC_d\bar\gamma_\alpha
\Bigg\{\sum_B\Big[&
-2\gamma_5\rho_B^A\rho_A^V\rho_B^V
-2\gamma_5\rho_B^V\rho_A^V\rho_B^A
-2\rho_B^A\rho_A^V\rho_B^A\\
&-8\gamma_5\rho_B^V\rho_A^A\rho_B^V
-6\rho_B^A\rho_A^A\rho_B^V
-6\rho_B^V\rho_A^A\rho_B^A
-6\gamma_5\rho_B^A\rho_A^A\rho_B^A\Big]\\
+\sum_{B,C}F_{BCA}\Big[&
3\gamma_5\rho_B^A\rho_C^V
+3\gamma_5\rho_B^V\rho_C^A
+4\rho_B^A\rho_C^A\Big]\Bigg\}\Psi.
\end{aligned}
\]

Its two-field matrix is antisymmetric in the complete original
Majorana/flavour space. The executable checks this with independent
noncommuting symbolic representation matrices and the original
antisymmetry of \(F_{BCA}\), including both chiralities.

The original auxiliary-antifield counterterm, with the antifield on the
right and all flavour contractions in the row order already used, is

\[
\begin{aligned}
-\frac{i\sqrt2g^3}{2(16\pi^2)}V_A^{\bar\alpha}
\Xi^TC_d\bar\gamma_\alpha
\Bigg\{\sum_B\Big[&
4\rho_B^A\rho_A^V\rho_B^V
+2\rho_B^V\rho_A^V\rho_B^A
-2\rho_B^A\rho_A^V\rho_B^A\\
&+8\rho_B^V\rho_A^A\rho_B^V
-4\rho_B^A\rho_A^A\rho_B^V
-6\rho_B^V\rho_A^A\rho_B^A
+6\rho_B^A\rho_A^A\rho_B^A\Big]\\
+\sum_{B,C}F_{BCA}\Big[&
-6\rho_B^A\rho_C^V
-3\rho_B^V\rho_C^A
+5\rho_B^A\rho_C^A\Big]\Bigg\}\Psi\bar F^\ddagger.
\end{aligned}
\]

The graded \(F\) variation of these two separately constructed
counterterms is minus the boxed original barred-vector local breaking.
The cancellation is checked for every ordered word in the table. The
ordinary gauge-BRST three-point identities must still be calculated
before these coefficients can be declared part of a globally compatible
bulk restoration; this condition is not inferred from their
supersymmetry Ward cancellation.

## Reproduction

```bash
python stage30/q1_gauge_matter_interacting_ward.py --check
```

The certificate contains the complete original graph pools, the marked
external-field/antifield graph maps, all twenty surviving original
contractions, all six literal three-vector orderings, four full open
Clifford replays, and independent formal Majorana/flavour checks for the
finite counterterms. The one- and three-hat replays use two original
constant-spinor states. The formal \(n\) polynomials are derived by
the displayed Clifford contractions; they are not fitted to these finite
matrix realizations.
