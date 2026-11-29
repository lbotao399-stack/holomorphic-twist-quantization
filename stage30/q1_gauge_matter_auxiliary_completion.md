# Original two-antifield triangle and the completed matter source

For the no-derivative completed source

\[
\bar\phi_i\bigl(\psi_+^i+i\sqrt2\bar F^{\ddagger i}\bigr),
\]

the original one-loop two-antifield triangle fixes the required
auxiliary-antifield source counterterm. In the particular prescription
which cancels the calculated axial hatted finite remainders, it is

\[
\boxed{
\frac{i\sqrt2 g^2}{16\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_j
\bar F^{\ddagger j},
\qquad \rho_B^{\rm A}=\frac{\rho_B+\rho_B^T}{2}.}
\tag{1}
\]

Its relative coefficient is twice the already calculated field-source
counterterm. The signs in (1) are determined below from the original
vertices, before any cancellation in the auxiliary-field output is
used.

## 1. The original two-antifield graph

The three original vertices are

\[
-g c^C(G_C\Psi)^I\Psi_I^\ddagger,
\qquad
i\sqrt2g\,\Xi^TC_d\gamma^N G_B\Psi\,
V_N^B\bar F^\ddagger,
\qquad
\text{the original antighost/vector/ghost vertex}.
\tag{2}
\]

The already-used Majorana generator is
`G_A=rho_A^V+gamma5 rho_A^A`, with
`rho_A^V=(rho_A-rho_A^T)/2`. The original auxiliary transformation
retains this full covariant derivative on hatted directions. The
ordinary matter/vector action instead contains `rho_A^V` on a hatted
gauge index. No vertex is replaced by a four-dimensional propagator or
by a superfield rule.

There is one labelled cyclic contraction. The original odd-field order
is

\[
c_C,\quad\Psi,\quad\Psi,\quad\bar F^\ddagger,
\quad\bar c_B,\quad c_A.
\]

Moving the two contracted pairs first and retaining the final order
`c_A barF-antifield` gives the permutation
`(0,4,1,2,5,3)`, of sign `+1`. The matter antifield is even. Each
original vertex has one matter endpoint, so there is no Majorana
factor `1/2`. The permutation of the three distinct original vertices
cancels the expansion factor `1/3!`.

For external ghost momentum `p` and auxiliary-antifield momentum `q`,
the full open kernel is

\[
\boxed{
i\sqrt2g^3F_{CBA}
\frac{
G_C\slashed{k+p+q}\,G_B^T\gamma^N\Xi\,k_N
}{k^2(k+p)^2(k+p+q)^2}.}
\tag{3}
\]

The transpose in (3) is the transpose of the original full Majorana
matrix, including its flavour indices. Both external antifield indices
remain open. The convention is

\[
[\rho_B,\rho_A]=F_{CBA}\rho_C.
\]

The executable enumerates all 48 pairs of original matter-antifield
and auxiliary-antifield cubic vertices with each of the eight ordinary
cubic interactions. Only (2) gives the specified external fields.
All eight pools with the original rigid antighost/gaugino mixing are
also empty. A bilinear vertex with either specified external antifield
has only one quantum endpoint and cannot occur in a one-loop one-
particle-irreducible cycle. This also excludes a quartic replacement
at total coupling `g^3`.

## 2. Exact continued numerator and finite local coefficient

Using the negative Clifford convention in the original action gives

\[
\sum_{\mu=0}^3
\bar\gamma^\mu G_B^T\bar\gamma_\mu=4G_B,
\qquad
\sum_m\hat\gamma^mG_B^T\hat\gamma_m
=(-2\epsilon)\bigl(G_B-2\gamma_5\rho_B^{\rm A}\bigr).
\tag{4}
\]

Thus the complete zero-order ultraviolet numerator of (3) is

\[
i\sqrt2g^3F_{CBA}G_C
\bigl[(4-2\epsilon)G_B+4\epsilon\gamma_5\rho_B^{\rm A}\bigr]\Xi.
\tag{5}
\]

The rank-two logarithmic radial integral supplies
`Gamma(epsilon)/4` at zero external Taylor order. The finite axial
coefficient is consequently

\[
\lim_{\epsilon\to0}
\frac{4\epsilon\Gamma(\epsilon)}4=1,
\]

and the actual ordinary finite axial local action term is

\[
\boxed{
\frac{i\sqrt2g^3}{16\pi^2}
c^AF_{CBA}
[G_C\gamma_5\rho_B^{\rm A}\Xi]^I{}_j
\Psi_I^\ddagger\bar F^{\ddagger j}.}
\tag{6}
\]

The particular restoring bulk term is **minus (6)**.

No external hatted momentum is discarded in obtaining the local
coefficient. For completeness the full tensor integral in (3) is

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{(k+p+q)_M k_N}{k^2(k+p)^2(k+p+q)^2}\\
&\quad=\frac{\mu^{2\epsilon}e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\int_0^1dx_1\int_0^{1-x_1}dx_2
\Bigg[
\frac{\delta_{MN}}2\Gamma(\epsilon)
\bigl((1-x_1-x_2)x_1p^2
+(1-x_1-x_2)x_2(p+q)^2+x_1x_2q^2\bigr)^{-\epsilon}\\
&\qquad+
\Big(\big[(x_1+x_2)p+x_2q\big]_M
      \big[(x_1+x_2)p+x_2q\big]_N
 -(p+q)_M\big[(x_1+x_2)p+x_2q\big]_N\Big)
\Gamma(1+\epsilon)\\
&\qquad\qquad\times
\bigl((1-x_1-x_2)x_1p^2
+(1-x_1-x_2)x_2(p+q)^2+x_1x_2q^2\bigr)^{-1-\epsilon}
\Bigg].
\end{aligned}
\tag{7}
\]

The integration measure uses the same normalized loop convention as
the preceding Stage30 packets, including the absorbed `4pi` scale
factor. Equation (7) retains the continued external tensor as well as
its local ultraviolet part; the second line of the integrand is not
identified with a local counterterm.

## 3. The auxiliary-antifield source triangle

The original source-generated `barphi barF-antifield` triangle has one
matter contraction, the same auxiliary vertex (2), and the original
scalar/vector vertex. Its literal angular numerators are

\[
-i\sqrt2\,\bar k^2\rho_B^2
+i\sqrt2\,\hat k^2\rho_B\rho_B^T
=-i\sqrt2\,k^2\rho_B^2
+2i\sqrt2\,\hat k^2\rho_B\rho_B^{\rm A}.
\tag{8}
\]

The factor of two in (8) is a consequence of the original transpose at
the auxiliary transformation. Since

\[
\lim_{\epsilon\to0}
\frac{(-2\epsilon)\Gamma(\epsilon)}4=-\frac12,
\]

its actual ordinary finite local axial remainder is

\[
-\frac{i\sqrt2g^2}{16\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_j
\bar F^{\ddagger j}.
\tag{9}
\]

The opposite of (9) is precisely (1). The complete open source
triangle, including its continued external numerator, was calculated
in [q1_gauge_matter_source.md](q1_gauge_matter_source.md); this
certificate separately repeats the original contractions yielding
(8).

## 4. The completed auxiliary-source gauge condition

The source slot in the original constant spinor obeys

\[
(G_C\gamma_5\rho_B^{\rm A}\Xi)_+
=-\rho_C\rho_B^{\rm A}.
\tag{10}
\]

Therefore the source bracket of the restoring bulk term `-(6)` is

\[
\frac{i\sqrt2g^3}{16\pi^2}
c^A\bar\phi_i
\sum_B\bigl([\rho_B,\rho_A]\rho_B^{\rm A}\bigr)^i{}_j
\bar F^{\ddagger j}.
\tag{11}
\]

The common covariant local parts of the ordinary scalar-antifield
vertex and the two-antifield vertex cancel: their colour sum is
`F_CBA(rho_B rho_C+rho_C rho_B)=0`. The common source contribution
vanishes because `sum_B rho_B^2` commutes with every `rho_A`.
The remaining ordinary auxiliary-source Ward coefficient is calculated
directly from (6) and (9):

\[
\frac{i\sqrt2g^3}{16\pi^2}
c^A\bar\phi_i
\sum_B\bigl(\rho_B[\rho_B^{\rm A},\rho_A]\bigr)^i{}_j
\bar F^{\ddagger j}.
\tag{12}
\]

There is no additional one-loop `c gaugino-antifield` source term at
order `g^2`: all 16 original cubic pools are empty. Such a term would
otherwise produce the same auxiliary-source output under the nonlinear
classical gaugino-antifield variation. Other classical antifield
variations carry an external derivative or an additional external
field and do not enter this zero-derivative coefficient.

Adding (11), (12), and the gauge variation of (1) gives the exact
noncommuting identity

\[
\boxed{
\sum_B\rho_B[\rho_B^{\rm A},\rho_A]
+\sum_B[\rho_B,\rho_A]\rho_B^{\rm A}
+[\rho_A,\sum_B\rho_B\rho_B^{\rm A}]=0 .}
\tag{13}
\]

The ordinary finite two-antifield loop and its counterterm are
combined before evaluating this condition. No classical closure
condition is imposed on the isolated counterterm.

## 5. Consequence for the auxiliary-field source output

Now apply the original transformations

\[
Q_0\psi_+^j=i\sqrt2F^j,
\qquad
Q_0\bar F^{\ddagger j}\big|_{\rm fields}=-F^j.
\]

The three calculated contributions are

\[
\begin{aligned}
\text{ordinary source Ward term}
&=\frac{i\sqrt2g^2}{32\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_jF^j,\\
Q_0(\text{field-source counterterm})
&=\frac{i\sqrt2g^2}{32\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_jF^j,\\
Q_0(\text{auxiliary-source counterterm})
&=-\frac{i\sqrt2g^2}{16\pi^2}
\bar\phi_i\sum_B(\rho_B\rho_B^{\rm A})^i{}_jF^j.
\end{aligned}
\tag{14}
\]

Their sum is exactly zero. The still remaining finite bulk contribution
to this output is

\[
\boxed{
i\sqrt2\bar\phi_i
\Bigl(\text{relative finite }\Psi^\ddagger F
-\text{relative finite }\bar F F\Bigr)^i{}_jF^j.}
\tag{15}
\]

Equation (15) is not set to zero from the absence of ordinary auxiliary
loops. The previously calculated full bulk `F/Psi` identity constrains
this difference together with the finite kinetic and derivative-
antifield terms. A complete compatible bulk normalization is still
needed to give (15) a definite value. This packet supplies the required
particular source and two-antifield terms and their exact cancellation;
it does not claim the full gauge (Q_1), (Q_2), or (Q_3).

## Replay

`python stage30/q1_gauge_matter_auxiliary_completion.py --check`

The fresh replay checks 72 original species pools, the unique literal
two-antifield matching and its ghost/antifield sign, all numerator
momentum pairs with one and three hatted directions and two constant
spinor states, 8176 open spinor/flavour entries, both finite radial
residues, the exact parameter shift, and noncommuting fundamental and
changed-adjoint representation controls. The JSON certificate is
compared byte-for-byte with the fresh calculation.
