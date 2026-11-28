# A particular matter normalization in two complete bulk Ward channels

The original one-loop amplitudes admit the following particular finite
normalization at `W=0`, written with the same transpose convention as
[q1_gauge_matter_bulk.md](q1_gauge_matter_bulk.md):

\[
\boxed{
\begin{aligned}
(\text{relative finite fermion kinetic coefficient})^T
&=\frac{g^2}{16\pi^2}\sum_A
\left[(\rho_A^T)^2-(\rho_A^{\rm V})^2\right],\\
(\text{relative finite derivative-antifield coefficient})^T
&=\frac{g^2}{16\pi^2}\sum_A
\left[(\rho_A^T)^2-\rho_A\rho_A^{\rm V}\right],\\
\text{relative finite }\Psi^\ddagger F
&=\text{relative finite }\bar F F=0.
\end{aligned}}
\tag{1}
\]

The two auxiliary gauge-generator finite shifts are also chosen zero.
These values pass the full original `F/Psi` two-point local condition,
the complete zero-derivative `c Xi Psi-antifield F` condition, and the
auxiliary gauge condition. The zero values in (1) are a tested
particular choice; they are not inferred from the absence of ordinary
auxiliary loops. The interacting bulk identities still needed to
extend this choice are listed below.

All diagrams use the original **positive** vector propagator
`delta_MN/k^2`, as in `stage25/bmhv.py`.

## 1. The two-point subtraction is calculated from original tensors

Use the original matrices already fixed in the preceding packets:

\[
\rho_A^{\rm V}=\frac{\rho_A-\rho_A^T}{2},\qquad
\rho_A^{\rm A}=\frac{\rho_A+\rho_A^T}{2},\qquad
G_A=\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A}.
\]

Each of the following ordinary open kernels multiplies the exact
scalar bubble

\[
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}.
\tag{2}
\]

The original gauge self-energy is

\[
\begin{aligned}
-\frac{ig^2}{2}C_d\sum_A\Big[&
\bar{\slashed p}\bigl(2G_A^2-2\epsilon(\rho_A^{\rm V})^2\bigr)\\
&+\hat{\slashed p}\bigl(
4(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})G_A
-(2+2\epsilon)(\rho_A^{\rm V})^2\bigr)\Big].
\end{aligned}
\tag{3}
\]

The original derivative auxiliary-antifield bubble is

\[
\begin{aligned}
\frac{\sqrt2g^2}{2}\Xi^TC_d\sum_A\Big[&
\bar{\slashed p}\bigl(
2G_A^2-2\epsilon
(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})\rho_A^{\rm V}\bigr)\\
&+\hat{\slashed p}\bigl(
4(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})G_A
-(2+2\epsilon)G_A\rho_A^{\rm V}\bigr)\Big].
\end{aligned}
\tag{4}
\]

The original Majorana and dual-representation order of (3) and (4) is
unchanged. Their gauge-Yukawa counterparts cancel in the `F/Psi`
identity before any Laurent expansion, as verified in the preceding
bulk packet.

The exact barred numerators split algebraically as

\[
\begin{aligned}
2G_A^2-2\epsilon(\rho_A^{\rm V})^2
&=(2-2\epsilon)G_A^2
-2\epsilon\bigl[(\rho_A^{\rm V})^2-G_A^2\bigr],\\
2G_A^2-2\epsilon
(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})\rho_A^{\rm V}
&=(2-2\epsilon)G_A^2\\
&\quad-2\epsilon\bigl[
(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})\rho_A^{\rm V}
-G_A^2\bigr].
\end{aligned}
\tag{5}
\]

The common terms in (5) satisfy the original `F/Psi` identity exactly.
No propagator or vertex is changed by this algebraic split. Since
`epsilon` times the bubble factor in (2) tends to `1/(16 pi^2)`,
the actual finite local axial remainders are

\[
\begin{aligned}
&\frac{ig^2}{16\pi^2}C_d\bar{\slashed p}
\sum_A\bigl[(\rho_A^{\rm V})^2-G_A^2\bigr],\\
&-\frac{\sqrt2g^2}{16\pi^2}\Xi^TC_d\bar{\slashed p}
\sum_A\bigl[
(\rho_A^{\rm V}-\gamma_5\rho_A^{\rm A})\rho_A^{\rm V}
-G_A^2\bigr].
\end{aligned}
\tag{6}
\]

The particular counterterms are the negatives of (6). The original
fermion tree kernel is `+i C_d slash(p)`; the derivative-antifield
tree row in this Ward order is `-sqrt(2) Xi^T C_d slash(p)`.
Consequently their relative coefficients are exactly the first two
lines of (1), rather than their negatives.

Their difference is

\[
\boxed{
\frac{g^2}{16\pi^2}\sum_A
\left(\rho_A\rho_A^{\rm V}-(\rho_A^{\rm V})^2\right)
=\frac{g^2}{16\pi^2}\sum_A\rho_A^{\rm A}\rho_A^{\rm V}.}
\tag{7}
\]

This is the previously calculated finite bulk condition with the
last line of (1). The full hatted parts (3) and (4), including their
original pole and nonlocal continued remainder, remain in the
certificate. They are not replaced by their barred terms.

## 2. The factor of two in the ghost/auxiliary bulk identity

Both ordinary one-loop vertices are needed for the output
`c Xi Psi-antifield F`: the matter gauge-antifield triangle and the
two-antifield triangle. Their complete kernels are

\[
g^3F_{CBA}
\frac{G_C\slashed{k+p+q}\,\gamma^N G_{B,N}k_N}
{k^2(k+p)^2(k+p+q)^2},
\tag{8}
\]

\[
i\sqrt2g^3F_{CBA}
\frac{G_C\slashed{k+p+q}\,G_B^T\gamma^N\Xi k_N}
{k^2(k+p)^2(k+p+q)^2}.
\tag{9}
\]

Here `G_{B,N}=G_B` for a barred index and `rho_B^V` for a hatted
index. The original local coefficient of (8) is
`-g^3 F_CBA G_C gamma5 rho_B^A/(32 pi^2)`. The original coefficient
of (9) is
`+i sqrt(2) g^3 F_CBA G_C gamma5 rho_B^A Xi/(16 pi^2)`.
The factor of two is real; the ordinary Ward sum does not vanish.

The graded signs follow from the original action itself:

\[
\begin{aligned}
(S,\Psi)\big|_F&=-i\sqrt2\Xi F,\\
(S,\bar F^\ddagger)\big|_F&=-F,\\
(S,F^\ddagger)&=-\bar F+i\sqrt2\Xi^I\Psi_I^\ddagger.
\end{aligned}
\tag{10}
\]

The external ghost is odd, the matter antifield is even, and the
auxiliary antifield is odd. Thus

\[
\begin{aligned}
(S,c^A(G_C\gamma_5\rho_B^{\rm A}\Psi)^I\Psi_I^\ddagger)\big|_F
&=+i\sqrt2c^A(G_C\gamma_5\rho_B^{\rm A}\Xi)^I{}_j
F^j\Psi_I^\ddagger,\\
(S,c^A\Psi^\ddagger\bar F^\ddagger)\big|_F
&=+c^A\Psi^\ddagger F.
\end{aligned}
\tag{11}
\]

The program checks (10) and (11) by explicit left and right Grassmann derivatives of
the ordered original action, rather than by assigning a desired Ward
sign.

Using (11), every barred gauge direction in (8) and (9) cancels.
Their exact continued Ward kernel is

\[
\boxed{
i\sqrt2g^3F_{CBA}
\frac{
G_C\slashed{k+p+q}\,
\hat\gamma^m\gamma_5\rho_B^{\rm A}\Xi\,\hat k_m}
{k^2(k+p)^2(k+p+q)^2}.}
\tag{12}
\]

All external continued momenta remain in (12). Its complete angular
numerator is

\[
+2\epsilon\,i\sqrt2\,G_C\gamma_5\rho_B^{\rm A}\Xi.
\]

The finite local raw Ward coefficient is therefore

\[
\boxed{
\frac{i\sqrt2g^3}{32\pi^2}
c^AF_{CBA}
[G_C\gamma_5\rho_B^{\rm A}\Xi]^I{}_j
\Psi_I^\ddagger F^j.}
\tag{13}
\]

The already calculated generator counterterm contributes the same
positive coefficient as (13). The already calculated two-antifield
counterterm contributes minus twice (13). Their complete sum is

\[
\boxed{\frac12+\frac12-1=0}
\tag{14}
\]

in units of the open matrix and `i sqrt(2)g^3/(16 pi^2)` in (13).
No additional term was inferred from (14); both counterterms were
calculated from their separate original diagrams before this test.

The exact rank-two parameter integral for (12) is supplied in
[q1_gauge_matter_auxiliary_completion.md](q1_gauge_matter_auxiliary_completion.md).
Its finite external-hatted nonlocal part is retained and is not called
a local counterterm.

## 3. Auxiliary gauge generators and missing-graph audit

At `W=0`, every vertex containing an external ordinary `F` or `barF`
has at most one remaining quantum endpoint once its antifield is
external. It cannot lie on a one-loop one-particle-irreducible cycle.
The executable explicitly enumerates 256 ordered original cubic pools
for the `F` gauge-antifield vertex, the `barF` gauge-antifield vertex,
the rigid `F/Psi-antifield` vertex, and `barF F`. All are empty.

In the complete one-loop master bracket for (13), the remaining
possibilities are precisely (8), (9), and the ordinary `F` gauge-
antifield correction paired with the original rigid `F/Psi-antifield`
bilinear. The latter has no ordinary loop graph. The two-antifield
census includes the original rigid ghost mixing. A free derivative
antifield vertex has one quantum endpoint and cannot add a loop
one-particle-irreducible graph.

Finite auxiliary generator counterterms remain allowed. They must
not be confused with the absent ordinary graphs. Write their original
ordered action terms as

\[
\begin{aligned}
&-g c^A\bigl((\text{finite }F\text{-generator shift})_A F\bigr)^i
F_i^\ddagger,\\
&+g c^A\bar F_i
\bigl((\text{finite }\bar F\text{-generator shift})_A\bigr)^i{}_j
\bar F^{\ddagger j}.
\end{aligned}
\]

The independent original graded antibracket calculation gives their
additional conditions

\[
\boxed{
(\text{finite }F\text{-generator shift})_A
-[\rho_A,\text{relative finite }\Psi^\ddagger F]=0,}
\tag{15}
\]

\[
\boxed{
[\rho_A,\text{relative finite }\bar F F]
-(\text{finite }F\text{-generator shift})_A
+(\text{finite }\bar F\text{-generator shift})_A=0.}
\tag{16}
\]

Equation (16) is the complete ordinary auxiliary gauge condition.
The particular zero values stated below (1) satisfy both (15) and
(16). Nonzero choices would have to satisfy these equations and alter
the other source and bulk terms consistently.

## 4. Source consequence and exact scope

With the calculated particular field-source and auxiliary-source
counterterms, the three source contributions are

\[
\frac{i\sqrt2g^2}{32\pi^2}
\bar\phi_i\sum_A(\rho_A\rho_A^{\rm A})^i{}_jF^j
+\frac{i\sqrt2g^2}{32\pi^2}
\bar\phi_i\sum_A(\rho_A\rho_A^{\rm A})^i{}_jF^j
-\frac{i\sqrt2g^2}{16\pi^2}
\bar\phi_i\sum_A(\rho_A\rho_A^{\rm A})^i{}_jF^j=0.
\tag{17}
\]

In the particular finite choice (1), the remaining direct bulk bracket
also vanishes because the relative `Psi-antifield F` and `barF F`
coefficients are equal. Therefore the `g^2 barphi F` coefficient is
zero in this normalization **within the checked Ward channels**.

This does not yet prove that (1) extends to the complete interacting
bulk action. The same prescription must still satisfy the
scalar/fermion/gauge three-point and four-point identities, the
nonlinear matter supersymmetry transformations, the remaining
antifield channels, and the mixed gauge/superpotential interactions.
Those conditions may require further finite terms and correlated
source changes. A globally restored general gauge `Q_1` is not claimed
by this packet, and no new `Q_2` or `Q_3` coefficient is assigned.

## Replay

`python stage30/q1_gauge_matter_bulk_normalization.py --check`

The fresh calculation checks eight full open Clifford/state replays,
50752 open entries, all numerator momentum pairs of (12), 256 original
species pools, the two scalar residues, and the original graded BV
identities including both auxiliary gauge generators. The stored JSON
is compared byte-for-byte with the fresh result.
