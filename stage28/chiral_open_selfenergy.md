# An open Majorana counterterm for the two-loop forest

This calculation supplies the complete one-loop pure-SYM gaugino
self-energy counterterm with its external hatted momentum and both
external Majorana indices open. It is a bulk subgraph needed in the
two-loop forest. It does not calculate a two-loop composite charge
or the source-contact counterterms.

## 1. Original action and Majorana normalization

Use exactly the Stage 25 action, colour tensor and weight
\(e^{S/\hbar}\):

\[
\frac12\Lambda^T C_d\gamma^M\partial_M\Lambda
+\frac g2F_{ABC}\Lambda^{AT}C_d\gamma^M V_M^B\Lambda^C,
\qquad
\langle\Lambda(k)\Lambda(-k)^T\rangle
=-i\frac{\slashed k C_d^{-1}}{k^2},
\qquad
\langle V_M(k)V_N(-k)\rangle=\frac{\delta_{MN}}{k^2}.
\]

The Clifford convention is
\(\{\gamma^M,\gamma^N\}=-2\delta^{MN}\), and
\(C_d\gamma^M\) is symmetric. Split the original Majorana field
into external and integrated fields. The two choices of which
fermion is external give equal mixed vertices: the minus sign from
the colour interchange cancels the minus sign from exchanging the
fermions. They cancel the action factor \(1/2\) at each vertex.

Choose external ordering \(\Lambda^C(p),\Lambda^D(-p)\), and
route the internal fermion momentum as \(k\), so the denominators
are \(k^2(k+p)^2\). Moving the first integrated fermion past the
second external fermion gives a minus sign. Together with the
propagator phase \(-i\) and the connected expansion factor
\(1/2\), the quadratic effective-action contribution is

\[
\frac{ig^2}{2}F_{Cxy}F_{Dxy}
\int_{p,k}
\frac{\Lambda^C(p)^T C_d\gamma^M\slashed k\gamma_M
                 \Lambda^D(-p)}{k^2(k+p)^2}.
\tag{1}
\]

Here each momentum integral has measure \(d^d p/(2\pi)^d\),
with the usual \(\mu^{2\epsilon}\) at the one-loop integral.
The factor of two relating (1) to the amputated quadratic kernel
comes from the conventional \(\tfrac12\Lambda^T\Gamma_{\Lambda\Lambda}\Lambda\).
No Dirac-flavour doubling is introduced.

## 2. The full open Clifford numerator

The external momentum is unrestricted:

\[
\slashed p=\bar\gamma^\mu\bar p_\mu
             +\hat\gamma^m\hat p_m,
\qquad d=4-2\epsilon,
\qquad n=d-4.
\]

No terminal spinor or hatted-state trace is used. For a fixed
summed Lorentz direction, the Clifford relation gives

\[
\gamma_M\gamma_N\gamma_M
=\gamma_N-2\delta_{MN}\gamma_M.
\tag{2}
\]

Summing (2) separately over the original four-dimensional and
hatted vector components yields all four pieces:

\[
\begin{aligned}
\sum_{\mu=0}^3\bar\gamma^\mu\bar{\slashed p}\bar\gamma_\mu
  &=2\bar{\slashed p},\qquad&
\sum_m\hat\gamma^m\bar{\slashed p}\hat\gamma_m
  &=n\bar{\slashed p},\\
\sum_{\mu=0}^3\bar\gamma^\mu\hat{\slashed p}\bar\gamma_\mu
  &=4\hat{\slashed p},&
\sum_m\hat\gamma^m\hat{\slashed p}\hat\gamma_m
  &=(n-2)\hat{\slashed p}.
\end{aligned}
\tag{3}
\]

Thus the complete open numerator is

\[
\boxed{C_d\gamma^M\slashed k\gamma_M
       =(2+n)C_d(\bar{\slashed k}+\hat{\slashed k}).}
\tag{4}
\]

The equality of the two coefficients is derived from all vector
components. It cannot be inferred from the physical external
self-energy alone. Omitting the hatted vector vertices would give
coefficients two and four in (3), and hence pole multipliers one
and two for the barred and hatted kinetic terms. It would pass the
physical barred check and give the wrong hatted counterterm.

## 3. Exact integral and subtraction

Exchanging the integration variable \(k\) with \(-p-k\) gives
the exact vector-bubble relation

\[
\int_k\frac{k_M}{k^2(k+p)^2}
=-\frac{p_M}{2}\int_k\frac1{k^2(k+p)^2}.
\tag{5}
\]

The scalar integral, including its regulator dependence, is

\[
\int_k\frac1{k^2(k+p)^2}
=\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
  \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
       {\Gamma(2-2\epsilon)}
  (\bar p^2+\hat p^2)^{-\epsilon}.
\tag{6}
\]

Equation (5) also follows from the Feynman-parameter moment

\[
\frac{\mathrm B(2-\epsilon,1-\epsilon)}
     {\mathrm B(1-\epsilon,1-\epsilon)}=\frac12,
\]

where \(\mathrm B(a,b)=\Gamma(a)\Gamma(b)/\Gamma(a+b)\).
Combining (1), (4) and (5), the amputated kernel is exactly

\[
\boxed{
\begin{aligned}
\Gamma^{(1)}_{\Lambda^C\Lambda^D}(p,-p)
={}&-ig^2F_{Cxy}F_{Dxy}(1-\epsilon)
 C_d(\bar{\slashed p}+\hat{\slashed p})\\
&\quad\times\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
  \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
       {\Gamma(2-2\epsilon)}
  (\bar p^2+\hat p^2)^{-\epsilon}.
\end{aligned}}
\tag{7}
\]

Consequently the pole and its minimal-subtraction counterterm are

\[
\boxed{
\Gamma^{(1)}_{\Lambda^C\Lambda^D}\big|_{1/\epsilon}
=-\frac{ig^2}{16\pi^2\epsilon}F_{Cxy}F_{Dxy}
 C_d(\bar{\slashed p}+\hat{\slashed p}),}
\tag{8}
\]

\[
\boxed{
\delta\Gamma^{(1)}_{\Lambda^C\Lambda^D}
=+\frac{ig^2}{16\pi^2\epsilon}F_{Cxy}F_{Dxy}
 C_d(\bar{\slashed p}+\hat{\slashed p}).}
\tag{9}
\]

In the original position-space action, (9) is

\[
\boxed{
\delta S^{(1)}_{\Lambda\Lambda}
=-\frac{g^2}{32\pi^2\epsilon}F_{Cxy}F_{Dxy}
\int d^dx\,\Lambda^{CT}C_d\gamma^M\partial_M\Lambda^D.}
\tag{10}
\]

The hatted kinetic counterterm in (10) must be inserted into the
outer loop as an open tensor. The external momentum of this
subgraph is an integration variable of that outer loop. Setting its
hatted part to zero would change the forest subtraction. Finite
restoring insertions and source-contact counterterms are additional
data; (10) supplies the complete pole subtraction of this bulk
subgraph alone.

## 4. Exact certificate

`chiral_open_selfenergy.py` derives the sector coefficients from
(2) and the Majorana factors from the original mixed vertices. It
replays every open matrix in explicit Clifford realizations with
one and three hatted directions, keeping all eight or sixteen
external spinor entries in each index. These matrix checks verify
the formal proof; the coefficients are not fitted to dimensions.

The complete arrays in `chiral_open_selfenergy.json` contain both
parts of (3), their open sum, and the open pole tensor for every
barred and hatted momentum direction. The negative control above
is checked exactly. A separate call to the original exact Wick
enumeration compares all 64 physical momentum/spinor entries of
(8), including the original colour factor and ordinary-vertex
expansion factor. That last check is only a normalization check;
it is not used to infer the hatted answer.

```bash
python stage28/chiral_open_selfenergy.py --check
```
